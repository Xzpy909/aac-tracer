//! Predicts the levels of the high frequencies from the low ones. Only xHE-AAC has this.
//!
//! The stream has the number of a pattern for each time step. It says how much the level of each
//! group of high subbands follows the levels right below them.

use super::grid::STEPS;
use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::subbands::{LowColumn, BANDS};
use crate::tables::levels::{Prediction, PREDICTIONS};

/// Groups of low subbands that the levels depend on.
const LOW_GROUPS: usize = 3;
/// How many steps before the current one can count.
const BEFORE: usize = 15;

/// What the stream has for a block.
#[derive(Clone)]
pub(crate) struct Patterns {
    prediction: &'static Prediction,
    /// Whether only a few levels before the current one count.
    short: bool,
    /// The number of the pattern for each time step.
    numbers: [usize; STEPS],
}

impl Patterns {
    /// Reads them for a mode, which is not 0. `last` is the last pattern before this block.
    pub fn read(
        bits: &mut BitReader,
        mode: usize,
        independent: bool,
        last: &mut usize,
    ) -> Result<Self> {
        const WRONG: DecodeError = DecodeError::Invalid("the predicted levels are wrong");
        const PATTERN: u32 = 7;
        let prediction = PREDICTIONS.get(mode - 1).ok_or(WRONG)?;
        let form = bits.size(3)?;
        let short = bits.flag()?;
        // The first step with each new pattern
        let mut changes = Vec::new();
        if form < 4 {
            // Up to three changes, with the steps between them
            if independent || !bits.flag()? {
                changes.push((0, bits.size(PATTERN)?));
            }
            let mut step = 0;
            for _ in 0..form {
                let size = match step {
                    0..=6 => 4,
                    7..=10 => 3,
                    11..=12 => 2,
                    _ => 1,
                };
                step += bits.size(size)? + 1;
                if step >= STEPS {
                    return Err(WRONG);
                }
                changes.push((step, bits.size(PATTERN)?));
            }
        } else {
            // A flag for every 8, 4, 2 or 1 steps
            for step in (0..STEPS).step_by(STEPS >> (form - 3)) {
                if step == 0 && independent || bits.flag()? {
                    changes.push((step, bits.size(PATTERN)?));
                }
            }
        }
        let mut numbers = [*last; STEPS];
        for (step, number) in changes {
            numbers[step..].fill(number);
        }
        *last = numbers[STEPS - 1];
        Ok(Patterns { prediction, short, numbers })
    }
}

/// What a channel keeps from one block to the next.
pub(crate) struct Predictor {
    /// The last levels of the low groups, in dB.
    levels: [[f32; LOW_GROUPS]; BEFORE],
    /// The end of the low groups for these levels. It is 0 if they are not known.
    end: usize,
}

impl Predictor {
    pub fn new() -> Self {
        Predictor { levels: [[0.0; LOW_GROUPS]; BEFORE], end: 0 }
    }

    /// Has to be called after a block without predicted levels.
    pub fn forget(&mut self) {
        self.end = 0;
    }

    /// Gives the energy of each high subband, which start at `start`, for each time step. `low` has
    /// `per_step` columns for each of them. The steps before `first` are not used.
    pub fn energies(
        &mut self,
        patterns: &Patterns,
        low: &[LowColumn],
        per_step: usize,
        start: usize,
        first: usize,
    ) -> Vec<[f32; BANDS]> {
        const QUIETEST: f32 = 0.1;
        let width = 8 / per_step;
        let mut levels = [[10.0 * QUIETEST.log10(); LOW_GROUPS]; BEFORE + STEPS];
        levels[..BEFORE].copy_from_slice(&self.levels);
        for (levels, columns) in levels[BEFORE..].iter_mut().zip(low.chunks_exact(per_step)) {
            for (i, level) in levels.iter_mut().enumerate() {
                let Some(from) = start.checked_sub(width * (LOW_GROUPS - i)) else { continue };
                let range = from..from + width;
                let energy = |column: &LowColumn| {
                    let parts = column.re[range.clone()].iter().chain(&column.im[range.clone()]);
                    parts.map(|value| value * value).sum::<f32>()
                };
                let mean = columns.iter().map(energy).sum::<f32>() / (per_step * width) as f32;
                *level = 10.0 * mean.max(QUIETEST).log10();
            }
        }
        if self.end != start {
            let known = levels[BEFORE + first];
            levels[..BEFORE + first].fill(known);
        }
        self.end = start;
        self.levels.copy_from_slice(&levels[STEPS..]);

        let Prediction { groups, width, limits, factors, scales, patterns: list, weights } =
            patterns.prediction;
        let width = 2 * width / per_step;
        let weights = weights[usize::from(patterns.short)];
        let energies = patterns.numbers.iter().enumerate().map(|(step, &number)| {
            let factors = &factors[limits.partition_point(|&limit| limit <= number)];
            let mut smooth = [0.0; LOW_GROUPS];
            for (levels, weight) in levels[..=BEFORE + step].iter().rev().zip(weights) {
                smooth.iter_mut().zip(levels).for_each(|(sum, level)| *sum += level * weight);
            }
            let mut energies = [0.0; BANDS];
            for group in 0..*groups {
                let mut level = f32::from(list[number][group]) * scales[LOW_GROUPS];
                for i in 0..LOW_GROUPS {
                    level += f32::from(factors[i][group]) * scales[i] * smooth[i];
                }
                let from = (start + group * width).min(BANDS);
                let to = if group + 1 == *groups { BANDS } else { (from + width).min(BANDS) };
                energies[from..to].fill(10f32.powf(level / 10.0));
            }
            energies
        });
        energies.collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn patterns_from_both_forms() {
        // Two changes: pattern 5, after 7 steps pattern 6, and after 2 more pattern 7
        let data = [0b0101_0000, 0b1010_1100, 0b0001_1000, 0b1000_0111, 0];
        let mut last = 0;
        let read = Patterns::read(&mut BitReader::new(&data), 1, true, &mut last).unwrap();
        assert!(read.short);
        assert_eq!(read.numbers, [5, 5, 5, 5, 5, 5, 5, 6, 6, 7, 7, 7, 7, 7, 7, 7]);
        assert_eq!(last, 7);
        // A flag for each half: the first keeps the last pattern
        let data = [0b1000_0100, 0b0000_1000];
        let read = Patterns::read(&mut BitReader::new(&data), 2, false, &mut last).unwrap();
        assert_eq!(read.numbers[6..10], [7, 7, 1, 1]);
        assert!(Patterns::read(&mut BitReader::new(&data), 3, false, &mut last).is_err());
    }

    #[test]
    fn levels_follow_the_low_ones() {
        let mut column = LowColumn::ZERO;
        column.re.fill(1000.0);
        let low = [column; 2 * STEPS];
        let patterns = Patterns { prediction: &PREDICTIONS[0], short: false, numbers: [0; STEPS] };
        let mut predictor = Predictor::new();
        let found = predictor.energies(&patterns, &low, 2, 20, 0);
        // The levels are 60 dB, and the sum of the factors for the first group is 1.195.
        let factor = 79.0 / 256.0 - 13.0 / 256.0 + 120.0 / 128.0;
        let level = 60.0 * factor - 26.5;
        for energies in found {
            assert_eq!(energies[19], 0.0);
            assert!((10.0 * energies[20].log10() - level).abs() < 1e-3);
            assert!(energies[63] > 0.0);
        }
    }
}
