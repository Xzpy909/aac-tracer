//! Temporal noise shaping: filters that run along the spectrum.

use crate::bits::BitReader;
use crate::channel::Arrangement;
use crate::error::{DecodeError, Result};
use crate::filterbank::{Sequence, BLOCK};
use std::f64::consts::PI;
use std::ops::Range;

pub(crate) struct Shaping {
    filters: Vec<Filter>,
}

struct Filter {
    /// Which coefficients it changes.
    range: Range<usize>,
    /// Whether it runs from high to low frequencies.
    downward: bool,
    /// The weights of the results before, starting with the closest.
    weights: [f32; LONGEST],
    /// How many weights there are.
    order: usize,
}

/// The most weights of a filter.
const LONGEST: usize = 20;

impl Shaping {
    /// Reads the filters. They do not reach above the band `limit`. For long windows, the length of
    /// a filter has `long_order_bits` bits.
    pub fn read(
        bits: &mut BitReader,
        arrangement: &Arrangement,
        limit: usize,
        long_order_bits: u32,
    ) -> Result<Self> {
        let short = arrangement.sequence == Sequence::Short;
        let (windows, count_bits, length_bits, order_bits, highest_order) =
            if short { (8, 1, 4, 3, 7) } else { (1, 2, 6, long_order_bits, LONGEST) };
        let limit = limit.min(arrangement.bands);
        let mut filters = Vec::new();
        for window in 0..windows {
            let count = bits.bits(count_bits)?;
            let fine = count > 0 && bits.flag()?;
            let mut top = arrangement.ends.len();
            let first = window * arrangement.window();
            for _ in 0..count {
                let bottom = top.saturating_sub(bits.size(length_bits)?);
                let order = bits.size(order_bits)?;
                if order > highest_order {
                    return Err(DecodeError::Invalid("a filter is too long"));
                }
                if order > 0 {
                    let downward = bits.flag()?;
                    let weights = read_weights(bits, order, fine)?;
                    let start = first + arrangement.start(bottom.min(limit));
                    let end = first + arrangement.start(top.min(limit));
                    filters.push(Filter { range: start..end, downward, weights, order });
                }
                top = bottom;
            }
        }
        Ok(Shaping { filters })
    }

    pub fn apply(&self, spectrum: &mut [f32; BLOCK]) {
        for filter in &self.filters {
            let part = &mut spectrum[filter.range.clone()];
            if filter.downward {
                run(part.iter_mut().rev(), filter);
            } else {
                run(part.iter_mut(), filter);
            }
        }
    }

    /// Does the opposite of `apply`.
    pub fn undo(&self, spectrum: &mut [f32; BLOCK]) {
        for filter in &self.filters {
            let part = &mut spectrum[filter.range.clone()];
            if filter.downward {
                undo(part.iter_mut().rev(), filter);
            } else {
                undo(part.iter_mut(), filter);
            }
        }
    }
}

fn undo<'a>(values: impl Iterator<Item = &'a mut f32>, filter: &Filter) {
    // The values before, starting with the closest
    let mut before = [0.0; LONGEST];
    for value in values {
        let old = *value;
        *value += before.iter().zip(&filter.weights).map(|(a, b)| a * b).sum::<f32>();
        before.copy_within(..LONGEST - 1, 1);
        before[0] = old;
    }
}

fn run<'a>(values: impl Iterator<Item = &'a mut f32>, filter: &Filter) {
    match filter.order {
        0..=8 => run_with::<8>(values, &filter.weights),
        9..=12 => run_with::<12>(values, &filter.weights),
        _ => run_with::<LONGEST>(values, &filter.weights),
    }
}

/// Runs a filter with at most `COUNT` weights.
fn run_with<'a, const COUNT: usize>(
    values: impl Iterator<Item = &'a mut f32>,
    weights: &[f32; LONGEST],
) {
    // What the results so far add to the next values
    let mut sums = [0.0; COUNT];
    for value in values {
        *value -= sums[0];
        let mut next = [0.0; COUNT];
        next[..COUNT - 1].copy_from_slice(&sums[1..]);
        for (sum, weight) in next.iter_mut().zip(weights) {
            *sum += weight * *value;
        }
        sums = next;
    }
}

fn read_weights(bits: &mut BitReader, order: usize, fine: bool) -> Result<[f32; LONGEST]> {
    let resolution = if fine { 4 } else { 3 };
    // The highest bit can be left out when it is the same as the sign.
    let width = resolution - u32::from(bits.flag()?);
    let half = f64::from(1 << (resolution - 1));
    let mut weights = [0.0f64; LONGEST];
    for last in 0..order {
        let mut number = bits.bits(width)? as i32;
        if number >> (width - 1) != 0 {
            number -= 1 << width;
        }
        let steps = if number < 0 { half + 0.5 } else { half - 0.5 };
        let reflection = (f64::from(number) * PI / 2.0 / steps).sin();
        let shorter = weights;
        for i in 0..last {
            weights[i] = shorter[i] + reflection * shorter[last - 1 - i];
        }
        weights[last] = reflection;
    }
    Ok(weights.map(|weight| weight as f32))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filter_uses_earlier_results() {
        let mut values = [1.0, 0.0, 0.0, 1.0];
        let mut weights = [0.0; LONGEST];
        weights[..2].copy_from_slice(&[0.5, 0.25]);
        run_with::<8>(values.iter_mut(), &weights);
        assert_eq!(values, [1.0, -0.5, 0.0, 1.125]);
    }

    #[test]
    fn undo_gives_the_values_back() {
        let mut weights = [0.0; LONGEST];
        weights[..3].copy_from_slice(&[0.5, -0.25, 0.125]);
        let filters = [(3..40, false), (40..90, true)].map(|(range, downward)| Filter {
            range,
            downward,
            weights,
            order: 3,
        });
        let shaping = Shaping { filters: filters.into() };
        let original: [f32; BLOCK] = std::array::from_fn(|i| (i * i % 17) as f32);
        let mut values = original;
        shaping.apply(&mut values);
        assert!(values != original);
        shaping.undo(&mut values);
        assert!(values.iter().zip(&original).all(|(a, b)| (a - b).abs() < 1e-3));
    }

    #[test]
    fn weights_with_two_steps() {
        // 3 bits for each number: 1 and -1
        let mut bits = BitReader::new(&[0b0001_1110]);
        let weights = read_weights(&mut bits, 2, false).unwrap();
        let first = (PI / 7.0).sin();
        let second = -(PI / 9.0).sin();
        assert!((f64::from(weights[0]) - (first + second * first)).abs() < 1e-6);
        assert!((f64::from(weights[1]) - second).abs() < 1e-6);
    }
}
