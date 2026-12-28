//! Predictions from earlier blocks. AAC Main and AAC LTP each have their own kind.

use crate::bits::BitReader;
use crate::channel::{Arrangement, Channel, Content};
use crate::error::{DecodeError, Result};
use crate::filterbank::BLOCK;

/// The kinds of AAC.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Profile {
    /// Predicts each coefficient from the last two blocks. This has the number of bands that can
    /// use it.
    Main { bands: usize },
    /// Does not predict.
    LowComplexity,
    /// Predicts the sound from a time before, with "long term prediction".
    LongTerm,
    /// AAC LD, which has shorter blocks. It can also predict the sound.
    LowDelay,
    /// AAC ELD, which has another filterbank.
    EnhancedLowDelay,
}

impl Profile {
    /// How many blocks to keep for predictions.
    pub fn history(self) -> usize {
        match self {
            Profile::LongTerm => 2,
            Profile::LowDelay => 3,
            _ => 0,
        }
    }

    /// AAC Main for the number of a sample rate.
    pub fn main(rate_index: usize) -> Self {
        const BANDS: [usize; 12] = [33, 33, 38, 40, 40, 40, 41, 41, 37, 37, 37, 34];
        Profile::Main { bands: BANDS[rate_index.min(BANDS.len() - 1)] }
    }
}

/// What a block says about its prediction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Prediction {
    Missing,
    Coefficients {
        /// The group of coefficients that starts again after this block.
        restart: Option<usize>,
        /// A bit for each band that uses the prediction.
        used: u64,
    },
    Sound {
        /// How many samples to go back, if it is not the same as the last time.
        lag: Option<usize>,
        factor: f32,
        /// A bit for each band that uses the prediction.
        used: u64,
    },
}

/// A bit for each of `count` bands, starting with the lowest one.
fn read_used(bits: &mut BitReader, count: usize) -> Result<u64> {
    (0..count).try_fold(0, |used, band| Ok(used | u64::from(bits.flag()?) << band))
}

impl Prediction {
    /// Reads the data for a block with so many bands, when there are some.
    pub fn read(bits: &mut BitReader, profile: Profile, count: usize) -> Result<Self> {
        match profile {
            Profile::Main { bands } => {
                let restart = if bits.flag()? {
                    let group = bits.size(5)?;
                    if !(1..=GROUPS).contains(&group) {
                        return Err(DecodeError::Invalid("a group of predictors does not exist"));
                    }
                    Some(group - 1)
                } else {
                    None
                };
                let used = read_used(bits, count.min(bands))?;
                Ok(Prediction::Coefficients { restart, used })
            }
            Profile::LongTerm | Profile::LowDelay => {
                const FACTORS: [f32; 8] = [
                    0.570829, 0.696616, 0.813004, 0.911304, 0.984900, 1.067894, 1.194601, 1.369533,
                ];
                const BANDS: usize = 40;
                if !bits.flag()? {
                    return Ok(Prediction::Missing);
                }
                let lag = match profile {
                    Profile::LongTerm => Some(bits.size(11)?),
                    _ => bits.flag()?.then(|| bits.size(10)).transpose()?,
                };
                let factor = FACTORS[bits.size(3)?];
                let used = read_used(bits, count.min(BANDS))?;
                Ok(Prediction::Sound { lag, factor, used })
            }
            _ => Err(DecodeError::Invalid("AAC-LC has no prediction from earlier blocks")),
        }
    }
}

/// Every so many coefficients belong to the same group.
const GROUPS: usize = 30;
/// The most coefficients that can be predicted.
const COEFFICIENTS: usize = 672;

/// Predicts the coefficients of a channel for AAC Main.
///
/// Each coefficient has a filter with two steps, which adapts to the blocks before.
pub(crate) struct Predictor {
    /// The last values in both steps.
    values: [[f32; COEFFICIENTS]; 2],
    /// How much the values have to do with the next ones, and their power. Both are smooth.
    relations: [[f32; COEFFICIENTS]; 2],
    powers: [[f32; COEFFICIENTS]; 2],
}

/// The encoder has to get the same numbers, so they are kept with 16 bits.
fn cut(value: f32) -> f32 {
    f32::from_bits(value.to_bits() & 0xffff_0000)
}

/// Like `cut`, but gives the closest number.
fn rounded(value: f32) -> f32 {
    cut(f32::from_bits(value.to_bits().wrapping_add(0x8000)))
}

impl Predictor {
    pub fn new() -> Self {
        Predictor {
            values: [[0.0; COEFFICIENTS]; 2],
            relations: [[0.0; COEFFICIENTS]; 2],
            powers: [[1.0; COEFFICIENTS]; 2],
        }
    }

    fn restart(&mut self, coefficients: impl Iterator<Item = usize>) {
        for i in coefficients {
            for step in 0..2 {
                self.values[step][i] = 0.0;
                self.relations[step][i] = 0.0;
                self.powers[step][i] = 1.0;
            }
        }
    }

    /// Adds the prediction to the spectrum of a block, and learns from the result. Bands with noise
    /// have to be empty, and so do those that are copied from another channel.
    pub fn run(&mut self, channel: &mut Channel, bands: usize) {
        let arrangement = &channel.arrangement;
        if arrangement.is_short() {
            self.restart(0..COEFFICIENTS);
            return;
        }
        let (restart, used) = match arrangement.prediction {
            Prediction::Coefficients { restart, used } => (restart, used),
            _ => (None, 0),
        };
        for band in 0..bands.min(arrangement.ends.len()) {
            let add = used >> band & 1 == 1;
            for i in arrangement.start(band)..arrangement.start(band + 1) {
                self.step(i, add, &mut channel.spectrum[i]);
            }
        }
        if let Some(group) = restart {
            self.restart((group..COEFFICIENTS).step_by(GROUPS));
        }
        // Noise is different in every decoder, so there is nothing to learn from it.
        for (band, content) in channel.contents.iter().enumerate().take(bands) {
            if *content == Content::Noise {
                self.restart(arrangement.start(band)..arrangement.start(band + 1));
            }
        }
    }

    #[inline]
    fn step(&mut self, i: usize, add: bool, value: &mut f32) {
        /// How fast the filter forgets the values, and what it learned from them.
        const KEEP: f32 = 61.0 / 64.0;
        const REMEMBER: f32 = 29.0 / 32.0;

        let old = self.values.map(|list| list[i]);
        let weight = |step: usize| {
            let power = self.powers[step][i];
            if power > 1.0 {
                self.relations[step][i] * rounded(KEEP / power)
            } else {
                0.0
            }
        };
        let weights = [weight(0), weight(1)];
        if add {
            *value += rounded(weights[0] * old[0] + weights[1] * old[1]);
        }
        // Only damaged files have larger values. Their squares could get infinite.
        *value = value.clamp(-1e15, 1e15);
        // What is left to predict in each step
        let rest = [*value, *value - weights[0] * old[0]];
        for step in 0..2 {
            let (old, rest) = (old[step], rest[step]);
            let (relation, power) = (&mut self.relations[step][i], &mut self.powers[step][i]);
            *relation = cut(REMEMBER * *relation + old * rest);
            *power = cut(REMEMBER * *power + 0.5 * (old * old + rest * rest));
        }
        self.values[1][i] = cut(KEEP * (old[0] - weights[0] * rest[0]));
        self.values[0][i] = cut(KEEP * rest[0]);
    }
}

/// Adds a predicted spectrum to the bands that use it.
pub(crate) fn add_bands(
    arrangement: &Arrangement,
    used: u64,
    predicted: &[f32; BLOCK],
    spectrum: &mut [f32; BLOCK],
) {
    for band in (0..arrangement.bands).filter(|&band| band < 64 && used >> band & 1 == 1) {
        let range = arrangement.start(band)..arrangement.start(band + 1);
        for (value, predicted) in spectrum[range.clone()].iter_mut().zip(&predicted[range]) {
            *value += predicted;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tables::bands::bands;

    #[test]
    fn learns_steady_values() {
        let mut predictor = Predictor::new();
        // The value that is needed next to the prediction gets smaller.
        let mut first = 0.0;
        for block in 0..60 {
            let mut value = 0.0;
            let before = predictor.values.map(|list| list[5]);
            let mut copy = Predictor { ..predictor };
            copy.step(5, true, &mut value);
            let left = 1000.0 - value;
            if block == 1 {
                first = left;
            }
            if block == 59 {
                assert!(left.abs() < first.abs() / 4.0, "{left} {first}");
            }
            assert_eq!(before, predictor.values.map(|list| list[5]));
            predictor.step(5, false, &mut 1000.0);
        }
        predictor.restart((5..COEFFICIENTS).step_by(GROUPS));
        let mut value = 7.0;
        predictor.step(5, true, &mut value);
        assert_eq!(value, 7.0);
    }

    #[test]
    fn stays_finite() {
        let mut predictor = Predictor::new();
        for _ in 0..1000 {
            let mut value = 1e17;
            predictor.step(0, true, &mut value);
            assert!(value.is_finite());
        }
        assert!(predictor.powers[0][0].is_finite() && predictor.relations[0][0].is_finite());
    }

    #[test]
    fn all_predicted_bands_have_a_predictor() {
        for rate in 0..12 {
            let Profile::Main { bands: count } = Profile::main(rate) else { unreachable!() };
            assert!(usize::from(bands(rate, BLOCK).long[count - 1]) <= COEFFICIENTS);
        }
    }
}
