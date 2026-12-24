//! Temporal noise shaping: filters that run along the spectrum.

use crate::bits::BitReader;
use crate::channel::Arrangement;
use crate::error::{DecodeError, Result};
use crate::filterbank::{Sequence, BLOCK, SHORT};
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
    weights: Vec<f32>,
}

impl Shaping {
    /// Reads the filters. They do not reach above the band `limit`.
    pub fn read(bits: &mut BitReader, arrangement: &Arrangement, limit: usize) -> Result<Self> {
        let short = arrangement.sequence == Sequence::Short;
        let (windows, count_bits, length_bits, order_bits, highest_order) =
            if short { (8, 1, 4, 3, 7) } else { (1, 2, 6, 5, 20) };
        let limit = limit.min(arrangement.bands);
        let mut filters = Vec::new();
        for window in 0..windows {
            let count = bits.bits(count_bits)?;
            let fine = count > 0 && bits.flag()?;
            let mut top = arrangement.ends.len();
            for _ in 0..count {
                let bottom = top.saturating_sub(bits.size(length_bits)?);
                let order = bits.size(order_bits)?;
                if order > highest_order {
                    return Err(DecodeError::Invalid("a filter is too long"));
                }
                if order > 0 {
                    let downward = bits.flag()?;
                    let weights = read_weights(bits, order, fine)?;
                    let start = window * SHORT + arrangement.start(bottom.min(limit));
                    let end = window * SHORT + arrangement.start(top.min(limit));
                    filters.push(Filter { range: start..end, downward, weights });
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
                run(part.iter_mut().rev(), &filter.weights);
            } else {
                run(part.iter_mut(), &filter.weights);
            }
        }
    }
}

fn run<'a>(values: impl Iterator<Item = &'a mut f32>, weights: &[f32]) {
    // The latest result is at `newest`, and the one before is after it.
    let mut results = [0.0; 32];
    let mut newest = 0;
    for value in values {
        for (i, weight) in weights.iter().enumerate() {
            *value -= weight * results[(newest + i) % 32];
        }
        newest = (newest + 31) % 32;
        results[newest] = *value;
    }
}

fn read_weights(bits: &mut BitReader, order: usize, fine: bool) -> Result<Vec<f32>> {
    let resolution = if fine { 4 } else { 3 };
    // The highest bit can be left out when it is the same as the sign.
    let width = resolution - u32::from(bits.flag()?);
    let half = f64::from(1 << (resolution - 1));
    let mut weights: Vec<f64> = Vec::with_capacity(order);
    for _ in 0..order {
        let mut number = bits.bits(width)? as i32;
        if number >> (width - 1) != 0 {
            number -= 1 << width;
        }
        let steps = if number < 0 { half + 0.5 } else { half - 0.5 };
        let reflection = (f64::from(number) * PI / 2.0 / steps).sin();
        let last = weights.len();
        let longer = (0..last).map(|i| weights[i] + reflection * weights[last - 1 - i]);
        weights = longer.chain([reflection]).collect();
    }
    Ok(weights.into_iter().map(|weight| weight as f32).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filter_uses_earlier_results() {
        let mut values = [1.0, 0.0, 0.0, 1.0];
        run(values.iter_mut(), &[0.5, 0.25]);
        assert_eq!(values, [1.0, -0.5, 0.0, 1.125]);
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
