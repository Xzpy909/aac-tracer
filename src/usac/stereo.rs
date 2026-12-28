//! What the channels of a pair share, and how one is predicted from the other.

use super::channel::Channel;
use crate::bits::BitReader;
use crate::channel::{read_change, Arrangement};
use crate::error::Result;
use crate::filterbank::{Sequence, Shape, BLOCK};
use crate::tables::usac::{SINES, SINES_BEFORE};

/// How left and right are stored, for all bands of a pair.
pub(crate) enum Stereo {
    Apart,
    /// The bands with a mark have the middle and the difference.
    Middle(Vec<bool>),
    Predicted(Prediction),
}

/// Half the sum of the channels, or half their difference, and what is left of the other one after a
/// prediction.
pub(crate) struct Prediction {
    /// For each band, or nothing if it is stored as left and right: how much of the first signal is
    /// in the second one, in tenths. The other number is for the first signal with all its waves
    /// turned by a quarter.
    factors: Vec<Option<[i32; 2]>>,
    /// The first signal is the difference.
    reversed: bool,
    /// Whether the waves that are turned are used.
    turned: bool,
    /// Whether they depend on the block before.
    from_before: bool,
}

/// What a pair keeps from one block to the next.
pub(crate) struct State {
    /// The factors of the last group of windows.
    factors: [[i32; 2]; MOST_BANDS],
    /// Both spectra, before they become sound.
    spectra: [Box<[f32; BLOCK]>; 2],
    /// Whether they are from short windows.
    short: bool,
}

/// No block has more bands.
const MOST_BANDS: usize = 64;

impl State {
    pub fn new() -> Self {
        let spectrum = || Box::new([0.0; BLOCK]);
        State { factors: [[0; 2]; MOST_BANDS], spectra: [spectrum(), spectrum()], short: false }
    }

    /// For pairs that do not share their windows.
    pub fn forget_factors(&mut self) {
        self.factors = [[0; 2]; MOST_BANDS];
    }

    pub fn keep(&mut self, left: &Channel, right: &Channel) {
        self.spectra[0].copy_from_slice(&left.spectrum[..]);
        self.spectra[1].copy_from_slice(&right.spectrum[..]);
        self.short = left.arrangement.is_short();
    }
}

impl Stereo {
    /// Reads how the channels of a pair with this arrangement depend on each other.
    pub fn read(
        bits: &mut BitReader,
        arrangement: &Arrangement,
        independent: bool,
        state: &mut State,
    ) -> Result<Self> {
        let count = arrangement.group_count * arrangement.bands;
        let mode = bits.bits(2)?;
        if mode != 3 || state.short != arrangement.is_short() {
            state.forget_factors();
        }
        Ok(match mode {
            0 => Stereo::Apart,
            1 => Stereo::Middle((0..count).map(|_| bits.flag()).collect::<Result<_>>()?),
            2 => Stereo::Middle(vec![true; count]),
            _ => Stereo::Predicted(Prediction::read(bits, arrangement, independent, state)?),
        })
    }

    /// Makes left and right. `before` is the shape at the end of the last block.
    pub fn apply(
        &self,
        arrangement: &Arrangement,
        before: Shape,
        state: &State,
        left: &mut [f32; BLOCK],
        right: &mut [f32; BLOCK],
    ) {
        match self {
            Stereo::Apart => {}
            Stereo::Middle(mask) => {
                for band in arrangement.group_bands().filter(|band| mask[band.index]) {
                    for i in band.ranges().flatten() {
                        (left[i], right[i]) = (left[i] + right[i], left[i] - right[i]);
                    }
                }
            }
            Stereo::Predicted(prediction) => {
                prediction.apply(arrangement, before, state, left, right);
            }
        }
    }
}

impl Prediction {
    fn read(
        bits: &mut BitReader,
        arrangement: &Arrangement,
        independent: bool,
        state: &mut State,
    ) -> Result<Self> {
        let (groups, bands) = (arrangement.group_count, arrangement.bands);
        // Two bands always share their data.
        let mut used = vec![true; groups * bands];
        if !bits.flag()? {
            for group in used.chunks_mut(bands.max(1)) {
                for pair in group.chunks_mut(2) {
                    pair.fill(bits.flag()?);
                }
            }
        }
        let reversed = bits.flag()?;
        let turned = bits.flag()?;
        let from_before = turned && !independent && bits.flag()?;
        let in_time = !independent && bits.flag()?;

        let mut factors = Vec::with_capacity(used.len());
        for group in used.chunks(bands.max(1)) {
            let mut below = [0; 2];
            for (i, pair) in group.chunks(2).enumerate() {
                let last = if in_time { state.factors[2 * i] } else { below };
                let mut now = [0; 2];
                if pair[0] {
                    // Only damaged data can have more.
                    let mut read = |last: i32| Ok((last - read_change(bits)?).clamp(-1000, 1000));
                    now[0] = read(last[0])?;
                    if turned {
                        now[1] = read(last[1])?;
                    }
                }
                (state.factors[2 * i], below) = (now, now);
                factors.extend(pair.iter().map(|used| used.then_some(now)));
            }
            state.factors[bands..].fill([0; 2]);
        }
        Ok(Prediction { factors, reversed, turned, from_before })
    }

    fn apply(
        &self,
        arrangement: &Arrangement,
        before: Shape,
        state: &State,
        left: &mut [f32; BLOCK],
        right: &mut [f32; BLOCK],
    ) {
        let sign = if self.reversed { -1.0 } else { 1.0 };
        let mut turned = [0.0; BLOCK];
        if self.turned {
            let mut first = *left;
            for band in arrangement.group_bands() {
                if self.factors[band.index].is_none() {
                    for i in band.ranges().flatten() {
                        first[i] = (left[i] + sign * right[i]) / 2.0;
                    }
                }
            }
            let short = arrangement.is_short();
            let window = arrangement.window();
            let block = if short { 8 * window } else { window };
            let mut last = None;
            if self.from_before && state.short == short {
                let [a, b] =
                    [&state.spectra[0], &state.spectra[1]].map(|s| &s[block - window..block]);
                last = Some(a.iter().zip(b).map(|(a, b)| (a + sign * b) / 2.0).collect::<Vec<_>>());
            }
            let mut last = last.as_deref();
            let Arrangement { sequence, shape, .. } = *arrangement;
            let mut start = before;
            for (first, turned) in first[..block].chunks(window).zip(turned.chunks_mut(window)) {
                turn(first, last, sequence, [start, shape], turned);
                last = Some(first);
                start = shape;
            }
        }
        for band in arrangement.group_bands() {
            let Some([factor, turned_factor]) =
                self.factors[band.index].map(|f| f.map(|f| f as f32 / 10.0))
            else {
                continue;
            };
            for i in band.ranges().flatten() {
                let first = left[i];
                let second = right[i] - factor * first - turned_factor * turned[i];
                (left[i], right[i]) = (first + second, sign * (first - second));
            }
        }
    }
}

/// Turns the waves in the spectrum of a window by a quarter, which means that it gets a spectrum of
/// sines from one of cosines. This is not exact. `before` is the spectrum of the window before.
fn turn(
    spectrum: &[f32],
    before: Option<&[f32]>,
    sequence: Sequence,
    shapes: [Shape; 2],
    result: &mut [f32],
) {
    let (form, after_short) = match sequence {
        Sequence::Long | Sequence::Short => (0, 0),
        Sequence::Start => (1, 0),
        Sequence::Stop => (2, 1),
        Sequence::StopStart => (3, 1),
    };
    let [start, end] = shapes.map(|shape| shape as usize);
    let count = spectrum.len();
    let sum = |values: &[f32], filter: &[i16; 7], i: usize| -> f32 {
        // Beyond both ends, the values are repeated from back to front.
        let value = |k: usize| match (i + k).checked_sub(3) {
            None => values[2 - i - k],
            Some(place) => values[place.min(2 * count - 1 - place)],
        };
        filter.iter().enumerate().map(|(k, &factor)| f32::from(factor) * value(k)).sum()
    };
    for (i, result) in result.iter_mut().enumerate() {
        let mut total = sum(spectrum, &SINES[form][start][end], i);
        if let Some(before) = before {
            let part = sum(before, &SINES_BEFORE[after_short][start], i);
            total += if i % 2 == 0 { -part } else { part };
        }
        *result = total / 32768.0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    const COUNT: usize = 128;

    /// The first half of a window, with a slope of `length` samples in the middle.
    fn slope(shape: Shape, length: usize) -> Vec<f64> {
        let steps: Vec<f64> = match shape {
            Shape::Sine => {
                (0..length).map(|i| ((i as f64 + 0.5) * PI / 2.0 / length as f64).sin()).collect()
            }
            Shape::Kaiser => {
                let bessel = |x: f64| {
                    let mut part = 1.0;
                    (1..60).fold(1.0, |sum, k| {
                        part *= (x / 2.0 / f64::from(k)).powi(2);
                        sum + part
                    })
                };
                let alpha = if length == COUNT { 4.0 } else { 6.0 };
                let kaiser = |i: usize| {
                    let place = 2.0 * i as f64 / length as f64 - 1.0;
                    bessel(PI * alpha * (1.0 - place * place).sqrt())
                };
                let whole: f64 = (0..=length).map(kaiser).sum();
                let mut sum = 0.0;
                (0..length)
                    .map(|i| {
                        sum += kaiser(i);
                        (sum / whole).sqrt()
                    })
                    .collect()
            }
        };
        let flat = (COUNT - length) / 2;
        [vec![0.0; flat], steps, vec![1.0; flat]].concat()
    }

    /// The cosines or the sines of twice `COUNT` samples.
    fn waves(samples: &[f64], wave: fn(f64) -> f64) -> Vec<f32> {
        let step = PI / COUNT as f64;
        let place = |n: usize| n as f64 + 0.5 + COUNT as f64 / 2.0;
        (0..COUNT)
            .map(|k| {
                let parts = samples.iter().enumerate();
                parts.map(|(n, x)| x * wave(step * place(n) * (k as f64 + 0.5))).sum::<f64>() as f32
            })
            .collect()
    }

    /// The whole table, with the order of its shapes and all signs, has to fit to the windows.
    #[test]
    fn sines_from_cosines() {
        let mut seed = 1u32;
        let samples: Vec<f64> = (0..COUNT)
            .map(|_| {
                seed = seed.wrapping_mul(69069).wrapping_add(5);
                f64::from(seed) / f64::from(u32::MAX) - 0.5
            })
            .collect();
        let forms = [
            (Sequence::Long, COUNT, COUNT),
            (Sequence::Start, COUNT, COUNT / 8),
            (Sequence::Stop, COUNT / 8, COUNT),
            (Sequence::StopStart, COUNT / 8, COUNT / 8),
        ];
        let both = [Shape::Sine, Shape::Kaiser];
        for (sequence, rise, fall) in forms {
            for (start, end) in both.iter().flat_map(|&a| both.map(|b| (a, b))) {
                let [rise, fall] = [slope(start, rise), slope(end, fall)];
                // There is sound only in one half, so that only one block next to it matters.
                for first in [true, false] {
                    let silence = vec![0.0; COUNT];
                    let apply = |window: &[f64]| -> Vec<f64> {
                        samples.iter().zip(window).map(|(a, b)| a * b).collect()
                    };
                    let backwards = |slope: &[f64]| slope.iter().rev().copied().collect::<Vec<_>>();
                    let (now, before) = if first {
                        let before = [silence.clone(), apply(&backwards(&rise))].concat();
                        ([apply(&rise), silence].concat(), before)
                    } else {
                        ([silence.clone(), apply(&backwards(&fall))].concat(), vec![0.0; 2 * COUNT])
                    };
                    let [cosines, before] = [now.clone(), before].map(|s| waves(&s, f64::cos));
                    let sines = waves(&now, f64::sin);
                    let mut found = [0.0; COUNT];
                    turn(&cosines, Some(&before), sequence, [start, end], &mut found);
                    let power = |values: &[f32]| values.iter().map(|v| v * v).sum::<f32>();
                    let wrong: Vec<f32> = sines.iter().zip(found).map(|(a, b)| a - b).collect();
                    let share = power(&wrong) / power(&sines);
                    // The end needs the block after it to be exact.
                    let limit = if first { 0.09 } else { 0.6 };
                    assert!(share < limit, "{sequence:?} {start:?} {end:?} {first}: {share}");
                }
            }
        }
    }
}
