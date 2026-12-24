//! Parametric stereo: makes two channels from one, for HE-AAC version 2.
//!
//! The stream says for each band how loud it is on both sides, and how much the sides have in
//! common. What they do not have in common is made from the sound itself, by filters that change
//! its phase.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::filterbank::Complex;
use crate::highs::sound::{COLUMNS, EXTRA};
use crate::subbands::{Column, BANDS};
use crate::tables::trees::{self, Tree};
use std::f64::consts::PI;

/// The bands that have their own stereo image.
const PARTS: usize = 20;
/// The most values that a stream can have for the bands.
const FINEST: usize = 34;

/// Subbands that are divided further.
const DIVIDED: usize = 3;
/// How many pieces that gives.
const PIECES: usize = 10;
/// Samples before the current one that this needs. It needs as many after it.
const REACH: usize = EXTRA;

/// Pieces and subbands that have the long filters. Those above are only delayed.
const FILTERED: usize = PIECES + 23 - DIVIDED;
/// The number of pieces and subbands together. The pieces are first.
const ALL: usize = PIECES + BANDS - DIVIDED;

/// The middle of each piece, in eighths of a subband. Those below 0 belong to the lowest subband.
const PIECE_CENTERS: [i32; PIECES] = [1, 3, 5, 7, -3, -1, 14, 10, 18, 22];
/// The band of each piece.
const PIECE_PARTS: [usize; PIECES] = [0, 1, 2, 3, 1, 0, 5, 4, 6, 7];
/// Where the bands from number 8 on start, in subbands.
const BORDERS: [usize; PARTS - 8] = [3, 4, 5, 6, 7, 8, 9, 11, 14, 18, 23, 35];

/// The first half of the filters that divide subbands, with the middle.
const EIGHT: [f64; 7] = [
    0.00746082949812,
    0.02270420949825,
    0.04546865930473,
    0.07266113929591,
    0.09885108575264,
    0.11793710567217,
    0.125,
];
const TWO: [f64; 7] = [0.0, 0.01899487526049, 0.0, -0.07293139167538, 0.0, 0.30596630545168, 0.5];

/// The delays of the three filters after each other, and their factors.
const DELAYS: [usize; 3] = [3, 4, 5];
const FACTORS: [f64; 3] = [0.65143905753106, 0.56471812200776, 0.48954165955695];
/// How far the filters turn the phase, for the fractions of their delays. The last is for the
/// delay before them.
const TURNS: [f64; 4] = [0.43, 0.75, 0.347, 0.39];

/// The differences in loudness that can be stored, in dB.
const LOUDNESS: [f64; 8] = [0.0, 2.0, 4.0, 7.0, 10.0, 14.0, 18.0, 25.0];
const FINE_LOUDNESS: [f64; 16] =
    [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 13.0, 16.0, 19.0, 22.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0];
/// How much the sides can have in common.
const COHERENCE: [f64; 8] = [1.0, 0.937, 0.84118, 0.60092, 0.36764, 0.0, -0.589, -1.0];

type Values = [i32; FINEST];

/// The settings and the data of the stream.
struct Stream {
    /// How the loudness is stored, and how the common part is stored. Without a number there is
    /// no difference between the sides.
    loudness: Option<usize>,
    coherence: Option<usize>,
    /// The last values.
    last: [Values; 2],
    /// The values for the next block, with the sample where each of them is reached.
    envelopes: Vec<(usize, [Values; 2])>,
}

/// How to mix the sound and its changed version: the first and second factor for the left side,
/// and then for the right side.
type Mix = [f32; 4];

pub(crate) struct Parametric {
    stream: Stream,
    /// The last samples of the lowest subbands.
    before: [[Complex; DIVIDED]; REACH],
    filters: Filters,
    mixes: [Mix; PARTS],
    /// The part of the filters for each subband that is divided: factors for each sample.
    eight: [[Complex; 2 * REACH + 1]; 8],
    two: [f32; 2 * REACH + 1],
}

impl Parametric {
    pub fn new() -> Self {
        let mirrored = |half: &[f64; 7], n: usize| half[n.min(2 * REACH - n)];
        let eight = std::array::from_fn(|k| {
            std::array::from_fn(|n| {
                let angle = -2.0 * PI / 8.0 * (k as f64 + 0.5) * (n as f64 - REACH as f64);
                Complex::from_angle(angle, mirrored(&EIGHT, n))
            })
        });
        Parametric {
            stream: Stream {
                loudness: None,
                coherence: None,
                last: [[0; FINEST]; 2],
                envelopes: Vec::new(),
            },
            before: Default::default(),
            filters: Filters::new(),
            mixes: [[1.0, 0.0, 1.0, 0.0]; PARTS],
            eight,
            two: std::array::from_fn(|n| mirrored(&TWO, n) as f32),
        }
    }

    /// Reads the data for the next block.
    pub fn read(&mut self, bits: &mut BitReader) -> Result<()> {
        self.stream.read(bits)
    }

    /// Makes the left and the right channel from the subbands of a block, and the samples after it.
    pub fn split(&mut self, columns: &[Column]) -> [Vec<Column>; 2] {
        let mut sides = [Vec::with_capacity(COLUMNS), Vec::with_capacity(COLUMNS)];
        let mut lowest = self.before.to_vec();
        lowest.extend(columns.iter().map(|column| [column[0], column[1], column[2]]));
        self.before.copy_from_slice(&lowest[COLUMNS..COLUMNS + REACH]);

        let fine = self.stream.loudness.is_some_and(|mode| mode >= 3);
        let other_mix = self.stream.coherence.is_some_and(|mode| mode >= 3);
        let mut start = 0;
        for (end, [loudness, coherence]) in self.stream.take() {
            let goals: [Mix; PARTS] =
                std::array::from_fn(|i| mix(loudness[i], coherence[i], fine, other_mix));
            let steps: [Mix; PARTS] = std::array::from_fn(|i| {
                std::array::from_fn(|j| (goals[i][j] - self.mixes[i][j]) / (end - start) as f32)
            });
            for i in start..end {
                for (mix, step) in self.mixes.iter_mut().zip(&steps) {
                    mix.iter_mut().zip(step).for_each(|(value, step)| *value += step);
                }
                let mut sound = [Complex::default(); ALL];
                self.divide(&lowest[i..=i + 2 * REACH], &mut sound);
                sound[PIECES..].copy_from_slice(&columns[i][DIVIDED..]);
                let changed = self.filters.run(&sound);

                let mut both = [[Complex::default(); BANDS]; 2];
                for (k, (a, b)) in sound.iter().zip(&changed).enumerate() {
                    let mix = &self.mixes[part(k)];
                    for (column, factors) in both.iter_mut().zip(mix.chunks_exact(2)) {
                        let value = &mut column[subband(k)];
                        value.re += a.re * factors[0] + b.re * factors[1];
                        value.im += a.im * factors[0] + b.im * factors[1];
                    }
                }
                for (side, column) in sides.iter_mut().zip(both) {
                    side.push(column);
                }
            }
            self.mixes = goals;
            start = end;
        }
        sides
    }

    /// Divides the lowest subbands into pieces. The current sample is in the middle.
    fn divide(&self, samples: &[[Complex; DIVIDED]], pieces: &mut [Complex]) {
        for (k, factors) in self.eight.iter().enumerate() {
            // Two of the filters let through what others leave out.
            let piece = &mut pieces[[0, 1, 2, 3, 3, 2, 4, 5][k]];
            for (sample, factor) in samples.iter().zip(factors) {
                let value = sample[0].times(*factor);
                piece.re += value.re;
                piece.im += value.im;
            }
        }
        for band in 1..DIVIDED {
            let mut sum = Complex::default();
            for (sample, factor) in samples.iter().zip(&self.two) {
                sum.re += sample[band].re * factor;
                sum.im += sample[band].im * factor;
            }
            let middle = samples[REACH][band];
            pieces[4 + 2 * band] = sum;
            pieces[5 + 2 * band] = Complex { re: middle.re - sum.re, im: middle.im - sum.im };
        }
    }
}

/// The band that a piece or subband belongs to.
fn part(k: usize) -> usize {
    match k.checked_sub(PIECES) {
        None => PIECE_PARTS[k],
        Some(k) => 7 + BORDERS.partition_point(|&border| border <= k + DIVIDED),
    }
}

/// The subband that a piece or subband is in.
fn subband(k: usize) -> usize {
    match k {
        0..=5 => 0,
        6..=7 => 1,
        8..=9 => 2,
        _ => k - PIECES + DIVIDED,
    }
}

impl Stream {
    fn read(&mut self, bits: &mut BitReader) -> Result<()> {
        self.envelopes.clear();
        if bits.flag()? {
            let mut mode = || Ok(if bits.flag()? { Some(bits.size(3)?) } else { None });
            self.loudness = mode()?;
            self.coherence = mode()?;
            // Differences in phase. They are at the end, and not used.
            bits.flag()?;
            if self.loudness.max(self.coherence) > Some(5) {
                (self.loudness, self.coherence) = (None, None);
                return Err(DecodeError::Invalid("the stereo image has an unknown form"));
            }
        }
        let free = bits.flag()?;
        let mut count = bits.size(2)?;
        let mut ends: Vec<usize> = Vec::new();
        if free {
            count += 1;
            for _ in 0..count {
                ends.push(bits.size(5)? + 1);
            }
        } else {
            count = [0, 1, 2, 4][count];
            ends.extend((1..=count).map(|i| i * COLUMNS / count));
        }

        let mut lists = [vec![[0; FINEST]; count], vec![[0; FINEST]; count]];
        let modes = [self.loudness, self.coherence];
        for (i, (list, mode)) in lists.iter_mut().zip(modes).enumerate() {
            let Some(mode) = mode else { continue };
            let (trees, range): ([&Tree; 2], _) = match (i, mode >= 3) {
                (0, false) => ([trees::INTENSITY_FREQUENCY, trees::INTENSITY_TIME], -7..=7),
                (0, true) => {
                    ([trees::FINE_INTENSITY_FREQUENCY, trees::FINE_INTENSITY_TIME], -15..=15)
                }
                _ => ([trees::COHERENCE_FREQUENCY, trees::COHERENCE_TIME], 0..=7),
            };
            // With 10 values, each is for two bands.
            let (values, width) = [(10, 2), (20, 1), (34, 1)][mode % 3];
            let mut before = self.last[i];
            for envelope in list.iter_mut() {
                let from_time = bits.flag()?;
                let mut below = 0;
                for k in 0..values {
                    let change = bits.number(trees[usize::from(from_time)])?;
                    let old = if from_time { before[k * width] } else { below };
                    below = (old + change).clamp(*range.start(), *range.end());
                    envelope[k * width..(k + 1) * width].fill(below);
                }
                before = *envelope;
            }
        }

        let [loudness, coherence] = lists;
        let mut envelopes: Vec<_> = ends
            .into_iter()
            .zip(loudness.into_iter().zip(coherence).map(|(a, b)| [a, b]))
            .collect();
        if let Some(&(end, values)) = envelopes.last() {
            self.last = values;
            if end < COLUMNS {
                envelopes.push((COLUMNS, values));
            }
            // Every envelope has at least one sample.
            let count = envelopes.len();
            let mut start = 0;
            for (i, (end, _)) in envelopes.iter_mut().enumerate() {
                *end = (*end).min(COLUMNS + 1 + i - count).max(start + 1);
                start = *end;
            }
        }
        self.envelopes = envelopes;

        Ok(())
    }

    /// The envelopes for the next block. The last values stay if there are no new ones.
    fn take(&mut self) -> Vec<(usize, [Values; 2])> {
        let mut envelopes = std::mem::take(&mut self.envelopes);
        if envelopes.is_empty() {
            for (values, mode) in self.last.iter_mut().zip([self.loudness, self.coherence]) {
                if mode.is_none() {
                    *values = [0; FINEST];
                }
            }
            envelopes.push((COLUMNS, self.last));
        }
        for (_, both) in &mut envelopes {
            for (values, mode) in both.iter_mut().zip([self.loudness, self.coherence]) {
                if mode.is_some_and(|mode| mode % 3 == 2) {
                    join_bands(values);
                }
            }
        }
        envelopes
    }
}

/// Makes values for 20 bands from those for 34.
fn join_bands(v: &mut Values) {
    let mut joined = [0; FINEST];
    joined[..PARTS].copy_from_slice(&[
        (2 * v[0] + v[1]) / 3,
        (v[1] + 2 * v[2]) / 3,
        (2 * v[3] + v[4]) / 3,
        (v[4] + 2 * v[5]) / 3,
        (v[6] + v[7]) >> 1,
        (v[8] + v[9]) >> 1,
        v[10],
        v[11],
        (v[12] + v[13]) >> 1,
        (v[14] + v[15]) >> 1,
        v[16],
        v[17],
        v[18],
        v[19],
        (v[20] + v[21]) >> 1,
        (v[22] + v[23]) >> 1,
        (v[24] + v[25]) >> 1,
        (v[26] + v[27]) >> 1,
        (v[28] + v[29] + v[30] + v[31]) >> 2,
        (v[32] + v[33]) >> 1,
    ]);
    *v = joined;
}

/// Finds how to mix the sound and its changed version, which has nothing in common with it.
fn mix(loudness: i32, coherence: i32, fine: bool, other: bool) -> Mix {
    let list = if fine { &FINE_LOUDNESS[..] } else { &LOUDNESS };
    // The last values can be from a block with fine steps.
    let size = (loudness.unsigned_abs() as usize).min(list.len() - 1);
    let difference = list[size] * f64::from(loudness.signum());
    let ratio = 10f64.powf(difference / 20.0);
    let common = COHERENCE[coherence as usize];
    let factors = if other {
        // Turns the axes so that the sound itself has as much as possible.
        let common = common.max(0.05);
        let angle = (2.0 * ratio * common).atan2(ratio * ratio - 1.0) / 2.0;
        let sum = ratio + 1.0 / ratio;
        let root = (1.0 + (4.0 * common * common - 4.0) / (sum * sum)).max(0.0).sqrt();
        let spread = ((1.0 - root) / (1.0 + root)).max(0.0).sqrt().atan();
        let ((sin, cos), (small, large)) = (angle.sin_cos(), spread.sin_cos());
        [cos * large, -sin * small, sin * large, cos * small].map(|factor| factor * 2f64.sqrt())
    } else {
        let right = (2.0 / (1.0 + ratio * ratio)).sqrt();
        let left = right * ratio;
        let half = common.acos() / 2.0;
        let turn = half * (right - left) / 2f64.sqrt();
        [
            left * (turn + half).cos(),
            left * (turn + half).sin(),
            right * (turn - half).cos(),
            right * (turn - half).sin(),
        ]
    };
    factors.map(|factor| factor as f32)
}

/// Makes a version of the sound that has nothing in common with it.
struct Filters {
    /// Counts samples, to find the place in the delays.
    time: usize,
    /// The last samples of all pieces and subbands. The lower ones wait for 2 samples, then come
    /// those that wait for 14 samples, and then those that wait for 1.
    delay: [[Complex; ALL]; 14],
    /// The delays of the three filters.
    links: [[[Complex; FILTERED]; 5]; 3],
    /// The turn for each piece or subband, and how strong the filters are.
    first_turn: [Complex; FILTERED],
    turns: [[Complex; FILTERED]; 3],
    factors: [[f32; FILTERED]; 3],
    /// For each band: the highest power, which falls slowly, how far the power was below it, and
    /// the power itself. The last two are smooth.
    peak: [f32; PARTS],
    fall: [f32; PARTS],
    power: [f32; PARTS],
}

impl Filters {
    fn new() -> Self {
        let turn = |amount: f64, k: usize| {
            let center = match k.checked_sub(PIECES) {
                None => f64::from(PIECE_CENTERS[k]) / 8.0,
                Some(k) => (k + DIVIDED) as f64 + 0.5,
            };
            Complex::from_angle(-PI * amount * center, 1.0)
        };
        let strength = |k: usize| 1.0 - 0.05 * k.saturating_sub(PIECES) as f64;
        Filters {
            time: 0,
            delay: [[Complex::default(); ALL]; 14],
            links: [[[Complex::default(); FILTERED]; 5]; 3],
            first_turn: std::array::from_fn(|k| turn(TURNS[3], k)),
            turns: std::array::from_fn(|i| std::array::from_fn(|k| turn(TURNS[i], k))),
            factors: std::array::from_fn(|i| {
                std::array::from_fn(|k| (FACTORS[i] * strength(k)) as f32)
            }),
            peak: [0.0; PARTS],
            fall: [0.0; PARTS],
            power: [0.0; PARTS],
        }
    }

    fn run(&mut self, sound: &[Complex; ALL]) -> [Complex; ALL] {
        const SHORT_DELAY: usize = PIECES + 35 - DIVIDED;
        let gains = self.gains(sound);
        let mut output = [Complex::default(); ALL];
        for (k, output) in output.iter_mut().enumerate() {
            let wait = match k {
                0..FILTERED => 2,
                FILTERED..SHORT_DELAY => 14,
                _ => 1,
            };
            let mut value = self.delay[(self.time + 14 - wait) % 14][k];
            if k < FILTERED {
                value = value.times(self.first_turn[k]);
                for i in 0..3 {
                    let stored = &mut self.links[i][self.time % DELAYS[i]][k];
                    let (old, factor) = (stored.times(self.turns[i][k]), self.factors[i][k]);
                    let new =
                        Complex { re: old.re - factor * value.re, im: old.im - factor * value.im };
                    *stored =
                        Complex { re: value.re + factor * new.re, im: value.im + factor * new.im };
                    value = new;
                }
            }
            let gain = gains[part(k)];
            *output = Complex { re: value.re * gain, im: value.im * gain };
        }
        self.delay[self.time % 14] = *sound;
        // All delays have the same place again after this many samples.
        self.time = (self.time + 1) % (3 * 4 * 5 * 7);
        output
    }

    /// Makes the result quieter after a sudden sound, where it would be heard as an echo.
    fn gains(&mut self, sound: &[Complex; ALL]) -> [f32; PARTS] {
        let mut power = [0.0f32; PARTS];
        for (k, value) in sound.iter().enumerate() {
            power[part(k)] += value.re * value.re + value.im * value.im;
        }
        std::array::from_fn(|i| {
            self.peak[i] = (self.peak[i] * 0.765_928_3).max(power[i]);
            self.fall[i] += (self.peak[i] - power[i] - self.fall[i]) / 4.0;
            self.power[i] += (power[i] - self.power[i]) / 4.0;
            let fall = 1.5 * self.fall[i];
            if fall > self.power[i] {
                self.power[i] / fall
            } else {
                1.0
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixes_have_the_right_loudness() {
        for fine in [false, true] {
            for other in [false, true] {
                let steps = if fine { 15 } else { 7 };
                for loudness in -steps..=steps {
                    for coherence in 0..8 {
                        let [a, b, c, d] = mix(loudness, coherence, fine, other).map(f64::from);
                        let (left, right) = (a * a + b * b, c * c + d * d);
                        let list = if fine { &FINE_LOUDNESS[..] } else { &LOUDNESS };
                        let wanted = list[loudness.unsigned_abs() as usize];
                        let difference =
                            10.0 * (left / right).log10() * f64::from(loudness.signum());
                        assert!((left + right - 2.0).abs() < 1e-5);
                        assert!((difference - wanted).abs() < 0.01);
                        let common = (a * c + b * d) / (left * right).sqrt();
                        let mut wanted = COHERENCE[coherence as usize];
                        if other {
                            wanted = wanted.max(0.05);
                        }
                        assert!((common - wanted).abs() < 1e-3, "{common} {wanted}");
                    }
                }
            }
        }
    }

    #[test]
    fn bands_of_pieces() {
        let parts: Vec<usize> = (0..ALL).map(part).collect();
        assert_eq!(parts[..12], [0, 1, 2, 3, 1, 0, 5, 4, 6, 7, 8, 9]);
        assert_eq!(parts[ALL - 1], 19);
        // The pieces add up to the subband they are from.
        let stereo = Parametric::new();
        let mut samples = [[Complex::default(); DIVIDED]; 2 * REACH + 1];
        samples[REACH] = [Complex { re: 1.0, im: 2.0 }; DIVIDED];
        let mut pieces = [Complex::default(); PIECES];
        stereo.divide(&samples, &mut pieces);
        for band in 0..DIVIDED {
            let sum: f32 = (0..PIECES).filter(|&k| subband(k) == band).map(|k| pieces[k].im).sum();
            assert!((sum - 2.0).abs() < 1e-6);
        }
    }
}
