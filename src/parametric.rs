//! Parametric stereo: makes two channels from one, for HE-AAC version 2.
//!
//! The stream says for each band how loud it is on both sides, and how much the sides have in
//! common. What they do not have in common is made from the sound itself, by filters that change
//! its phase.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::filterbank::{Complex, Values};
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

type Steps = [i32; FINEST];

/// The settings and the data of the stream.
struct Stream {
    /// How the loudness is stored, and how the common part is stored. Without a number there is
    /// no difference between the sides.
    loudness: Option<usize>,
    coherence: Option<usize>,
    /// The last values.
    last: [Steps; 2],
    /// The values for the next block, with the sample where each of them is reached.
    envelopes: Vec<(usize, [Steps; 2])>,
}

/// How to mix the sound and its changed version: the first and second factor for the left side,
/// and then for the right side. This is a number for one band, or one for each piece and subband.
type Mix<T = f32> = [T; 4];

pub(crate) struct Parametric {
    stream: Stream,
    /// The last samples of the lowest subbands.
    before: [Values<REACH>; DIVIDED],
    filters: Filters,
    mixes: Mix<[f32; ALL]>,
    /// The filters that divide subbands: the factors of each filter, for each sample.
    eight: [Values<8>; 2 * REACH + 1],
    two: [f32; 2 * REACH + 1],
}

impl Parametric {
    pub fn new() -> Self {
        let mirrored = |half: &[f64; 7], n: usize| half[n.min(2 * REACH - n)];
        let eight = std::array::from_fn(|n| {
            let mut factors = Values::ZERO;
            for k in 0..8 {
                let angle = -2.0 * PI / 8.0 * (k as f64 + 0.5) * (n as f64 - REACH as f64);
                factors.set(k, Complex::from_angle(angle, mirrored(&EIGHT, n)));
            }
            factors
        });
        Parametric {
            stream: Stream {
                loudness: None,
                coherence: None,
                last: [[0; FINEST]; 2],
                envelopes: Vec::new(),
            },
            before: [Values::ZERO; DIVIDED],
            filters: Filters::new(),
            mixes: [[1.0; ALL], [0.0; ALL], [1.0; ALL], [0.0; ALL]],
            eight,
            two: std::array::from_fn(|n| mirrored(&TWO, n) as f32),
        }
    }

    /// Reads the data for the next block.
    pub fn read(&mut self, bits: &mut BitReader) -> Result<()> {
        self.stream.read(bits)
    }

    /// Makes the left and the right channel from the subbands of a block, and the samples after it.
    /// Calls `use_columns` with each of their columns.
    pub fn split(&mut self, columns: &[Column], mut use_columns: impl FnMut(&Column, &Column)) {
        let mut lowest = [Values::<{ REACH + COLUMNS + EXTRA }>::ZERO; DIVIDED];
        for (k, (lowest, before)) in lowest.iter_mut().zip(&mut self.before).enumerate() {
            lowest.re[..REACH].copy_from_slice(&before.re);
            lowest.im[..REACH].copy_from_slice(&before.im);
            for (i, column) in columns.iter().enumerate() {
                lowest.set(REACH + i, column.get(k));
            }
            before.re.copy_from_slice(&lowest.re[COLUMNS..COLUMNS + REACH]);
            before.im.copy_from_slice(&lowest.im[COLUMNS..COLUMNS + REACH]);
        }

        let fine = self.stream.loudness.is_some_and(|mode| mode >= 3);
        let other_mix = self.stream.coherence.is_some_and(|mode| mode >= 3);
        let mut start = 0;
        for (end, [loudness, coherence]) in self.stream.take() {
            let goals: [Mix; PARTS] =
                std::array::from_fn(|i| mix(loudness[i], coherence[i], fine, other_mix));
            let goals: Mix<[f32; ALL]> =
                std::array::from_fn(|j| std::array::from_fn(|k| goals[PART_OF[k]][j]));
            let steps: Mix<[f32; ALL]> = std::array::from_fn(|j| {
                std::array::from_fn(|k| (goals[j][k] - self.mixes[j][k]) / (end - start) as f32)
            });
            for (i, column) in columns.iter().enumerate().take(end).skip(start) {
                for (mix, step) in self.mixes.iter_mut().zip(&steps) {
                    mix.iter_mut().zip(step).for_each(|(value, step)| *value += step);
                }
                let mut sound = Values::ZERO;
                self.divide(&lowest, i, &mut sound);
                sound.re[PIECES..].copy_from_slice(&column.re[DIVIDED..]);
                sound.im[PIECES..].copy_from_slice(&column.im[DIVIDED..]);
                let changed = self.filters.run(&sound);
                let [a, b, c, d] = &self.mixes;
                use_columns(&mixed(&sound, &changed, a, b), &mixed(&sound, &changed, c, d));
            }
            self.mixes = goals;
            start = end;
        }
    }

    /// Divides the lowest subbands into pieces. The current sample is `REACH` after `start`.
    fn divide<const COUNT: usize>(
        &self,
        lowest: &[Values<COUNT>; DIVIDED],
        start: usize,
        pieces: &mut Values<ALL>,
    ) {
        let range = start..start + 2 * REACH + 1;
        let samples = |band: usize| {
            lowest[band].re[range.clone()].iter().zip(&lowest[band].im[range.clone()])
        };
        let mut eight = Values::<8>::ZERO;
        for (factors, (&re, &im)) in self.eight.iter().zip(samples(0)) {
            for k in 0..8 {
                eight.re[k] += re * factors.re[k] - im * factors.im[k];
                eight.im[k] += re * factors.im[k] + im * factors.re[k];
            }
        }
        // Two of the filters let through what others leave out.
        for (k, piece) in [0, 1, 2, 3, 3, 2, 4, 5].into_iter().enumerate() {
            pieces.re[piece] += eight.re[k];
            pieces.im[piece] += eight.im[k];
        }
        for (band, values) in lowest.iter().enumerate().skip(1) {
            let mut sum = Complex::default();
            for ((re, im), factor) in samples(band).zip(&self.two) {
                sum.re += re * factor;
                sum.im += im * factor;
            }
            let middle = values.get(start + REACH);
            pieces.set(4 + 2 * band, sum);
            let rest = Complex { re: middle.re - sum.re, im: middle.im - sum.im };
            pieces.set(5 + 2 * band, rest);
        }
    }
}

/// Mixes the sound and its changed version, and puts the pieces together again.
fn mixed(a: &Values<ALL>, b: &Values<ALL>, first: &[f32; ALL], second: &[f32; ALL]) -> Column {
    let mut sum = Values::<ALL>::ZERO;
    for k in 0..ALL {
        sum.re[k] = a.re[k] * first[k] + b.re[k] * second[k];
        sum.im[k] = a.im[k] * first[k] + b.im[k] * second[k];
    }
    let mut column = Column::ZERO;
    for k in 0..PIECES {
        column.re[subband(k)] += sum.re[k];
        column.im[subband(k)] += sum.im[k];
    }
    column.re[DIVIDED..].copy_from_slice(&sum.re[PIECES..]);
    column.im[DIVIDED..].copy_from_slice(&sum.im[PIECES..]);
    column
}

/// The band that each piece and subband belongs to.
static PART_OF: [usize; ALL] = {
    let mut list = [0; ALL];
    let (mut k, mut part) = (0, 7);
    while k < ALL {
        list[k] = if k < PIECES {
            PIECE_PARTS[k]
        } else {
            while part < PARTS - 1 && BORDERS[part - 7] <= k - PIECES + DIVIDED {
                part += 1;
            }
            part
        };
        k += 1;
    }
    list
};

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
    fn take(&mut self) -> Vec<(usize, [Steps; 2])> {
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
fn join_bands(v: &mut Steps) {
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
    delay: [Values<ALL>; 14],
    /// The delays of the three filters.
    links: [[Values<FILTERED>; 5]; 3],
    /// The turn for each piece or subband, and how strong the filters are.
    first_turn: Values<FILTERED>,
    turns: [Values<FILTERED>; 3],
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
        let turns = |amount: f64| {
            let mut values = Values::ZERO;
            (0..FILTERED).for_each(|k| values.set(k, turn(amount, k)));
            values
        };
        let strength = |k: usize| 1.0 - 0.05 * k.saturating_sub(PIECES) as f64;
        Filters {
            time: 0,
            delay: [Values::ZERO; 14],
            links: [[Values::ZERO; 5]; 3],
            first_turn: turns(TURNS[3]),
            turns: std::array::from_fn(|i| turns(TURNS[i])),
            factors: std::array::from_fn(|i| {
                std::array::from_fn(|k| (FACTORS[i] * strength(k)) as f32)
            }),
            peak: [0.0; PARTS],
            fall: [0.0; PARTS],
            power: [0.0; PARTS],
        }
    }

    fn run(&mut self, sound: &Values<ALL>) -> Values<ALL> {
        const SHORT_DELAY: usize = PIECES + 35 - DIVIDED;
        let gains = self.gains(sound);
        let mut output = Values::<ALL>::ZERO;
        for (range, wait) in [(0..FILTERED, 2), (FILTERED..SHORT_DELAY, 14), (SHORT_DELAY..ALL, 1)]
        {
            let source = &self.delay[(self.time + 14 - wait) % 14];
            output.re[range.clone()].copy_from_slice(&source.re[range.clone()]);
            output.im[range.clone()].copy_from_slice(&source.im[range]);
        }
        self.delay[self.time % 14] = *sound;

        let mut values = Values::<FILTERED>::ZERO;
        for k in 0..FILTERED {
            let (value, turn) = (output.get(k), self.first_turn.get(k));
            values.re[k] = value.re * turn.re - value.im * turn.im;
            values.im[k] = value.re * turn.im + value.im * turn.re;
        }
        for (i, links) in self.links.iter_mut().enumerate() {
            let stored = &mut links[self.time % DELAYS[i]];
            let (turns, factors) = (&self.turns[i], &self.factors[i]);
            for k in 0..FILTERED {
                let old_re = stored.re[k] * turns.re[k] - stored.im[k] * turns.im[k];
                let old_im = stored.re[k] * turns.im[k] + stored.im[k] * turns.re[k];
                let new_re = old_re - factors[k] * values.re[k];
                let new_im = old_im - factors[k] * values.im[k];
                stored.re[k] = values.re[k] + factors[k] * new_re;
                stored.im[k] = values.im[k] + factors[k] * new_im;
                (values.re[k], values.im[k]) = (new_re, new_im);
            }
        }
        output.re[..FILTERED].copy_from_slice(&values.re);
        output.im[..FILTERED].copy_from_slice(&values.im);
        for (k, &part) in PART_OF.iter().enumerate() {
            output.re[k] *= gains[part];
            output.im[k] *= gains[part];
        }
        // All delays have the same place again after this many samples.
        self.time = (self.time + 1) % (3 * 4 * 5 * 7);
        output
    }

    /// Makes the result quieter after a sudden sound, where it would be heard as an echo.
    fn gains(&mut self, sound: &Values<ALL>) -> [f32; PARTS] {
        let mut power = [0.0f32; PARTS];
        let squares: [f32; ALL] =
            std::array::from_fn(|k| sound.re[k] * sound.re[k] + sound.im[k] * sound.im[k]);
        for (square, &part) in squares.iter().zip(&PART_OF) {
            power[part] += square;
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
        assert_eq!(PART_OF[..12], [0, 1, 2, 3, 1, 0, 5, 4, 6, 7, 8, 9]);
        assert_eq!((PART_OF[ALL - 1], PART_OF[PIECES + 35 - DIVIDED]), (19, 19));
        assert_eq!(PART_OF[PIECES + 34 - DIVIDED], 18);
        // The pieces add up to the subband they are from.
        let stereo = Parametric::new();
        let mut samples = [Values::<{ 2 * REACH + 1 }>::ZERO; DIVIDED];
        samples.iter_mut().for_each(|band| band.set(REACH, Complex { re: 1.0, im: 2.0 }));
        let mut pieces = Values::ZERO;
        stereo.divide(&samples, 0, &mut pieces);
        for band in 0..DIVIDED {
            let sum: f32 = (0..PIECES).filter(|&k| subband(k) == band).map(|k| pieces.im[k]).sum();
            assert!((sum - 2.0).abs() < 1e-6);
        }
    }
}
