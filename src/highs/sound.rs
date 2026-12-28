//! Makes the high frequencies of a channel from its low ones.

use super::bands::{Bands, Header, NOISE_BANDS};
use super::data::Side;
use super::grid::STEPS;
use crate::filterbank::Complex;
use crate::subbands::{Column, JoinHistory, LowColumn, Subbands, BANDS, BEFORE, LOW_BANDS};
use crate::tables::subbands::NOISE;

/// Samples of each subband in a block.
pub(crate) const COLUMNS: usize = 2 * STEPS;
/// How far a block can go on in the next one, in samples of a subband.
pub(crate) const EXTRA: usize = 6;
/// The filter that removes tones looks this far back.
const BACK: usize = 2;
/// Samples of the core in a block.
const BLOCK: usize = COLUMNS * LOW_BANDS;

/// Space to work in, for all channels.
pub(crate) struct Space {
    /// The low subbands of the block. They start `BACK` and `EXTRA` samples early.
    low: Vec<LowColumn>,
    /// The high subbands of the block and of the `EXTRA` samples after it. In the end, the low ones
    /// are there too. After the block, those are the only ones.
    pub columns: Vec<Column>,
}

impl Space {
    pub fn new() -> Self {
        Space {
            low: vec![LowColumn::ZERO; BACK + EXTRA + COLUMNS],
            columns: vec![Column::ZERO; COLUMNS + EXTRA],
        }
    }

    /// The low subbands that a block adds. The end of the block before comes first.
    pub fn new_low(&mut self) -> &mut [LowColumn] {
        &mut self.low[BACK + EXTRA..]
    }
}

/// What a channel keeps from one block to the next.
pub(crate) struct Channel {
    /// The last samples of the core.
    samples: [f32; BEFORE],
    join_history: JoinHistory,
    /// The last low subbands. They come early by `EXTRA` samples.
    low: [LowColumn; BACK + EXTRA],
    /// The high subbands that already belong to the next block.
    high: [Column; EXTRA],
    /// Where the low frequencies ended in the last block.
    low_end: usize,
    whitening: [u8; NOISE_BANDS],
    /// How strong the filter that removes tones was, for each noise band.
    filter: [f32; NOISE_BANDS],
    /// The subbands that had a tone at the end of the last block.
    tones: [bool; BANDS],
    /// Whether the first envelope of the next block starts with a sudden sound.
    attack: bool,
    /// The gains for the last samples, and the levels of noise, for smooth changes.
    gains: [Gains; SMOOTH],
    gains_known: bool,
    noise_position: usize,
    tone_phase: usize,
}

/// For each subband above the low ones.
#[derive(Clone, Copy)]
struct Gains {
    gain: [f32; BANDS],
    noise: [f32; BANDS],
}

/// How many samples before the current one smooth gains depend on.
const SMOOTH: usize = 4;
/// The weights for smooth gains, from the oldest to the current one.
const WEIGHTS: [f32; SMOOTH + 1] = [0.0318305, 0.1151638, 0.2181695, 0.3015028, 0.3333333];

impl Channel {
    pub fn new(output_bands: usize) -> Self {
        Channel {
            samples: [0.0; BEFORE],
            join_history: JoinHistory::new(output_bands),
            low: [LowColumn::ZERO; BACK + EXTRA],
            high: [Column::ZERO; EXTRA],
            low_end: LOW_BANDS,
            whitening: [0; NOISE_BANDS],
            filter: [0.0; NOISE_BANDS],
            tones: [false; BANDS],
            attack: false,
            gains: [Gains { gain: [0.0; BANDS], noise: [0.0; BANDS] }; SMOOTH],
            gains_known: false,
            noise_position: 0,
            tone_phase: 0,
        }
    }

    /// Has to be called when the bands change.
    pub fn restart(&mut self) {
        self.gains_known = false;
        self.noise_position = 0;
    }

    /// Splits the samples of a block into subbands.
    pub fn split(&mut self, filters: &Subbands, samples: &[f32], columns: &mut [LowColumn]) {
        let mut all = [0.0; BEFORE + BLOCK];
        all[..BEFORE].copy_from_slice(&self.samples);
        // The filters square the samples, so those of damaged files must not be too large.
        const LOUDEST: f32 = 1e6;
        for (all, sample) in all[BEFORE..].iter_mut().zip(samples) {
            *all = sample.clamp(-LOUDEST, LOUDEST);
        }
        self.samples.copy_from_slice(&all[BLOCK..]);
        let parts = all.windows(BEFORE + LOW_BANDS).step_by(LOW_BANDS);
        for (samples, column) in parts.zip(columns) {
            filters.split(samples.try_into().unwrap(), column);
        }
    }

    /// Makes the columns of `space` from the new low subbands there, and adds the high
    /// frequencies. Without a `side` there are none.
    pub fn add_highs(&mut self, side: Option<(&Side, &Header, &Bands)>, space: &mut Space) {
        space.low[..BACK + EXTRA].copy_from_slice(&self.low);
        self.low.copy_from_slice(&space.low[COLUMNS..]);

        space.columns[..EXTRA].copy_from_slice(&self.high);
        space.columns[EXTRA..].fill(Column::ZERO);
        let (mut start, mut low_end) = (0, LOW_BANDS);
        if let Some((side, header, bands)) = side {
            self.copy(side, header, bands, space);
            self.adjust(side, header, bands, &mut space.columns);
            start = 2 * side.grid.borders[0];
            low_end = bands.low_end;
        } else {
            self.tones = [false; BANDS];
            self.attack = false;
        }
        self.high.copy_from_slice(&space.columns[COLUMNS..]);

        for (i, (column, low)) in space.columns.iter_mut().zip(&space.low[BACK..]).enumerate() {
            let end = if i < start { self.low_end } else { low_end };
            column.re[..end].copy_from_slice(&low.re[..end]);
            column.im[..end].copy_from_slice(&low.im[..end]);
        }
        self.low_end = low_end;
    }

    /// Makes sound from a column.
    pub fn join(&mut self, filters: &Subbands, column: &Column, samples: &mut [f32]) {
        filters.join(&mut self.join_history, column, samples);
    }

    /// Copies low subbands to higher ones. A filter makes them less like tones where the stream
    /// asks for it.
    fn copy(&mut self, side: &Side, header: &Header, bands: &Bands, space: &mut Space) {
        for (i, &mode) in side.whitening.iter().enumerate() {
            let goal = match (mode, self.whitening[i]) {
                (0, 1) | (1, 0) => 0.6,
                (0, _) => 0.0,
                (1, _) => 0.75,
                (2, _) => 0.9,
                _ => 0.98,
            };
            let old = self.filter[i];
            let new =
                if goal < old { 0.75 * goal + 0.25 * old } else { 0.90625 * goal + 0.09375 * old };
            self.filter[i] = if new < 0.015625 { 0.0 } else { new.min(0.99609375) };
            self.whitening[i] = mode;
        }

        let borders = &side.grid.borders;
        let range = 2 * borders[0]..2 * borders[borders.len() - 1];
        space.columns[range.clone()].fill(Column::ZERO);
        let gains = header.flat.then(|| flat_gains(&space.low[BACK..][range.clone()], bands.start));
        let filtered = self.filter.iter().any(|&strength| strength > 0.0);
        let predictions = filtered.then(|| predictions(&space.low, bands.low_end));
        for patch in &bands.patches {
            let (from, to) =
                (patch.from..patch.from + patch.count, patch.to..patch.to + patch.count);
            // For each subband: how much the last sample and the one before count
            let (mut first, mut second) = (LowColumn::ZERO, LowColumn::ZERO);
            for i in 0..patch.count {
                let part = bands.noise.partition_point(|&border| border <= patch.to + i) - 1;
                let strength = self.filter[part];
                if let Some((last, before)) = &predictions {
                    first.set(i, scaled(last.get(patch.from + i), strength));
                    second.set(i, scaled(before.get(patch.from + i), strength * strength));
                }
            }
            for column in range.clone() {
                let [before, last, now] = [column, column + 1, column + 2].map(|column| {
                    let low = &space.low[column];
                    (&low.re[from.clone()], &low.im[from.clone()])
                });
                let target = &mut space.columns[column];
                let re = &mut target.re[to.clone()];
                let im = &mut target.im[to.clone()];
                if !filtered {
                    re.copy_from_slice(now.0);
                    im.copy_from_slice(now.1);
                    continue;
                }
                let count = re.len();
                let (im, now, last, before) = (
                    &mut im[..count],
                    (&now.0[..count], &now.1[..count]),
                    (&last.0[..count], &last.1[..count]),
                    (&before.0[..count], &before.1[..count]),
                );
                let (first, second) = (
                    (&first.re[..count], &first.im[..count]),
                    (&second.re[..count], &second.im[..count]),
                );
                for i in 0..count {
                    re[i] = now.0[i] + last.0[i] * first.0[i] - last.1[i] * first.1[i]
                        + before.0[i] * second.0[i]
                        - before.1[i] * second.1[i];
                    im[i] = now.1[i]
                        + last.0[i] * first.1[i]
                        + last.1[i] * first.0[i]
                        + before.0[i] * second.1[i]
                        + before.1[i] * second.0[i];
                }
            }
            if let Some(gains) = &gains {
                for target in &mut space.columns[range.clone()] {
                    for (i, gain) in gains[from.clone()].iter().enumerate() {
                        target.re[patch.to + i] *= gain;
                        target.im[patch.to + i] *= gain;
                    }
                }
            }
        }
    }

    /// Gives the high subbands the levels in the stream, and adds noise and tones.
    fn adjust(&mut self, side: &Side, header: &Header, bands: &Bands, columns: &mut [Column]) {
        let (start, end) = (bands.low_end, bands.end());
        let mut tones = [false; BANDS];
        for (band, &tone) in bands.fine.windows(2).zip(&side.tones) {
            tones[(band[0] + band[1]) / 2] = tone;
        }

        let grid = &side.grid;
        for (envelope, border) in grid.borders.windows(2).enumerate() {
            let range = 2 * border[0]..2 * border[1];
            let after_attack = grid.attack.is_none_or(|attack| envelope >= attack);
            // There is no noise in a sudden sound.
            let attack = grid.attack == Some(envelope) || envelope == 0 && self.attack;
            let noise = &side.noise[grid.noise_part(envelope)];
            let levels = bands.levels(grid.fine[envelope]);

            // For each subband: the energy that it should have and the one it has now, the level
            // of noise and tone, and the gain
            let (mut wanted, mut present) = ([0.0f32; BANDS], [0.0f32; BANDS]);
            let (mut gain, mut noise_level) = ([0.0f32; BANDS], [0.0f32; BANDS]);
            let mut tone_level = [0.0f32; BANDS];
            for column in &columns[range.clone()] {
                for ((sum, re), im) in present.iter_mut().zip(&column.re).zip(&column.im) {
                    *sum += re * re + im * im;
                }
            }
            present.iter_mut().for_each(|sum| *sum /= range.len() as f32);
            for (band, &energy) in levels.windows(2).zip(&side.energies[envelope]) {
                let band = band[0]..band[1];
                if !header.separate {
                    let mean = present[band.clone()].iter().sum::<f32>() / band.len() as f32;
                    present[band.clone()].fill(mean);
                }
                let has_tone = |k: usize| tones[k] && (after_attack || self.tones[k]);
                let any_tone = band.clone().any(has_tone);
                for k in band {
                    let part = bands.noise.partition_point(|&border| border <= k) - 1;
                    let ratio = noise[part];
                    let noise_energy = energy * ratio / (1.0 + ratio);
                    let rest = energy / (1.0 + ratio);
                    wanted[k] = energy;
                    noise_level[k] = noise_energy.sqrt();
                    if has_tone(k) {
                        tone_level[k] = rest.sqrt();
                    }
                    let copied = if any_tone {
                        noise_energy
                    } else if attack {
                        energy
                    } else {
                        rest
                    };
                    gain[k] = (copied / (1.0 + present[k])).sqrt();
                }
            }

            for band in bands.limiter.windows(2) {
                let band = band[0]..band[1];
                const TINY: f32 = 1e-12;
                let wanted: f32 = TINY + wanted[band.clone()].iter().sum::<f32>();
                let before: f32 = TINY + present[band.clone()].iter().sum::<f32>();
                let limit = [0.70795, 1.0, 1.41254, 1e10][header.limiter_gain];
                let limit = ((wanted / before).sqrt() * limit).min(1e5);
                let mut after = TINY;
                for k in band.clone() {
                    if gain[k] > limit {
                        noise_level[k] *= limit / gain[k];
                        gain[k] = limit;
                    }
                    after += present[k] * gain[k] * gain[k] + tone_level[k] * tone_level[k];
                    if tone_level[k] == 0.0 && !attack {
                        after += noise_level[k] * noise_level[k];
                    }
                }
                // What the limit took away is given to the whole band, up to 4 dB.
                let boost = (wanted / after).sqrt().min(1.584_893_2);
                for k in band {
                    gain[k] *= boost;
                    noise_level[k] *= boost;
                    tone_level[k] *= boost;
                }
            }

            let current = Gains { gain, noise: noise_level };
            if !self.gains_known {
                self.gains = [current; SMOOTH];
                self.gains_known = true;
            }
            // The tones turn by a quarter with every sample, in the other direction for odd subbands.
            let mut turned = tone_level;
            turned.iter_mut().skip(1).step_by(2).for_each(|level| *level = -*level);
            // Subbands with a tone have no noise.
            let quiet = tone_level.map(|level| if level != 0.0 || attack { 0.0 } else { 1.0 });
            for column in &mut columns[range] {
                let mut now = current;
                if header.smooth && !attack {
                    let [a, b, c, d] = &self.gains;
                    let smooth = |now: &mut [f32; BANDS], old: [&[f32; BANDS]; 4]| {
                        for k in 0..BANDS {
                            now[k] = now[k] * WEIGHTS[4]
                                + old[0][k] * WEIGHTS[0]
                                + old[1][k] * WEIGHTS[1]
                                + old[2][k] * WEIGHTS[2]
                                + old[3][k] * WEIGHTS[3];
                        }
                    };
                    smooth(&mut now.gain, [&a.gain, &b.gain, &c.gain, &d.gain]);
                    smooth(&mut now.noise, [&a.noise, &b.noise, &c.noise, &d.noise]);
                }
                self.gains.rotate_left(1);
                self.gains[SMOOTH - 1] = current;

                let count = end - start;
                let (re, im) = (&mut column.re[start..end], &mut column.im[start..end]);
                let (gain, level) = (&now.gain[start..end], &now.noise[start..end]);
                let quiet = &quiet[start..end];
                let position = self.noise_position + 1;
                self.noise_position = (self.noise_position + count) % NOISE.len();
                let noise_re = &NOISE_RE[position..position + count];
                let noise_im = &NOISE_IM[position..position + count];
                for k in 0..count {
                    let level = level[k] * quiet[k];
                    re[k] = re[k] * gain[k] + level * noise_re[k];
                    im[k] = im[k] * gain[k] + level * noise_im[k];
                }
                let (part, tones, sign) = match self.tone_phase {
                    0 => (re, &tone_level, 1.0),
                    1 => (im, &turned, 1.0),
                    2 => (re, &tone_level, -1.0),
                    _ => (im, &turned, -1.0),
                };
                self.tone_phase = (self.tone_phase + 1) % 4;
                for (value, tone) in part.iter_mut().zip(&tones[start..end]) {
                    *value += sign * tone;
                }
            }
        }
        // A tone that waits for a sudden sound at the end has not started yet.
        if grid.attack == Some(grid.envelopes()) {
            tones.iter_mut().zip(&self.tones).for_each(|(tone, &before)| *tone &= before);
        }
        self.tones = tones;
        self.attack = grid.attack == Some(grid.envelopes());
    }
}

/// Gains that make the lowest `count` subbands about equally loud. They follow a smooth curve, so
/// that the details stay.
fn flat_gains(columns: &[LowColumn], count: usize) -> Vec<f32> {
    let levels: Vec<f64> = (0..count)
        .map(|k| {
            let sum: f32 = columns.iter().map(|c| c.re[k] * c.re[k] + c.im[k] * c.im[k]).sum();
            10.0 * (1.0 + f64::from(sum) / columns.len() as f64).log10()
        })
        .collect();
    // The curve is the polynomial of degree 3 that is closest to the levels. It is a sum of
    // polynomials that do not have anything in common. The first of them is constant, so the others
    // are the difference to the mean.
    let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let mut curve = vec![0.0; count];
    let mut parts: Vec<Vec<f64>> = Vec::new();
    for degree in 0..4 {
        let mut part: Vec<f64> =
            (0..count).map(|k| (k as f64 / count as f64 - 0.5).powi(degree)).collect();
        for other in &parts {
            let factor = product(&part, other);
            part.iter_mut().zip(other).for_each(|(value, other)| *value -= factor * other);
        }
        let size = product(&part, &part).sqrt();
        if size < 1e-9 {
            break; // there are too few subbands
        }
        part.iter_mut().for_each(|value| *value /= size);
        if degree > 0 {
            let factor = product(&part, &levels);
            curve.iter_mut().zip(&part).for_each(|(sum, value)| *sum += factor * value);
        }
        parts.push(part);
    }
    curve.into_iter().map(|level| 10f64.powf(-level / 20.0) as f32).collect()
}

fn scaled(value: Complex, factor: f32) -> Complex {
    Complex { re: value.re * factor, im: value.im * factor }
}

/// For the lowest subbands: the two factors that predict a sample best from the last one and the one
/// before, with the other sign.
fn predictions(columns: &[LowColumn], bands: usize) -> (LowColumn, LowColumn) {
    /// Adds the product of `x` and the conjugate of `y`, times `sign`.
    fn add(sum: &mut [[f64; LOW_BANDS]; 2], x: &LowColumn, y: &LowColumn, sign: f64) {
        let [re, im] = sum;
        for k in 0..LOW_BANDS {
            re[k] += sign * f64::from(x.re[k] * y.re[k] + x.im[k] * y.im[k]);
            im[k] += sign * f64::from(x.im[k] * y.re[k] - x.re[k] * y.im[k]);
        }
    }
    // The sums of the products of each sample with the last one, and with the one before
    let (mut one, mut two) = ([[0.0; LOW_BANDS]; 2], [[0.0; LOW_BANDS]; 2]);
    // The sums of the squares of the last samples
    let mut last = [[0.0; LOW_BANDS]; 2];
    for part in columns.windows(BACK + 1) {
        add(&mut one, &part[2], &part[1], 1.0);
        add(&mut two, &part[2], &part[0], 1.0);
        add(&mut last, &part[1], &part[1], 1.0);
    }
    // The same one sample earlier only differs at both ends.
    let end = columns.len() - 1;
    let (mut between, mut before) = (one, last);
    add(&mut between, &columns[end], &columns[end - 1], -1.0);
    add(&mut between, &columns[1], &columns[0], 1.0);
    add(&mut before, &columns[end - 1], &columns[end - 1], -1.0);
    add(&mut before, &columns[0], &columns[0], 1.0);

    let (mut first, mut second) = (LowColumn::ZERO, LowColumn::ZERO);
    for k in 0..bands {
        let pair = |sums: &[[f64; LOW_BANDS]; 2]| (sums[0][k], sums[1][k]);
        let (a, b) = prediction(pair(&one), pair(&two), pair(&between), last[0][k], before[0][k]);
        first.set(k, a);
        second.set(k, b);
    }
    (first, second)
}

fn prediction(
    one: (f64, f64),
    two: (f64, f64),
    between: (f64, f64),
    last: f64,
    before: f64,
) -> (Complex, Complex) {
    let determinant =
        last * before - (between.0 * between.0 + between.1 * between.1) / (1.0 + 1e-6);
    let mut second = (0.0, 0.0);
    if determinant != 0.0 {
        second = (
            (one.0 * between.0 - one.1 * between.1 - two.0 * last) / determinant,
            (one.0 * between.1 + one.1 * between.0 - two.1 * last) / determinant,
        );
    }
    let mut first = (0.0, 0.0);
    if last != 0.0 {
        first = (
            -(one.0 + second.0 * between.0 + second.1 * between.1) / last,
            -(one.1 + second.1 * between.0 - second.0 * between.1) / last,
        );
    }
    // A filter this strong is not useful.
    let stable = |factor: (f64, f64)| factor.0 * factor.0 + factor.1 * factor.1 < 16.0;
    if stable(first) && stable(second) {
        let complex = |factor: (f64, f64)| Complex { re: factor.0 as f32, im: factor.1 as f32 };
        (complex(first), complex(second))
    } else {
        Default::default()
    }
}

/// The noise, with the start again after the end.
static NOISE_RE: [f32; NOISE.len() + BANDS] = {
    let mut list = [0.0; NOISE.len() + BANDS];
    let mut i = 0;
    while i < list.len() {
        list[i] = NOISE[i % NOISE.len()].0;
        i += 1;
    }
    list
};
static NOISE_IM: [f32; NOISE.len() + BANDS] = {
    let mut list = [0.0; NOISE.len() + BANDS];
    let mut i = 0;
    while i < list.len() {
        list[i] = NOISE[i % NOISE.len()].1;
        i += 1;
    }
    list
};
