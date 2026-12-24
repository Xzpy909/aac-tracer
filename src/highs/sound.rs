//! Makes the high frequencies of a channel from its low ones.

use super::bands::{Bands, Header, NOISE_BANDS};
use super::data::Side;
use super::grid::STEPS;
use crate::filterbank::Complex;
use crate::subbands::{join_history, split_history, Column, Subbands, BANDS, LOW_BANDS};
use crate::tables::subbands::NOISE;

/// Samples of each subband in a block.
pub(crate) const COLUMNS: usize = 2 * STEPS;
/// How far a block can go on in the next one, in samples of a subband.
pub(crate) const EXTRA: usize = 6;
/// The filter that removes tones looks this far back.
const BACK: usize = 2;

const EMPTY: Column = [Complex { re: 0.0, im: 0.0 }; BANDS];

/// What a channel keeps from one block to the next.
pub(crate) struct Channel {
    split_history: Vec<f32>,
    join_history: Vec<f32>,
    /// The low subbands. They come early by `EXTRA` samples.
    low: Vec<Column>,
    /// The high subbands. The last ones are for the next block.
    high: Vec<Column>,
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
            split_history: split_history(),
            join_history: join_history(output_bands),
            low: vec![EMPTY; BACK + EXTRA],
            high: vec![EMPTY; EXTRA],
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

    /// Splits the samples of a block, and adds the high frequencies. Without a `side` there are
    /// none. After the subbands of the block there are the lowest ones of the next `EXTRA` samples.
    pub fn subbands(
        &mut self,
        filters: &Subbands,
        samples: &[f32],
        side: Option<(&Side, &Header, &Bands)>,
    ) -> Vec<Column> {
        for samples in samples.chunks_exact(LOW_BANDS) {
            self.low.push(filters.split(&mut self.split_history, samples));
        }
        self.high.resize(COLUMNS + EXTRA, EMPTY);
        let (mut start, mut low_end) = (0, LOW_BANDS);
        if let Some((side, header, bands)) = side {
            self.copy(side, bands);
            self.adjust(side, header, bands);
            start = 2 * side.grid.borders[0];
            low_end = bands.low_end;
        } else {
            self.tones = [false; BANDS];
            self.attack = false;
        }

        let mut columns = self.low[BACK..].to_vec();
        for (i, (column, high)) in columns.iter_mut().zip(&self.high).take(COLUMNS).enumerate() {
            let end = if i < start { self.low_end } else { low_end };
            column[end..].copy_from_slice(&high[end..]);
        }
        self.low_end = low_end;
        self.low.drain(..COLUMNS);
        self.high.drain(..COLUMNS);
        columns
    }

    /// Makes sound from subbands.
    pub fn join(&mut self, filters: &Subbands, columns: &[Column], bands: usize) -> Vec<f32> {
        let mut samples = vec![0.0; columns.len() * bands];
        for (column, samples) in columns.iter().zip(samples.chunks_exact_mut(bands)) {
            filters.join(&mut self.join_history, column, samples);
        }
        samples
    }

    /// Copies low subbands to higher ones. A filter makes them less like tones where the stream
    /// asks for it.
    fn copy(&mut self, side: &Side, bands: &Bands) {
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
        self.high[range.clone()].fill(EMPTY);
        for patch in &bands.patches {
            for i in 0..patch.count {
                let (from, to) = (patch.from + i, patch.to + i);
                let band = bands.noise.partition_point(|&border| border <= to) - 1;
                let strength = self.filter[band];
                let (mut first, mut second) = Default::default();
                if strength > 0.0 {
                    (first, second) = prediction(&self.low, from);
                    first = scaled(first, strength);
                    second = scaled(second, strength * strength);
                }
                for column in range.clone() {
                    let [before, last, now] =
                        [column, column + 1, column + 2].map(|column| self.low[column][from]);
                    let (last, before) = (last.times(first), before.times(second));
                    self.high[column][to] = Complex {
                        re: now.re + last.re + before.re,
                        im: now.im + last.im + before.im,
                    };
                }
            }
        }
    }

    /// Gives the high subbands the levels in the stream, and adds noise and tones.
    fn adjust(&mut self, side: &Side, header: &Header, bands: &Bands) {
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
            for (band, &energy) in levels.windows(2).zip(&side.energies[envelope]) {
                let band = band[0]..band[1];
                for k in band.clone() {
                    let power = |column: &Column| column[k].re.powi(2) + column[k].im.powi(2);
                    let sum: f32 = self.high[range.clone()].iter().map(power).sum();
                    present[k] = sum / range.len() as f32;
                }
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
            for column in &mut self.high[range] {
                let mut now = current;
                if header.smooth && !attack {
                    for k in start..end {
                        now.gain[k] *= WEIGHTS[SMOOTH];
                        now.noise[k] *= WEIGHTS[SMOOTH];
                        for (old, weight) in self.gains.iter().zip(WEIGHTS) {
                            now.gain[k] += weight * old.gain[k];
                            now.noise[k] += weight * old.noise[k];
                        }
                    }
                }
                self.gains.rotate_left(1);
                self.gains[SMOOTH - 1] = current;

                // The tones turn by a quarter with every sample, in the other direction for odd
                // subbands.
                let (re, im) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][self.tone_phase];
                self.tone_phase = (self.tone_phase + 1) % 4;
                for k in start..end {
                    self.noise_position = (self.noise_position + 1) % NOISE.len();
                    let value = &mut column[k];
                    *value = scaled(*value, now.gain[k]);
                    if tone_level[k] != 0.0 {
                        value.re += tone_level[k] * re;
                        value.im += tone_level[k] * if k % 2 == 0 { im } else { -im };
                    } else if !attack {
                        let noise = NOISE[self.noise_position];
                        value.re += now.noise[k] * noise.0;
                        value.im += now.noise[k] * noise.1;
                    }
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

fn scaled(value: Complex, factor: f32) -> Complex {
    Complex { re: value.re * factor, im: value.im * factor }
}

/// The two factors that predict a sample of a subband best from the last one and the one before,
/// with the other sign.
fn prediction(columns: &[Column], band: usize) -> (Complex, Complex) {
    // The sum of the products of each sample `a` steps back and the one `b` steps back
    let correlation = |a: usize, b: usize| {
        let (mut re, mut im) = (0.0, 0.0);
        for i in BACK..columns.len() {
            let (x, y) = (columns[i - a][band], columns[i - b][band]);
            re += f64::from(x.re * y.re + x.im * y.im);
            im += f64::from(x.im * y.re - x.re * y.im);
        }
        (re, im)
    };
    let (one, two, between) = (correlation(0, 1), correlation(0, 2), correlation(1, 2));
    let (last, before) = (correlation(1, 1).0, correlation(2, 2).0);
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
