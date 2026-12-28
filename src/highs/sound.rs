//! Makes the high frequencies of a channel from its low ones.

use super::bands::{Bands, Header, NOISE_BANDS};
use super::data::Side;
use super::grid::STEPS;
use super::harmonic::{Harmonics, LATE};
use super::predicted::Predictor;
use crate::filterbank::{Complex, Values};
use crate::subbands::{Column, JoinHistory, LowColumn, Subbands, BANDS, BEFORE, LOW_BANDS};
use crate::tables::subbands::NOISE;
use std::ops::Range;

/// Samples of each subband in a block, if the output has less than four times the rate.
pub(crate) const COLUMNS: usize = 2 * STEPS;
/// How far such a block can go on in the next one, in samples of a subband.
pub(crate) const EXTRA: usize = 6;
/// The filter that removes tones looks this far back.
pub(super) const BACK: usize = 2;

/// How the blocks of the core are divided.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Form {
    /// Subbands of the core. The output has 64 of them, so its rate is higher.
    pub low_bands: usize,
    /// Time steps in a block.
    pub steps: usize,
    /// How many samples of each subband there are in a time step.
    pub per_step: usize,
    /// Whether the high frequencies can be harmonics of the low ones. The low frequencies are then
    /// late by a block, because that takes time.
    pub stretched: bool,
}

impl Form {
    /// The usual one: the output has twice the rate.
    pub const DOUBLE: Self =
        Form { low_bands: LOW_BANDS, steps: STEPS, per_step: 2, stretched: false };

    /// The one of AAC ELD, for a core with so many samples in a block.
    pub fn for_low_delay(block: usize) -> Self {
        Form { low_bands: LOW_BANDS, steps: block / LOW_BANDS, per_step: 1, stretched: false }
    }

    /// Whether it is one of AAC ELD.
    pub fn low_delay(self) -> bool {
        self.per_step == 1
    }

    /// Samples of each subband in a block.
    pub fn columns(self) -> usize {
        self.per_step * self.steps
    }

    /// How far a block can go on in the next one, in samples of a subband.
    pub fn extra(self) -> usize {
        if self.low_delay() {
            0
        } else {
            self.per_step * EXTRA / 2
        }
    }

    /// How late the low frequencies are, in samples of a subband.
    pub fn late(self) -> usize {
        self.extra() + if self.stretched { self.columns() } else { 0 }
    }

    /// How many samples of the subbands from before the block there are.
    fn before(self) -> usize {
        BACK + self.late()
    }
}

/// Space to work in, for all channels.
pub(crate) struct Space {
    /// The low subbands of the block, after the last ones of the block before.
    low: Vec<LowColumn>,
    /// The high subbands of the block and of the samples after it. In the end, the low ones are
    /// there too. After the block, those are the only ones.
    pub columns: Vec<Column>,
    form: Form,
}

impl Space {
    pub fn new(form: Form) -> Self {
        Space {
            low: vec![LowColumn::ZERO; form.before() + form.columns()],
            columns: vec![Column::ZERO; form.columns() + form.extra()],
            form,
        }
    }

    /// The low subbands that a block adds. The end of the block before comes first.
    pub fn new_low(&mut self) -> &mut [LowColumn] {
        &mut self.low[self.form.before()..]
    }
}

/// What a channel keeps from one block to the next.
pub(crate) struct Channel {
    form: Form,
    /// The last samples of the core.
    samples: [f32; BEFORE],
    join_history: JoinHistory,
    /// The last low subbands.
    low: Vec<LowColumn>,
    /// The high subbands that already belong to the next block.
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
    /// Is there when the high frequencies can be harmonics.
    harmonics: Option<Harmonics>,
    predictor: Predictor,
    /// The end of the last block if its levels were predicted.
    rest: Option<Rest>,
}

/// The end of a block with predicted levels. It is in the next block, which has the levels for it,
/// but the tones and the noise belong to this block.
struct Rest {
    /// How many time steps it has.
    steps: usize,
    /// The level of noise for each noise band, or nothing if the bands are not the same any more.
    noise: Vec<f32>,
    tones: [bool; BANDS],
    /// The tones of the block before, and the step where the others start.
    old_tones: [bool; BANDS],
    tone_start: usize,
}

/// How to adjust the high frequencies for a part of a block.
struct Part<'a> {
    /// The columns.
    range: Range<usize>,
    /// The bands that have their own level, and the energy for each subband.
    levels: &'a [usize],
    energies: &'a [f32; BANDS],
    noise: &'a [f32],
    tones: [bool; BANDS],
    /// It starts with a sudden sound, so there is no noise.
    attack: bool,
    /// How much it follows the low frequencies in time, from 0 to 3.
    shape: u8,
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
    pub fn new(output_bands: usize, form: Form) -> Self {
        Channel {
            form,
            samples: [0.0; BEFORE],
            join_history: JoinHistory::new(output_bands),
            low: vec![LowColumn::ZERO; form.before()],
            high: vec![Column::ZERO; form.extra()],
            low_end: form.low_bands,
            whitening: [0; NOISE_BANDS],
            filter: [0.0; NOISE_BANDS],
            tones: [false; BANDS],
            attack: false,
            gains: [Gains { gain: [0.0; BANDS], noise: [0.0; BANDS] }; SMOOTH],
            gains_known: false,
            noise_position: 0,
            tone_phase: 0,
            harmonics: form.stretched.then(|| Harmonics::new(form)),
            predictor: Predictor::new(),
            rest: None,
        }
    }

    /// Has to be called when the bands change.
    pub fn restart(&mut self) {
        self.forget_gains();
        if let Some(rest) = &mut self.rest {
            rest.noise.clear();
        }
        if let Some(harmonics) = &mut self.harmonics {
            harmonics.restart();
        }
    }

    /// Has to be called when the levels start or stop being predicted.
    pub fn forget_gains(&mut self) {
        self.gains_known = false;
        self.noise_position = 0;
    }

    /// Splits the samples of a block into subbands.
    pub fn split(&mut self, filters: &Subbands, samples: &[f32], columns: &mut [LowColumn]) {
        let mut all = vec![0.0; BEFORE + samples.len()];
        all[..BEFORE].copy_from_slice(&self.samples);
        // The filters square the samples, so those of damaged files must not be too large.
        const LOUDEST: f32 = 1e6;
        for (all, sample) in all[BEFORE..].iter_mut().zip(samples) {
            *all = sample.clamp(-LOUDEST, LOUDEST);
        }
        self.samples.copy_from_slice(&all[samples.len()..]);
        filters.split(&all, columns);
    }

    /// Makes the columns of `space` from the new low subbands there, and adds the high
    /// frequencies. Without a `side` there are none.
    pub fn add_highs(&mut self, side: Option<(&Side, &Header, &Bands)>, space: &mut Space) {
        let (columns, extra) = (self.form.columns(), self.form.extra());
        space.low[..self.low.len()].copy_from_slice(&self.low);
        self.low.copy_from_slice(&space.low[columns..]);

        space.columns[..extra].copy_from_slice(&self.high);
        space.columns[extra..].fill(Column::ZERO);
        let (mut start, mut low_end) = (0, self.form.low_bands);
        if let Some((side, header, bands)) = side {
            self.copy(side, header, bands, space);
            self.adjust(side, header, bands, space);
            start = self.form.per_step * side.grid.borders[0];
            low_end = bands.low_end;
        } else {
            if let Some(harmonics) = &mut self.harmonics {
                harmonics.keep(&space.low[BACK + extra + LATE..][..columns]);
            }
            self.tones = [false; BANDS];
            self.attack = false;
            drop_rest(self.rest.take(), self.form, space);
            self.predictor.forget();
        }
        self.high.copy_from_slice(&space.columns[columns..]);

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
        let per_step = self.form.per_step;
        let range = per_step * borders[0]..per_step * borders[borders.len() - 1];
        space.columns[range.clone()].fill(Column::ZERO);
        if let Some(harmonics) = &mut self.harmonics {
            let (columns, extra) = (self.form.columns(), self.form.extra());
            let low = &space.low[BACK + extra + LATE..][..columns];
            // They need the blocks before, so they are made even if they are not used.
            let source = harmonics.run(low, bands, side.pitch.unwrap_or(0));
            if side.pitch.is_some() {
                let place = (bands.low_end, bands.low_end, bands.end() - bands.low_end);
                let filter = strengths(&self.filter, &bands.noise);
                let predictions = filter.map(|filter| (filter, predictions(source, bands.end())));
                copy_range(source, &mut space.columns, range, place, predictions.as_ref());
                return;
            }
        }
        // Without this the end of the last block would count too.
        let known = &space.low[..BACK + self.form.extra() + self.form.columns()];
        let gains = header.flat.then(|| flat_gains(&space.low[BACK..][range.clone()], bands.start));
        let filter = strengths(&self.filter, &bands.noise);
        let predictions = filter.map(|filter| (filter, predictions(known, bands.low_end)));
        for patch in &bands.patches {
            let place = (patch.from, patch.to, patch.count);
            copy_range(&space.low, &mut space.columns, range.clone(), place, predictions.as_ref());
            if let Some(gains) = &gains {
                let gains = &gains[patch.from..patch.from + patch.count];
                for target in &mut space.columns[range.clone()] {
                    for (i, gain) in gains.iter().enumerate() {
                        target.re[patch.to + i] *= gain;
                        target.im[patch.to + i] *= gain;
                    }
                }
            }
        }
    }

    /// Gives the high subbands the levels in the stream, and adds noise and tones.
    fn adjust(&mut self, side: &Side, header: &Header, bands: &Bands, space: &mut Space) {
        let mut tones = [false; BANDS];
        for (band, &tone) in bands.fine.windows(2).zip(&side.tones) {
            tones[(band[0] + band[1]) / 2] = tone;
        }
        let rest = self.rest.take();
        if side.predicted.is_some() {
            self.adjust_predicted(side, tones, rest, header, bands, space);
            return;
        }
        self.predictor.forget();
        drop_rest(rest, self.form, space);

        let grid = &side.grid;
        let per_step = self.form.per_step;
        for (envelope, border) in grid.borders.windows(2).enumerate() {
            let after_attack = grid.attack.is_none_or(|attack| envelope >= attack);
            let levels = bands.levels(grid.fine[envelope]);
            let mut energies = [0.0; BANDS];
            for (band, &energy) in levels.windows(2).zip(&side.energies[envelope]) {
                energies[band[0]..band[1]].fill(energy);
            }
            let part = Part {
                range: per_step * border[0]..per_step * border[1],
                levels,
                energies: &energies,
                noise: &side.noise[grid.noise_part(envelope)],
                tones: std::array::from_fn(|k| tones[k] && (after_attack || self.tones[k])),
                attack: grid.attack == Some(envelope) || envelope == 0 && self.attack,
                shape: side.shapes[envelope],
            };
            self.adjust_part(part, side.pitch.is_some(), header, bands, space);
        }
        // A tone that waits for a sudden sound at the end has not started yet.
        if grid.attack == Some(grid.envelopes()) {
            tones.iter_mut().zip(&self.tones).for_each(|(tone, &before)| *tone &= before);
        }
        self.tones = tones;
        self.attack = grid.attack == Some(grid.envelopes());
    }

    /// Does the same with predicted levels, which are different for each time step.
    fn adjust_predicted(
        &mut self,
        side: &Side,
        tones: [bool; BANDS],
        rest: Option<Rest>,
        header: &Header,
        bands: &Bands,
        space: &mut Space,
    ) {
        let Some(predicted) = &side.predicted else { return };
        let grid = &side.grid;
        let per_step = self.form.per_step;
        let first = if rest.is_some() { 0 } else { grid.borders[0] };
        let low = &space.low[BACK..][..self.form.columns()];
        let energies =
            self.predictor.energies(&predicted.patterns, low, per_step, bands.low_end, first);
        for (step, energies) in energies.iter().enumerate().skip(first) {
            let (noise, tones) = match &rest {
                Some(rest) if step < rest.steps && !rest.noise.is_empty() => {
                    let on = |k: usize| step >= rest.tone_start || rest.old_tones[k];
                    (&rest.noise, std::array::from_fn(|k| rest.tones[k] && on(k)))
                }
                _ => {
                    let started = predicted.tone_start.is_some_and(|start| step >= start);
                    let part = grid.noise_borders[1..].partition_point(|&border| border <= step);
                    let on = |k: usize| started || self.tones[k];
                    (&side.noise[part], std::array::from_fn(|k| tones[k] && on(k)))
                }
            };
            let part = Part {
                range: per_step * step..per_step * (step + 1),
                levels: &bands.coarse,
                energies,
                noise,
                tones,
                attack: false,
                shape: 0,
            };
            self.adjust_part(part, side.pitch.is_some(), header, bands, space);
        }
        self.rest = Some(Rest {
            steps: grid.late(),
            noise: side.noise[side.noise.len() - 1].clone(),
            tones,
            old_tones: self.tones,
            tone_start: predicted.tone_start.map_or(STEPS, |start| start.saturating_sub(STEPS)),
        });
        self.tones = tones;
        self.attack = false;
    }

    fn adjust_part(
        &mut self,
        part: Part,
        harmonic: bool,
        header: &Header,
        bands: &Bands,
        space: &mut Space,
    ) {
        let (start, end) = (bands.low_end, bands.end());
        let Part { range, levels, energies, noise, tones, attack, shape } = part;
        let columns = &mut space.columns;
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
        for band in levels.windows(2) {
            let band = band[0]..band[1];
            if !header.separate {
                let mean = present[band.clone()].iter().sum::<f32>() / band.len() as f32;
                present[band.clone()].fill(mean);
            }
            let any_tone = tones[band.clone()].contains(&true);
            for k in band {
                let energy = energies[k];
                let part = bands.noise.partition_point(|&border| border <= k) - 1;
                let ratio = noise[part];
                let noise_energy = energy * ratio / (1.0 + ratio);
                let rest = energy / (1.0 + ratio);
                wanted[k] = energy;
                noise_level[k] = noise_energy.sqrt();
                if tones[k] {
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

        let limiter = if harmonic { &bands.harmonic_limiter } else { &bands.limiter };
        for band in limiter.windows(2) {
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
        for column in &mut columns[range.clone()] {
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
        }
        if shape > 0 {
            follow_low(
                &space.low[BACK..][range.clone()],
                &mut columns[range.clone()],
                bands,
                shape,
            );
        }
        for column in &mut columns[range] {
            let (re, im) = (&mut column.re[start..end], &mut column.im[start..end]);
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
}

/// Clears the end of the last block, if it still waits for levels and this block has none for it.
fn drop_rest(rest: Option<Rest>, form: Form, space: &mut Space) {
    if let Some(rest) = rest {
        space.columns[..form.per_step * rest.steps].fill(Column::ZERO);
    }
}

/// How strong the filter that removes tones is for each high subband, if there is one.
fn strengths(filter: &[f32; NOISE_BANDS], noise_bands: &[usize]) -> Option<[f32; BANDS]> {
    let mut strengths = [0.0; BANDS];
    for (band, &strength) in noise_bands.windows(2).zip(filter) {
        strengths[band[0]..band[1]].fill(strength);
    }
    filter.iter().any(|&strength| strength > 0.0).then_some(strengths)
}

/// Copies some subbands to others in a range of the columns. The source starts `BACK` columns
/// early. `place` has the first subband there, the first one of the target, and how many there are.
///
/// If there are predictions, they are subtracted, which removes tones. They come with how strong
/// that should be for each subband of the target.
fn copy_range<const COUNT: usize>(
    source: &[Values<COUNT>],
    target: &mut [Column],
    range: Range<usize>,
    (from, to, count): (usize, usize, usize),
    predictions: Option<&([f32; BANDS], [Values<COUNT>; 2])>,
) {
    // For each subband: how much the last sample and the one before count
    let (mut first, mut second) = (Column::ZERO, Column::ZERO);
    if let Some((strengths, [last, before])) = predictions {
        for i in 0..count {
            let strength = strengths[to + i];
            first.set(i, scaled(last.get(from + i), strength));
            second.set(i, scaled(before.get(from + i), strength * strength));
        }
    }
    for column in range {
        let [before, last, now] = [column, column + 1, column + 2].map(|column| {
            let source = &source[column];
            (&source.re[from..from + count], &source.im[from..from + count])
        });
        let re = &mut target[column].re[to..to + count];
        let im = &mut target[column].im[to..to + count];
        if predictions.is_none() {
            re.copy_from_slice(now.0);
            im.copy_from_slice(now.1);
            continue;
        }
        let (first, second) =
            ((&first.re[..count], &first.im[..count]), (&second.re[..count], &second.im[..count]));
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
}

/// Gives the high frequencies the loudness of the low ones in time. In the sum they stay as loud.
fn follow_low(low: &[LowColumn], columns: &mut [Column], bands: &Bands, shape: u8) {
    const TINY: f32 = 1e-6;
    const QUIETEST: f32 = 0.2;
    let (start, end) = (bands.low_end, bands.end());
    let power =
        |re: &[f32], im: &[f32]| re.iter().chain(im).map(|value| value * value).sum::<f32>();
    let low: Vec<f32> = low.iter().map(|c| power(&c.re[..start], &c.im[..start])).collect();
    let mean = (low.iter().sum::<f32>() + TINY) / low.len() as f32;
    let strength = f32::from(1u8 << (shape - 1));
    let gain = |low: &f32| (1.0 + strength * ((low / mean).sqrt() - 1.0)).max(QUIETEST);
    let gains: Vec<f32> = low.iter().map(gain).collect();
    let (mut before, mut after) = (0.0, TINY);
    for (column, gain) in columns.iter().zip(&gains) {
        let power = power(&column.re[start..end], &column.im[start..end]);
        before += power;
        after += power * gain * gain;
    }
    let same = (before / after).sqrt();
    for (column, gain) in columns.iter_mut().zip(gains) {
        let values = column.re[start..end].iter_mut().chain(&mut column.im[start..end]);
        values.for_each(|value| *value *= gain * same);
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
fn predictions<const COUNT: usize>(columns: &[Values<COUNT>], bands: usize) -> [Values<COUNT>; 2] {
    /// Adds the product of `x` and the conjugate of `y`, times `sign`.
    fn add<const COUNT: usize>(
        sum: &mut [[f64; COUNT]; 2],
        x: &Values<COUNT>,
        y: &Values<COUNT>,
        sign: f64,
    ) {
        let [re, im] = sum;
        for k in 0..COUNT {
            re[k] += sign * f64::from(x.re[k] * y.re[k] + x.im[k] * y.im[k]);
            im[k] += sign * f64::from(x.im[k] * y.re[k] - x.re[k] * y.im[k]);
        }
    }
    // The sums of the products of each sample with the last one, and with the one before
    let (mut one, mut two) = ([[0.0; COUNT]; 2], [[0.0; COUNT]; 2]);
    // The sums of the squares of the last samples
    let mut last = [[0.0; COUNT]; 2];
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

    let (mut first, mut second) = (Values::ZERO, Values::ZERO);
    for k in 0..bands {
        let pair = |sums: &[[f64; COUNT]; 2]| (sums[0][k], sums[1][k]);
        let (a, b) = prediction(pair(&one), pair(&two), pair(&between), last[0][k], before[0][k]);
        first.set(k, a);
        second.set(k, b);
    }
    [first, second]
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
