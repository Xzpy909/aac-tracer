//! Stereo from one channel, with a method called MPEG Surround 2-1-2.
//!
//! The stream has a mix of both channels. For each band it says how loud the sides are, how much
//! they have in common, and how far their phases are apart. What they do not have in common is made
//! from the sound itself, by filters that change it. For the lower bands, a second channel can have
//! what is really missing.

mod change;
mod data;
mod shape;

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::filterbank::Complex;
use crate::highs::sound::{Form, EXTRA};
use crate::pieces::{join, Divider, Sample, ALL, DIVIDED, PIECES};
use crate::subbands::{Column, JoinHistory, LowColumn, Subbands, BANDS, LOW_BANDS};
use change::Changer;
use data::{Data, Reader};
use shape::Shaper;
use std::f32::consts::SQRT_2;
use std::f64::consts::PI;

/// The most bands that can have their own stereo image.
const FINEST: usize = 28;

/// The settings of the stream.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Settings {
    /// Where each band starts, in the finest bands.
    starts: &'static [u8],
    /// How much louder the sound has to be. This is a number for a list.
    loudness: usize,
    shaping: Shaping,
    /// Where each of the filters that change the sound starts.
    filters: usize,
    /// Whether a packet can have more than one set of values.
    many_sets: bool,
    with_phases: bool,
    /// How many bands have phases.
    phase_bands: usize,
    pub rest: Option<Rest>,
}

/// How the changed sound follows the loudness in time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Shaping {
    None,
    /// It follows the mix.
    Mix,
    /// The stream has the loudness. The number is how many steps double it.
    Stored(u8),
    /// The stream says when there is a sudden sound. These are not changed by the filters.
    Sudden,
}

/// The settings of the second channel. It has what is missing in the mix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Rest {
    /// How many bands are used.
    bands: usize,
    /// Whether the two channels are stored as left and right.
    pub sides: bool,
    /// Whether the high frequencies are added to both sides after this. If not, they are only
    /// added to the mix.
    pub highs_last: bool,
}

/// How much louder the sound has to be.
const LOUDNESS: [f32; 8] = [1.0, 1.189207, SQRT_2, 1.681792, 2.0, 2.378414, 2.0 * SQRT_2, 4.0];

impl Settings {
    /// Reads the settings after their form, which is from 1 to 3.
    pub fn read(bits: &mut BitReader, form: u32) -> Result<Self> {
        /// Where the bands start, in the finest bands, and how many of them have phases if the
        /// stream does not say it.
        const DIVISIONS: [(&[u8], usize); 7] = [
            (
                &[
                    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
                    22, 23, 24, 25, 26, 27,
                ],
                10,
            ),
            (&[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 18, 20, 22, 25], 10),
            (&[0, 2, 4, 5, 6, 8, 9, 11, 13, 16, 18, 20, 22, 25], 7),
            (&[0, 2, 4, 6, 8, 10, 12, 14, 18, 22], 5),
            (&[0, 4, 6, 9, 13, 18, 22], 3),
            (&[0, 4, 8, 14, 22], 2),
            (&[0, 6, 11, 22], 2),
        ];
        const WRONG: DecodeError = DecodeError::Invalid("the settings of the stereo image");
        let (starts, mut phase_bands) =
            *bits.size(3)?.checked_sub(1).and_then(|i| DIVISIONS.get(i)).ok_or(WRONG)?;
        let loudness = bits.size(3)?;
        let shaping = bits.bits(2)?;
        let filters = bits.size(2)?;
        let many_sets = bits.flag()?;
        let with_phases = bits.flag()?;
        if bits.flag()? {
            phase_bands = bits.size(5)?;
        }
        let mut rest = None;
        if form > 1 {
            let bands = bits.size(5)?;
            phase_bands = phase_bands.max(bands);
            rest = Some(Rest { bands, sides: bits.flag()?, highs_last: form == 3 });
        }
        let shaping = match shaping {
            0 => Shaping::None,
            1 => Shaping::Mix,
            2 => Shaping::Stored(2 + u8::from(bits.flag()?)),
            _ => Shaping::Sudden,
        };
        let too_many = rest.is_some_and(|rest| rest.bands > starts.len());
        if filters > 2 || phase_bands > FINEST || too_many {
            return Err(WRONG);
        }
        Ok(Settings {
            starts,
            loudness,
            shaping,
            filters,
            many_sets,
            with_phases,
            phase_bands,
            rest,
        })
    }

    fn bands(&self) -> usize {
        self.starts.len()
    }
}

/// Factors for a band. The lists have the left and the right side.
#[derive(Clone, Copy, Default)]
struct Mix {
    /// For the sound itself. Only the second part can have a phase here.
    direct: [Complex; 2],
    /// For the second channel.
    rest: [f32; 2],
    /// For the changed sound.
    changed: [f32; 2],
    /// How far each side is turned, as an angle.
    turn: [f32; 2],
}

/// Makes both channels from the mix.
pub(crate) struct Surround {
    settings: Settings,
    reader: Reader,
    data: Data,
    /// The band of each piece and subband.
    band_of: [usize; ALL],
    dividers: [Divider; 2],
    changer: Changer,
    shaper: Shaper,
    /// The factors at the end of the last block.
    last: [Mix; FINEST],
    /// The angles at the end of the last block, for smooth changes.
    turns: [[f32; 2]; FINEST],
    /// The last columns of low subbands, for the mix and the second channel.
    low: [Vec<LowColumn>; 2],
    /// The columns of the left and the right side.
    sides: [Vec<Column>; 2],
    history: [JoinHistory; 2],
}

impl Surround {
    pub fn new(settings: Settings, form: Form) -> Self {
        let columns = form.columns();
        // The second channel has to wait for the high frequencies of the first one, if they are
        // added before this.
        let highs_last = settings.rest.is_some_and(|rest| rest.highs_last);
        let late = if highs_last { EXTRA } else { form.late() };
        let band = |finest: usize| {
            settings.starts.partition_point(|&start| usize::from(start) <= finest) - 1
        };
        Surround {
            settings,
            reader: Reader::new(columns),
            data: Data::default(),
            band_of: FINEST_OF.map(band),
            dividers: [Divider::new(), Divider::new()],
            changer: Changer::new(settings.filters),
            shaper: Shaper::new(),
            last: [Mix::default(); FINEST],
            turns: [[0.0; 2]; FINEST],
            low: [vec![LowColumn::ZERO; late], vec![LowColumn::ZERO; late]],
            sides: [vec![Column::ZERO; columns], vec![Column::ZERO; columns]],
            history: [JoinHistory::new(BANDS), JoinHistory::new(BANDS)],
        }
    }

    pub fn read(&mut self, bits: &mut BitReader, independent: bool) -> Result<()> {
        self.data = self.reader.read(bits, &self.settings, independent)?;
        Ok(())
    }

    /// Delays the low subbands of a block, so that the samples after it are known too, which
    /// [`split`](Self::split) needs. The number of the channel is 0 or 1.
    pub fn delay(&mut self, channel: usize, new: &[LowColumn]) -> Vec<Column> {
        let before = &mut self.low[channel];
        let widen = |low: &LowColumn| {
            let mut column = Column::ZERO;
            column.re[..LOW_BANDS].copy_from_slice(&low.re);
            column.im[..LOW_BANDS].copy_from_slice(&low.im);
            column
        };
        before.extend_from_slice(new);
        let columns = before.iter().take(new.len() + EXTRA).map(widen).collect();
        before.drain(..new.len());
        columns
    }

    /// Makes the columns of both sides from the subbands of a block, and the samples after it.
    /// `rest` has those of the second channel.
    pub fn split(&mut self, mix: &[Column], rest: Option<&[Column]>) {
        let loudness = LOUDNESS[self.settings.loudness];
        let lowest = self.dividers[0].collect(mix, self.sides[0].len());
        let rest =
            rest.map(|columns| (columns, self.dividers[1].collect(columns, self.sides[0].len())));
        let data = std::mem::take(&mut self.data);
        let goals = self.goals(&data);
        let mut start = 0;
        for (set, goals) in data.sets.iter().zip(goals) {
            for (i, column) in mix.iter().enumerate().take(set.end).skip(start) {
                let part = (i + 1 - start) as f32 / (set.end - start) as f32;
                let factors = self.factors(&goals, part);
                let mut sound = self.dividers[0].divide(&lowest, i, column);
                scale(&mut sound, loudness);
                let changed = self.changer.run(&sound, data.sudden.get(i).copied().flatten());
                let mut direct = factors.each_ref().map(|[factors, ..]| product(factors, &sound));
                if let Some((columns, lowest)) = &rest {
                    let mut rest = self.dividers[1].divide(lowest, i, &columns[i]);
                    scale(&mut rest, loudness);
                    for (sum, [_, factors, _]) in direct.iter_mut().zip(&factors) {
                        add(sum, &product(factors, &rest));
                    }
                }
                let mut changed =
                    factors.each_ref().map(|[.., factors]| product(factors, &changed));
                match self.settings.shaping {
                    Shaping::Mix => self.shaper.follow_mix(&direct, &mut changed, data.shaped),
                    Shaping::Stored(_) => {
                        let levels = data
                            .levels
                            .each_ref()
                            .map(|levels| levels.as_ref().map(|levels| levels[i]));
                        self.shaper.follow_stored(&sound, &mut direct, &changed, levels);
                    }
                    Shaping::None | Shaping::Sudden => {}
                }
                for (side, (mut sum, changed)) in direct.into_iter().zip(changed).enumerate() {
                    add(&mut sum, &changed);
                    self.sides[side][i] = join(&sum);
                }
            }
            self.last = goals;
            start = set.end;
        }
    }

    /// The low subbands of a side.
    pub fn take_low(&self, side: usize, columns: &mut [LowColumn]) {
        for (low, column) in columns.iter_mut().zip(&self.sides[side]) {
            low.re.copy_from_slice(&column.re[..LOW_BANDS]);
            low.im.copy_from_slice(&column.im[..LOW_BANDS]);
        }
    }

    /// Changes the columns of a side.
    pub fn replace(&mut self, side: usize, columns: &[Column]) {
        let count = self.sides[side].len();
        self.sides[side].copy_from_slice(&columns[..count]);
    }

    /// Makes sound from the columns of a side. The result is from -1 to 1.
    pub fn sound(&mut self, side: usize, filters: &Subbands) -> Vec<f32> {
        let mut sound = vec![0.0; self.sides[side].len() * BANDS];
        for (column, samples) in self.sides[side].iter().zip(sound.chunks_exact_mut(BANDS)) {
            filters.join(&mut self.history[side], column, samples);
        }
        sound
    }

    /// The settings of the second channel, if there is one.
    pub fn rest(&self) -> Option<Rest> {
        self.settings.rest
    }

    /// How many channels have data for high frequencies.
    pub fn high_channels(&self) -> usize {
        1 + usize::from(self.settings.rest.is_some_and(|rest| rest.highs_last))
    }

    /// The factors that are reached at the end of each set.
    fn goals(&mut self, data: &Data) -> Vec<[Mix; FINEST]> {
        let settings = &self.settings;
        let rest_bands = settings.rest.map(|rest| rest.bands);
        let mut before = self.last;
        let mut start = 0;
        let mut goals = Vec::with_capacity(data.sets.len());
        for set in &data.sets {
            let length = (set.end - start) as f32;
            let mut mixes = [Mix::default(); FINEST];
            for (band, mix) in mixes.iter_mut().enumerate().take(settings.bands()) {
                let values = [set.loudness[band], set.coherence[band]];
                let phase = if band < settings.phase_bands { set.phase[band] } else { 0 };
                *mix = match rest_bands {
                    Some(bands) => predicted_mix(values, phase, band < bands),
                    None => Mix { turn: turns(values, phase), ..plain_mix(values) },
                };
                if set.smooth[band] && band >= rest_bands.unwrap_or(0) {
                    let part = length / set.smooth_length;
                    *mix = Mix { turn: mix.turn, ..between(&before[band], mix, part) };
                }
                let turns = &mut self.turns[band];
                if data.smooth_phases {
                    let widest = if set.coarse_phases { 50.0 } else { 25.0f32 };
                    *turns = smooth_turns(*turns, mix.turn, length / 128.0, widest.to_radians());
                    mix.turn = *turns;
                } else {
                    *turns = mix.turn;
                }
            }
            goals.push(mixes);
            before = mixes;
            start = set.end;
        }
        goals
    }

    /// The factors of each side for all pieces and subbands, after a part of the way to the goals.
    /// They are for the sound, the second channel and the changed sound.
    fn factors(&self, goals: &[Mix; FINEST], part: f32) -> [[Sample; 3]; 2] {
        let mut factors = [[Sample::ZERO; 3]; 2];
        let mut bands = [[[Complex::default(); 3]; 2]; FINEST];
        for (i, band) in bands.iter_mut().enumerate().take(self.settings.bands()) {
            let mix = between(&self.last[i], &goals[i], part);
            for (side, factors) in band.iter_mut().enumerate() {
                let turn = Complex { re: mix.turn[side].cos(), im: mix.turn[side].sin() };
                let turned = |factor: f32| Complex { re: factor * turn.re, im: factor * turn.im };
                let mut direct = turned(mix.direct[side].re);
                direct.im += mix.direct[side].im;
                *factors = [direct, turned(mix.rest[side]), turned(mix.changed[side])];
            }
        }
        for (k, &band) in self.band_of.iter().enumerate() {
            // The phases go in the other direction for the pieces with negative frequencies.
            let sign = if NEGATIVE.contains(&k) { -1.0 } else { 1.0 };
            for (factors, band) in factors.iter_mut().zip(&bands[band]) {
                for (factors, &Complex { re, im }) in factors.iter_mut().zip(band) {
                    factors.set(k, Complex { re, im: im * sign });
                }
            }
        }
        factors
    }
}

/// The pieces with negative frequencies.
const NEGATIVE: std::ops::Range<usize> = 4..6;

/// The finest band that each piece and subband belongs to.
static FINEST_OF: [usize; ALL] = {
    /// The first subband of the bands from number 8 on.
    const BORDERS: [usize; FINEST - 8] =
        [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 23, 26, 30, 35, 41, 48];
    let mut list = [0; ALL];
    let pieces = [0, 1, 2, 3, 1, 0, 5, 4, 6, 7];
    let (mut k, mut band) = (0, 7);
    while k < ALL {
        list[k] = if k < PIECES {
            pieces[k]
        } else {
            while band < FINEST - 1 && BORDERS[band - 7] <= k - PIECES + DIVIDED {
                band += 1;
            }
            band
        };
        k += 1;
    }
    list
};

fn scale(values: &mut Sample, factor: f32) {
    values.re.iter_mut().chain(&mut values.im).for_each(|value| *value *= factor);
}

fn add(sum: &mut Sample, values: &Sample) {
    sum.re.iter_mut().zip(&values.re).for_each(|(sum, value)| *sum += value);
    sum.im.iter_mut().zip(&values.im).for_each(|(sum, value)| *sum += value);
}

fn product(a: &Sample, b: &Sample) -> Sample {
    let mut product = Sample::ZERO;
    for k in 0..ALL {
        product.re[k] = a.re[k] * b.re[k] - a.im[k] * b.im[k];
        product.im[k] = a.re[k] * b.im[k] + a.im[k] * b.re[k];
    }
    product
}

/// The factors after a part of the way from `a` to `b`.
fn between(a: &Mix, b: &Mix, part: f32) -> Mix {
    let mean = |a: f32, b: f32| a + (b - a) * part;
    let means = |a: [f32; 2], b: [f32; 2]| [mean(a[0], b[0]), mean(a[1], b[1])];
    let complex = |side: usize| {
        let (a, b) = (a.direct[side], b.direct[side]);
        Complex { re: mean(a.re, b.re), im: mean(a.im, b.im) }
    };
    Mix {
        direct: [complex(0), complex(1)],
        rest: means(a.rest, b.rest),
        changed: means(a.changed, b.changed),
        turn: [0, 1].map(|side| turn_between(a.turn[side], b.turn[side], part)),
    }
}

/// The angle after a part of the shorter way from `a` to `b`. A half turn does not go through π.
fn turn_between(a: f32, b: f32, part: f32) -> f32 {
    use std::f32::consts::{PI, TAU};
    const HALF: f32 = PI + 1e-4;
    let way = match b - a {
        way if way > HALF => way - TAU,
        way if way < -HALF => way + TAU,
        way => way,
    };
    a + way * part
}

/// The same angle, but from -π to π.
fn angle(angle: f32) -> f32 {
    use std::f32::consts::{PI, TAU};
    (angle + PI).rem_euclid(TAU) - PI
}

/// Moves the angles of both sides to new ones, but slowly. If that changes the angle between them
/// too much, they jump there.
fn smooth_turns(before: [f32; 2], goals: [f32; 2], part: f32, widest: f32) -> [f32; 2] {
    let ways = [0, 1].map(|side| angle(goals[side] - before[side]));
    let turns = [0, 1].map(|side| before[side] + ways[side] * part);
    if angle((ways[0] - ways[1]) * (1.0 - part)).abs() > widest {
        goals
    } else {
        turns.map(angle)
    }
}

/// The ratio of the levels of both sides.
fn ratio(loudness: i8) -> f64 {
    const DECIBELS: [f64; 16] = [
        0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 13.0, 16.0, 19.0, 22.0, 25.0, 30.0, 35.0, 40.0, 45.0, 150.0,
    ];
    let difference = DECIBELS[usize::from(loudness.unsigned_abs())];
    10f64.powf(difference * f64::from(loudness.signum()) / 20.0)
}

/// How much both sides have in common.
const COHERENCE: [f64; 8] = [1.0, 0.937, 0.84118, 0.60092, 0.36764, 0.0, -0.589, -0.99];

/// How to mix the sound and its changed version, which have nothing in common.
fn plain_mix([loudness, coherence]: [i8; 2]) -> Mix {
    let ratio = ratio(loudness);
    let size = ratio.hypot(1.0);
    let (left, right) = (ratio / size, 1.0 / size);
    let half = COHERENCE[coherence as usize].acos() / 2.0;
    let turn = (half.tan() * (right - left) / (right + left)).atan();
    let real = |re: f64| Complex { re: re as f32, im: 0.0 };
    Mix {
        direct: [real(left * (turn + half).cos()), real(right * (turn - half).cos())],
        changed: [(left * (turn + half).sin()) as f32, (right * (turn - half).sin()) as f32],
        ..Mix::default()
    }
}

/// How far to turn the sides for a phase between them. The louder one turns less.
fn turns([loudness, coherence]: [i8; 2], phase: i8) -> [f32; 2] {
    let ratio = ratio(loudness);
    // Half a turn can go both ways. With a bit more than that, the left side goes to -π, and the
    // right side to π. Other decoders do the same.
    let phase_angle = f64::from(phase) * (PI + 1e-5) / 8.0;
    let (sin, cos) = phase_angle.sin_cos();
    let mut left = 0.0;
    if (loudness, phase) != (0, 8) {
        let square = ratio * ratio + 1.0;
        let product = 2.0 * ratio * COHERENCE[coherence as usize];
        let weight = ((square + product * cos) / (square + product)).powf(0.25);
        left = (weight * sin).atan2((2.0 - weight) * ratio + weight * cos);
    }
    [left, left - phase_angle].map(|turn| angle(turn as f32))
}

/// How to mix the sound with the second channel, or with its changed version if that one does not
/// have the band. Both are half of the difference of the sides, after a part that the sound
/// itself has is taken away.
fn predicted_mix([loudness, coherence]: [i8; 2], phase: i8, has_rest: bool) -> Mix {
    const LOUDEST: f64 = 1.2;
    let ratio = ratio(loudness);
    let common = COHERENCE[coherence as usize];
    let (sin, cos) = (f64::from(phase) * PI / 8.0).sin_cos();
    let square = ratio * ratio + 1.0;
    let sum = square + 2.0 * ratio * common * cos;
    let mut mix = Mix::default();
    if (loudness, coherence, phase) == (0, 0, 8) {
        // The sides are opposite to each other, so there is nothing in the mix.
        let gain = (0.5 / LOUDEST) as f32;
        let real = |re: f32| Complex { re, im: 0.0 };
        if has_rest {
            (mix.direct, mix.rest) = ([real(gain); 2], [gain, -gain]);
        } else {
            mix.direct = [real(gain), real(-gain)];
        }
        return mix;
    }
    let gain = 0.5 / (square / sum).sqrt().min(LOUDEST);
    let re = (ratio * ratio - 1.0) / sum;
    let im = 2.0 * ratio * common * sin / sum;
    let complex = |sign: f64| Complex {
        re: (gain * (1.0 + sign * re)) as f32,
        im: (gain * sign * im) as f32,
    };
    mix.direct = [complex(1.0), complex(-1.0)];
    let gain = gain as f32;
    if has_rest {
        mix.rest = [gain, -gain];
    } else {
        let changed = gain * (2.0 * ratio * (1.0 - common * common).sqrt() / sum) as f32;
        mix.changed = [changed, -changed];
    }
    mix
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The settings that have these bits, without spaces.
    fn settings(text: &str, form: u32) -> Result<Settings> {
        let digits: Vec<u8> = text.bytes().filter(|&b| b != b' ').map(|b| b - b'0').collect();
        let byte = |c: &[u8]| (0..8).fold(0, |n, i| n << 1 | c.get(i).unwrap_or(&0));
        let bytes: Vec<u8> = digits.chunks(8).map(byte).collect();
        Settings::read(&mut BitReader::new(&bytes), form)
    }

    #[test]
    fn settings_for_one_channel() {
        let found = settings("101 010 10 01 1 1 0 1", 1).unwrap();
        assert_eq!((found.bands(), found.phase_bands), (7, 3));
        assert_eq!((found.loudness, found.filters), (2, 1));
        assert_eq!(found.shaping, Shaping::Stored(3));
        assert!(found.many_sets && found.with_phases);
        assert_eq!(found.rest, None);
    }

    #[test]
    fn settings_for_a_second_channel() {
        let found = settings("011 000 00 00 0 1 1 00100 01001 1", 3).unwrap();
        assert_eq!(found.rest, Some(Rest { bands: 9, sides: true, highs_last: true }));
        // The bands of the second channel have phases too.
        assert_eq!((found.bands(), found.phase_bands), (14, 9));
    }

    #[test]
    fn wrong_settings() {
        assert!(settings("000 000 00 00 0 0 0", 1).is_err());
        assert!(settings("001 000 00 11 0 0 0", 1).is_err());
        assert!(settings("001 000 00 00 0 0 1 11101", 1).is_err());
        assert!(settings("111 000 00 00 0 0 0 00101 0", 2).is_err());
    }

    #[test]
    fn every_piece_has_a_band() {
        assert_eq!(FINEST_OF[..PIECES], [0, 1, 2, 3, 1, 0, 5, 4, 6, 7]);
        assert_eq!(FINEST_OF[PIECES..PIECES + 3], [8, 9, 10]);
        assert_eq!(FINEST_OF[ALL - 1], FINEST - 1);
        assert!(FINEST_OF[PIECES..].windows(2).all(|pair| (0..2).contains(&(pair[1] - pair[0]))));
    }

    /// The mix and the changed sound are equally loud and have nothing in common. That gives the
    /// levels of both sides, and what they have in common.
    #[test]
    fn mixes_have_the_wanted_levels() {
        for loudness in -14..15i8 {
            for coherence in 0..8i8 {
                let mix = plain_mix([loudness, coherence]);
                let [left, right] =
                    [0, 1].map(|side| [mix.direct[side].re, mix.changed[side]].map(f64::from));
                let product = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
                let (a, b) = (product(left, left), product(right, right));
                assert!((a + b - 1.0).abs() < 1e-5);
                assert!((a.sqrt() - ratio(loudness) * b.sqrt()).abs() < 1e-5);
                let common = product(left, right) - COHERENCE[coherence as usize] * (a * b).sqrt();
                assert!(common.abs() < 1e-5, "{loudness} {coherence} {common}");
            }
        }
    }

    /// The second channel is the difference of the sides, so it is not in their sum. The mix can be
    /// louder or quieter than the sum, but its factor has a limit.
    #[test]
    fn sides_add_up_to_the_mix_alone() {
        for (values, phase) in [([0, 0], 0), ([5, 3], 0), ([-9, 2], 3), ([3, 5], 12)] {
            let mix = predicted_mix(values, phase, true);
            let [a, b] = mix.direct;
            assert!((a.im + b.im).abs() < 1e-6);
            assert!((0.833..1.415).contains(&(a.re + b.re)));
            assert_eq!(mix.rest[0], -mix.rest[1]);
            assert_eq!(mix.changed, [0.0; 2]);
        }
    }

    #[test]
    fn phases_between_the_sides() {
        for phase in 0..16 {
            let [left, right] = turns([4, 1], phase);
            let wanted = f32::from(phase) * std::f32::consts::PI / 8.0;
            assert!(angle(left - right - wanted).abs() < 1e-4);
        }
        // The louder side turns less.
        let [left, right] = turns([10, 0], 3);
        assert!(left.abs() < right.abs());
    }
}
