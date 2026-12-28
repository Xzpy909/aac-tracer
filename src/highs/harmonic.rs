//! Makes high frequencies that are harmonics of the low ones. Only xHE-AAC has this.
//!
//! Copies of low subbands are not at multiples of the pitch, so they can sound rough. Here the
//! phases of the low frequencies are multiplied by 2, 3 or 4 instead, which moves each tone to a
//! multiple of its frequency.

use super::bands::Bands;
use super::sound::{Form, BACK};
use crate::filterbank::{Complex, Values};
use crate::subbands::{Column, LowColumn, BANDS};
use crate::tables::subbands::WINDOW;
use std::f64::consts::PI;
use std::ops::Range;

/// The highest harmonic.
const HIGHEST: usize = 4;
/// How far the output is late, in columns.
pub(crate) const LATE: usize = 32;
/// The columns from before a block that are needed to start with new bands.
const HISTORY: usize = 64;
/// The narrow subbands have a sample for every second column. This is how many of them are needed
/// from before the current ones.
const BEFORE: usize = 12;
/// The narrow sample in the middle of what makes an output, counted from the first one.
const MIDDLE: usize = 6;
/// The parts of the window of a filter. Each has a value for every band.
const PARTS: usize = 10;

pub(crate) struct Harmonics {
    form: Form,
    /// The last columns of the input.
    history: Vec<LowColumn>,
    filters: Option<Filters>,
    /// The harmonics that are not complete yet.
    output: Vec<Column>,
    /// The complete ones of the block, after the last ones of the block before.
    columns: Vec<Column>,
}

impl Harmonics {
    pub fn new(form: Form) -> Self {
        Harmonics {
            form,
            history: vec![LowColumn::ZERO; HISTORY],
            filters: None,
            output: Vec::new(),
            columns: vec![Column::ZERO; BACK + form.extra() + form.columns()],
        }
    }

    /// Has to be called when the bands change.
    pub fn restart(&mut self) {
        self.filters = None;
    }

    /// Takes the columns of a block, and gives those of the harmonics. They come after the last ones
    /// of the block before.
    pub fn run(&mut self, low: &[LowColumn], bands: &Bands, pitch: usize) -> &[Column] {
        if self.filters.is_none() {
            self.filters = Some(Filters::new(bands, self.form.low_bands()));
            self.output = vec![Column::ZERO; low.len() + 2 * BEFORE];
            let history = std::mem::take(&mut self.history);
            for low in history.chunks_exact(low.len()) {
                self.add(low, bands, pitch);
            }
            self.history = history;
        }
        self.keep(low);
        self.add(low, bands, pitch);
        &self.columns
    }

    /// Does what [`run`](Self::run) does when there are no bands yet.
    pub fn keep(&mut self, low: &[LowColumn]) {
        self.history.drain(..low.len());
        self.history.extend_from_slice(low);
    }

    fn add(&mut self, low: &[LowColumn], bands: &Bands, pitch: usize) {
        let filters = self.filters.as_mut().expect("the filters are there");
        filters.split(low);
        // The pitch is stored in steps of 1/12 or 1/24 of a narrow subband.
        let steps = 6 * self.form.per_step;
        let pitch = (pitch >= steps).then_some(Pitch { pitch, steps });
        let borders = &bands.harmonics;
        for (number, range) in (2..=HIGHEST).zip(borders.windows(2)) {
            add_harmonic(number, range[0]..range[1], filters, pitch, &mut self.output);
        }
        self.columns.drain(..low.len());
        let start = self.columns.len();
        self.columns.extend(self.output.drain(..low.len()));
        self.output.resize(low.len() + 2 * BEFORE, Column::ZERO);
        for column in &mut self.columns[start..] {
            for (k, &turn) in filters.turns.iter().enumerate().take(bands.end()).skip(bands.low_end)
            {
                column.set(k, times(column.get(k), turn));
            }
            // If the harmonics end too early, the highest ones are repeated.
            for &(from, to, count) in &bands.repeats {
                column.re.copy_within(from..from + count, to);
                column.im.copy_within(from..from + count, to);
            }
        }
    }
}

/// Makes narrow subbands from the low ones, with half the width.
struct Filters {
    /// The low subbands that are used.
    first: usize,
    size: usize,
    /// The factors for the real and the imaginary part of each low subband, for a real sound.
    real: Vec<[f32; 2]>,
    /// The cosines for all bands, one list for each of the first values of the filter.
    cosines: Vec<f32>,
    window: Vec<f32>,
    /// The last values of the filter for the sound. The newest are first.
    values: Vec<f32>,
    /// The last samples of the sound. The newest are first.
    sound: Vec<f32>,
    /// The part of the sound that the next block still needs.
    rest: Vec<f32>,
    /// The cosines and sines for the narrow subbands, one list for each distance of two sums from the
    /// middle one.
    waves: Vec<Values<{ 2 * MOST }>>,
    narrow_window: Vec<f32>,
    /// The samples of the narrow subbands, also those from before the block.
    narrow: Vec<Column>,
    /// How far each subband of the output is turned.
    turns: [Complex; BANDS],
}

/// The most low subbands that can be used.
const MOST: usize = 20;

impl Filters {
    fn new(bands: &Bands, low_bands: usize) -> Self {
        /// The first low subband that is used, for every place where the high ones start.
        const FIRST: [usize; 33] = [
            0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 4, 4, 4, 4, 4, 6, 6, 6, 8, 8, 8, 8, 8, 10, 10, 10, 12,
            12, 12, 12, 12, 12, 12,
        ];
        let start = bands.low_end;
        let size = 4 * ((start + 4) / 8 + 1);
        let first = FIRST[start].min(low_bands.saturating_sub(size));
        let angle = |k: usize| (191.0 - 130.0 * k as f64 - 2.0 * first as f64) * PI / 256.0;
        let real = (0..size).map(|k| {
            let turn = Complex::from_angle(angle(k), 1.0);
            [turn.re, turn.im]
        });
        let cosines = (0..2 * size).flat_map(|n| {
            (0..size).map(move |k| {
                let phase = PI / size as f64 * (k as f64 + 0.5) * (n as f64 - size as f64 / 2.0);
                (phase.cos() / size as f64) as f32
            })
        });
        let waves = (0..=2 * size).map(|n| {
            let mut waves = Values::ZERO;
            for k in 0..2 * size {
                let step = PI / (2 * size) as f64 * (k as f64 + 0.5);
                waves.set(k, Complex::from_angle(step * n as f64, 1.0));
            }
            waves
        });
        Filters {
            first,
            size,
            real: real.collect(),
            cosines: cosines.collect(),
            window: window(size),
            values: vec![0.0; 2 * PARTS * size],
            sound: vec![0.0; 2 * PARTS * size],
            rest: vec![0.0; size],
            waves: waves.collect(),
            narrow_window: window(2 * size),
            narrow: vec![Column::ZERO; BEFORE],
            turns: std::array::from_fn(|k| {
                Complex::from_angle((2 * k + 1) as f64 * 127.0 / 256.0 * PI, 1.0)
            }),
        }
    }

    /// The narrow subbands that there are.
    fn used(&self) -> Range<usize> {
        2 * self.first..2 * (self.first + self.size)
    }

    /// Splits the sound of a block into narrow subbands.
    fn split(&mut self, low: &[LowColumn]) {
        let size = self.size;
        let mut sound = std::mem::take(&mut self.rest);
        for column in low {
            let mut input = [0.0; MOST];
            for (k, (input, [re, im])) in input.iter_mut().zip(&self.real).enumerate() {
                let value = column.get(self.first + k);
                *input = re * value.re + im * value.im;
            }
            self.values.copy_within(..2 * (PARTS - 1) * size, 2 * size);
            for (value, cosines) in self.values.iter_mut().zip(self.cosines.chunks_exact(size)) {
                *value = cosines.iter().zip(&input).map(|(a, b)| a * b).sum();
            }
            let mut samples = [0.0; MOST];
            for (i, window) in self.window.chunks_exact(size).enumerate() {
                // The parts take turns with their first and second half.
                let values = &self.values[(2 * i + i % 2) * size..];
                for ((sample, value), factor) in samples.iter_mut().zip(values).zip(window) {
                    *sample += value * factor;
                }
            }
            sound.extend_from_slice(&samples[..size]);
        }

        self.narrow.drain(..self.narrow.len() - BEFORE);
        for new in sound[1..].chunks_exact(2 * size) {
            self.sound.copy_within(..2 * (PARTS - 1) * size, 2 * size);
            self.sound.iter_mut().zip(new.iter().rev()).for_each(|(old, new)| *old = *new);
            let mut sums = [0.0; 4 * MOST];
            let parts = self.sound.chunks_exact(4 * size);
            for (samples, window) in parts.zip(self.narrow_window.chunks_exact(4 * size)) {
                for ((sum, sample), factor) in sums.iter_mut().zip(samples).zip(window) {
                    *sum += sample * factor;
                }
            }
            // The cosines are the same on both sides of the middle, and the sines are opposite.
            let mut column = Column::ZERO;
            let range = self.used();
            let (re, im) = (&mut column.re[range.clone()], &mut column.im[range]);
            for (n, waves) in self.waves.iter().enumerate() {
                let before = sums[2 * size - n];
                let after = if n % (2 * size) == 0 { 0.0 } else { sums[2 * size + n] };
                let (sum, difference) = (after + before, after - before);
                re.iter_mut().zip(&waves.re).for_each(|(re, wave)| *re += sum * wave);
                im.iter_mut().zip(&waves.im).for_each(|(im, wave)| *im += difference * wave);
            }
            self.narrow.push(column);
        }
        // The last block of samples lacks one, which the next column has.
        self.rest = sound[sound.len() - size..].to_vec();
    }
}

/// The window of the band filters for another number of bands, with its signs.
fn window(size: usize) -> Vec<f32> {
    let value = |i: usize| f64::from(WINDOW[i.min(640 - i)]);
    let values = (0..PARTS * size).map(|n| {
        let place = (n * BANDS) as f64 / size as f64;
        let part = place.fract();
        let mean = value(place as usize) * (1.0 - part) + value(place as usize + 1) * part;
        (if n / (2 * size) % 2 == 0 { mean } else { -mean }) as f32
    });
    values.collect()
}

/// Adds the harmonics with one number for a range of the subbands.
fn add_harmonic(
    number: usize,
    range: Range<usize>,
    filters: &Filters,
    pitch: Option<Pitch>,
    output: &mut [Column],
) {
    let (narrow, used) = (&filters.narrow, filters.used());
    // A product of so many values has the right phase, and with their roots also the right level.
    let units: Vec<Column> =
        narrow.iter().map(|column| roots(column, number, used.clone())).collect();
    // The third harmonic needs samples in the middle between two others.
    let halves: Vec<Column> = if number == 3 {
        narrow
            .windows(2)
            .map(|pair| roots(&middle(&pair[0], &pair[1]), number, used.clone()))
            .collect()
    } else {
        Vec::new()
    };

    // One value comes from the time of the output, and one from the center. The second one counts
    // several times. Some harmonics are between two subbands, so both of them are used.
    let second = move |band: usize| match number {
        2 => band,
        3 => 2 * band / 3 + usize::from(2 * band % 3 == 2),
        _ if band % 2 == 1 => band / 2 + 1,
        _ => (band / 2).saturating_sub(1),
    };
    let first = move |band: usize| 2 * band / number;
    let gather = |columns: &[Column], place: &dyn Fn(usize) -> usize, count: usize| {
        let gather = |column: &Column| {
            let mut result = Column::ZERO;
            range.clone().for_each(|band| result.set(band, power(column.get(place(band)), count)));
            result
        };
        columns.iter().map(gather).collect::<Vec<_>>()
    };
    let pairs: &[[&dyn Fn(usize) -> usize; 2]] =
        if number == 3 { &[[&second, &first], [&first, &second]] } else { &[[&second, &first]] };
    let factor = [0.0, 0.0, 1.0 / 3.0, 0.235_702_25, 2.0 / 3.0][number];
    for [side, center] in pairs {
        let sides = gather(&units, side, 1);
        let middles = gather(&halves, side, 1);
        let centers = gather(&units[MIDDLE..], center, number - 1);
        for i in 0..narrow.len() - BEFORE {
            // Every second column of the output is at the time of a narrow sample.
            let output = &mut output[2 * i + number - 1..][..14 - 2 * number];
            for (k, sum) in output.iter_mut().enumerate() {
                let side = match number {
                    2 => &sides[i + 1 + k],
                    3 if k % 2 == 1 => &middles[i + k / 2 * 3 + 1],
                    3 => &sides[i + k / 2 * 3],
                    _ => &sides[i + 2 * k],
                };
                add_products(sum, side, &centers[i], factor, range.clone());
            }
        }
    }

    let Some(pitch) = pitch else { return };
    let factor = [0.0, 0.0, 5.0 / 3.0, 1.8856, 2.0][number];
    for i in 0..narrow.len() - BEFORE {
        let output = &mut output[2 * i..];
        let center = &units[i + MIDDLE];
        for band in range.clone() {
            let column = &narrow[i + MIDDLE];
            let Some(pair) = Pair::find(number, band, pitch, column) else { continue };
            let center_value = power(center.get(pair.center), number - pair.count);
            let side = match (number, pair.count) {
                (3, _) => &halves[i + MIDDLE - 2],
                (_, count) => &units[i + MIDDLE - number / (2 * count)],
            };
            let first = times(power(side.get(pair.side), pair.count), center_value);
            let turn = Complex::from_angle(pair.turn, 1.0);
            add(&mut output[MIDDLE - 1], band, times(first, turn), factor);
            let second = times(power(center.get(pair.side), pair.count), center_value);
            add(&mut output[MIDDLE], band, second, factor);
        }
    }
}

/// Adds the products of some values of two columns.
fn add_products(sum: &mut Column, a: &Column, b: &Column, factor: f32, range: Range<usize>) {
    let count = range.len();
    let (sum_re, sum_im) = (&mut sum.re[range.clone()], &mut sum.im[range.clone()]);
    let (a_re, a_im) = (&a.re[range.clone()], &a.im[range.clone()]);
    let (b_re, b_im) = (&b.re[range.clone()], &b.im[range][..count]);
    for k in 0..count {
        sum_re[k] += (a_re[k] * b_re[k] - a_im[k] * b_im[k]) * factor;
        sum_im[k] += (a_re[k] * b_im[k] + a_im[k] * b_re[k]) * factor;
    }
}

/// The distance of the harmonics in the input.
#[derive(Clone, Copy)]
struct Pitch {
    pitch: usize,
    /// The width of a narrow subband has this many steps of the pitch.
    steps: usize,
}

/// Two neighbors in the harmonics of the input. A harmonic that would be between them can be made
/// from both.
struct Pair {
    /// The narrow subband that only counts at the current time.
    center: usize,
    /// The other one, and how often it counts.
    side: usize,
    count: usize,
    /// How far its first sample has to be turned, as an angle.
    turn: f64,
}

impl Pair {
    /// Finds the loudest pair for a subband, if it is louder than what is there without it.
    fn find(number: usize, band: usize, pitch: Pitch, narrow: &Column) -> Option<Self> {
        let loudness = |k: usize| narrow.re[k] * narrow.re[k] + narrow.im[k] * narrow.im[k];
        let Pitch { pitch, steps } = pitch;
        let mut loudest = 0.0;
        let mut found = None;
        for part in 1..number {
            // The first of the two starts `part` pitches lower than the harmonic, which is divided
            // by its number. Some pitches are just at the border of two subbands, so this must not
            // be rounded.
            let (goal, width) = ((2 * band + 1) * steps, number * steps);
            if part * pitch >= goal + width {
                continue;
            }
            let low = goal.saturating_sub(part * pitch) / width;
            let high = (goal + (number - part) * pitch) / width;
            if high >= BANDS {
                continue;
            }
            let both = loudness(low).min(loudness(high));
            if both > loudest {
                loudest = both;
                found = Some((part, low, high));
            }
        }
        let (part, low, high) = found.filter(|_| loudest > loudness(2 * band / number))?;
        let count = part.min(number - part);
        // The samples that are multiplied are `number / (2 * count)` steps apart.
        let turn = pitch as f64 / steps as f64 * PI * (number - count) as f64 / 2.0;
        Some(if part <= number - part {
            Pair { center: low, side: high, count, turn }
        } else {
            Pair { center: high, side: low, count, turn: -turn }
        })
    }
}

/// The sample between two others.
fn middle(before: &Column, after: &Column) -> Column {
    let mut middle = Column::ZERO;
    for k in 0..BANDS {
        // The phases of the bands turn by a different number of quarters.
        let turn = [(1.0, 1.0), (1.0, -1.0), (-1.0, -1.0), (-1.0, 1.0)][(k + 1) % 4];
        let turn = Complex { re: turn.0 * 0.398_403_34, im: turn.1 * 0.398_403_34 };
        let (a, b) = (before.get(k), times(after.get(k), turn));
        let a = times(a, Complex { re: turn.re, im: -turn.im });
        middle.set(k, Complex { re: a.re + b.re, im: a.im + b.im });
    }
    middle
}

/// Gives each value in a range the root of its size. The phases stay.
fn roots(column: &Column, number: usize, range: Range<usize>) -> Column {
    let mut result = Column::ZERO;
    let factor = |power: f32| match number {
        2 => 1.0 / power.sqrt().sqrt(),
        3 => 1.0 / power.cbrt(),
        _ => {
            let root = power.sqrt().sqrt();
            1.0 / (root * root.sqrt())
        }
    };
    for k in range {
        let (re, im) = (column.re[k], column.im[k]);
        let factor = factor(re * re + im * im + 1e-17);
        (result.re[k], result.im[k]) = (re * factor, im * factor);
    }
    result
}

fn times(a: Complex, b: Complex) -> Complex {
    Complex { re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re }
}

fn power(value: Complex, count: usize) -> Complex {
    (1..count).fold(value, |product, _| times(product, value))
}

fn add(sum: &mut Column, band: usize, value: Complex, factor: f32) {
    sum.re[band] += value.re * factor;
    sum.im[band] += value.im * factor;
}

#[cfg(test)]
mod tests {
    use super::super::bands::Header;
    use super::*;
    use crate::bits::BitReader;
    use crate::subbands::{JoinHistory, Subbands, BEFORE as START};

    /// The strongest frequency in each range that the harmonics of a tone have, in thousandths of the
    /// core's sample rate.
    fn strongest(tone: f64, ranges: [Range<u32>; 3]) -> [u32; 3] {
        let form = Form { per_step: 2, stretched: true };
        // From number 5 to number 9, with narrow bands
        let mut bits = BitReader::new(&[0b0101_1001, 0b1001_1100]);
        let header = Header::read_short(&mut bits).unwrap();
        let bands = Bands::new(&header, 44100, form.low_bands()).unwrap();
        let filters = Subbands::new();
        let input: Vec<f32> = (0..8 * 1024 + START)
            .map(|i| (i as f64 * tone * 2.0 * PI).sin() as f32 * 1000.0)
            .collect();
        let mut low = vec![LowColumn::ZERO; 8 * 32];
        filters.split(&input, 32, &mut low);
        let mut harmonics = Harmonics::new(form);
        let mut after = JoinHistory::new(BANDS);
        let mut output = Vec::new();
        for low in low.chunks_exact(form.columns()) {
            for column in &harmonics.run(low, &bands, 0)[BACK + form.extra()..] {
                let mut samples = vec![0.0; BANDS];
                filters.join(&mut after, column, &mut samples);
                output.extend(samples);
            }
        }
        let output = &output[output.len() - 4096..];
        let strength = |frequency: f64| {
            let sum = output.iter().enumerate().fold((0.0, 0.0), |(re, im), (i, &sample)| {
                let turn = Complex::from_angle(i as f64 * frequency * PI, f64::from(sample));
                (re + turn.re, im + turn.im)
            });
            sum.0.hypot(sum.1)
        };
        let strength = |thousandths: &u32| strength(f64::from(*thousandths) / 1000.0);
        ranges.map(|range| range.max_by(|a, b| strength(a).total_cmp(&strength(b))).unwrap())
    }

    #[test]
    fn tones_get_harmonics() {
        // Each of the 64 subbands is 1/64 wide. The second harmonics start at 14, the third ones at 28
        // and the fourth ones at 39. They end at 47.
        let ranges = [220..430, 440..600, 620..730];
        assert_eq!(strongest(0.18, ranges.clone()), [360, 540, 720]);
        assert_eq!(strongest(0.165, ranges), [330, 495, 660]);
    }
}
