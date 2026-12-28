//! Splits sound into narrow bands, and puts it together again.
//!
//! The bands have complex samples. There is one for every 32 samples of the input. When the output has
//! twice the rate, that is one for every 64 samples there. The input can also have a quarter or 3/8 of
//! the rate, and then there is one for every 16 or 24 samples of it.

use crate::filterbank::{cosine_transform, Complex, Cosines, Transform, Values};
use crate::tables::low_delay;
use crate::tables::subbands::WINDOW;
use std::f64::consts::PI;

/// Bands of the input. The output has twice as many at twice the rate.
pub(crate) const LOW_BANDS: usize = 32;
/// Bands of an output with twice the rate.
pub(crate) const BANDS: usize = 64;

/// One sample of each band.
pub(crate) type Column = Values<BANDS>;
/// One sample of each band of the input.
pub(crate) type LowColumn = Values<LOW_BANDS>;

/// How many samples before the current ones [`Subbands::split`] needs.
pub(crate) const BEFORE: usize = 288;

/// What the filters of all channels have in common.
pub(crate) struct Subbands {
    splitter: Splitter,
    /// The windows for outputs with 32 and 64 bands.
    join_windows: [Vec<f32>; 2],
    small: Transform<LOW_BANDS, { LOW_BANDS / 2 }>,
    large: Transform<BANDS, { BANDS / 2 }>,
    /// Moves the phase of each band of an output with 32 and 64 bands. The usual filter for 64 bands
    /// does not need it.
    turns: [Option<Column>; 2],
}

/// What the filter for an input needs.
struct Splitter {
    bands: usize,
    /// In the order of the samples.
    window: Vec<f32>,
    transform: Box<dyn Cosines>,
    /// Moves the phase of each band: the factors for the real and the imaginary part.
    twist: [LowColumn; 2],
}

/// The last values of the filter for an output. There are 10 parts with two values for each band.
pub(crate) struct JoinHistory {
    values: Vec<f32>,
    /// The part that came last. The one before it follows, and the first part comes after the last.
    newest: usize,
}

const PARTS: usize = 10;

impl JoinHistory {
    /// The state before the first sample.
    pub fn new(bands: usize) -> Self {
        JoinHistory { values: vec![0.0; 2 * PARTS * bands], newest: 0 }
    }
}

/// The factors that move each band by so many samples.
fn turn(k: usize, bands: usize, samples: f64, scale: f64) -> Complex {
    Complex::from_angle(-PI / bands as f64 * samples * (k as f64 + 0.5), scale)
}

/// The factors that move each of so many bands by so many samples.
fn turns(bands: usize, samples: f64) -> Column {
    let mut turns = Column::ZERO;
    (0..bands).for_each(|k| turns.set(k, turn(k, bands, samples, 1.0)));
    turns
}

/// The window with its signs, for a filter with any number of bands.
pub(crate) fn window(bands: usize) -> Vec<f32> {
    let value = |i: usize| f64::from(WINDOW[i.min(640 - i)]);
    let values = (0..PARTS * bands).map(|n| {
        let place = (n * BANDS) as f64 / bands as f64;
        let part = place.fract();
        let mean = value(place as usize) * (1.0 - part) + value(place as usize + 1) * part;
        // The signs alternate, because that folds it to the size of the transform.
        (if n / (2 * bands) % 2 == 0 { mean } else { -mean }) as f32
    });
    values.collect()
}

/// The same for the filters of AAC ELD, with 32 or 64 bands. Most of the window is close to its
/// newest sample.
fn low_delay_window(bands: usize) -> Vec<f32> {
    let step = BANDS / bands;
    low_delay::SUBBANDS
        .chunks_exact(step)
        .map(|all| all.iter().sum::<f32>() / step as f32)
        .collect()
}

impl Splitter {
    /// `samples` is how late the filter is.
    fn new(bands: usize, mut window: Vec<f32>, samples: f64) -> Self {
        let mut twist = [LowColumn::ZERO; 2];
        // The scale makes up for the one of the transform, and for a shorter window.
        for k in 0..bands {
            let Complex { re, im } = turn(k, bands, samples, BANDS as f64);
            twist[0].set(k, Complex { re, im });
            // The imaginary part changes its sign in every other band.
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            twist[1].set(k, Complex { re: -im * sign, im: re * sign });
        }
        window.reverse();
        Splitter { bands, window, transform: cosine_transform(bands), twist }
    }

    fn run(&self, samples: &[f32], column: &mut LowColumn) {
        // It is faster if the compiler knows the number.
        match self.bands {
            32 => self.run_with::<32>(samples, column),
            24 => self.run_with::<24>(samples, column),
            _ => self.run_with::<16>(samples, column),
        }
    }

    fn run_with<const COUNT: usize>(&self, samples: &[f32], column: &mut LowColumn) {
        let (mut low, mut high) = ([0.0; COUNT], [0.0; COUNT]);
        let parts = samples.chunks_exact(2 * COUNT).zip(self.window.chunks_exact(2 * COUNT));
        for (samples, window) in parts {
            for i in 0..COUNT {
                low[i] += samples[i] * window[i];
                high[i] += samples[COUNT + i] * window[COUNT + i];
            }
        }
        let first: [f32; COUNT] = std::array::from_fn(|i| high[COUNT - 1 - i] - low[i]);
        let second: [f32; COUNT] = std::array::from_fn(|i| high[i] + low[COUNT - 1 - i]);
        let (mut re, mut im) = ([0.0; COUNT], [0.0; COUNT]);
        self.transform.run(&first, &mut re);
        self.transform.run(&second, &mut im);
        let [a, b] = &self.twist;
        for k in 0..COUNT {
            column.re[k] = re[k] * a.re[k] + im[k] * b.re[k];
            column.im[k] = re[k] * a.im[k] + im[k] * b.im[k];
        }
    }
}

impl Subbands {
    /// `low_bands` is for the input: 32, 24 or 16.
    pub fn new(low_bands: usize) -> Self {
        // The filter is late by a half and a quarter of a sample. With less bands, the quarter gets
        // smaller.
        let samples = 0.5 + low_bands as f64 / 128.0;
        Subbands {
            splitter: Splitter::new(low_bands, window(low_bands), samples),
            join_windows: [window(LOW_BANDS), window(BANDS)],
            small: Transform::new(),
            large: Transform::new(),
            // With half the samples, the filter for the output is a quarter of a sample early.
            turns: [Some(turns(LOW_BANDS, 0.25)), None],
        }
    }

    /// The filters of AAC ELD, for an input with 32 bands.
    pub fn low_delay() -> Self {
        // The phases fit to where the window is loud.
        let late = |bands: usize| 1.5 * bands as f64;
        Subbands {
            splitter: Splitter::new(LOW_BANDS, low_delay_window(LOW_BANDS), late(LOW_BANDS)),
            join_windows: [low_delay_window(LOW_BANDS), low_delay_window(BANDS)],
            small: Transform::new(),
            large: Transform::new(),
            turns: [LOW_BANDS, BANDS].map(|bands| Some(turns(bands, -late(bands)))),
        }
    }

    /// Splits samples into bands. They start with those before the block.
    pub fn split(&self, samples: &[f32], columns: &mut [LowColumn]) {
        // With less bands the filter is shorter.
        let bands = self.splitter.bands;
        let samples = &samples[BEFORE - (PARTS - 1) * bands..];
        for (samples, column) in samples.windows(PARTS * bands).step_by(bands).zip(columns) {
            self.splitter.run(samples, column);
        }
    }

    /// Makes 64 samples from a sample of each band, or 32 when only the lower half is used. They
    /// are from -1 to 1.
    pub fn join(&self, history: &mut JoinHistory, column: &Column, samples: &mut [f32]) {
        let large = samples.len() == BANDS;
        let mut turned = Column::ZERO;
        let mut column = column;
        if let Some(turns) = &self.turns[usize::from(large)] {
            for k in 0..samples.len() {
                let (re, im) = (turns.re[k], turns.im[k]);
                turned.re[k] = column.re[k] * re - column.im[k] * im;
                turned.im[k] = column.re[k] * im + column.im[k] * re;
            }
            column = &turned;
        }
        let window = &self.join_windows[usize::from(large)];
        if large {
            join(&self.large, window, history, &column.re, &column.im, samples);
        } else {
            let half = |values: &[f32; BANDS]| std::array::from_fn(|k| values[k]);
            join(&self.small, window, history, &half(&column.re), &half(&column.im), samples);
        }
    }
}

fn join<const SIZE: usize, const HALF: usize>(
    transform: &Transform<SIZE, HALF>,
    window: &[f32],
    history: &mut JoinHistory,
    re: &[f32; SIZE],
    im: &[f32; SIZE],
    samples: &mut [f32],
) {
    // The transform divides by the number of bands, but the format always by 64. It has the loudest
    // sample at 32768.
    let scale = SIZE as f32 / BANDS as f32 / 32768.0;
    let mut reversed = *im;
    reversed.reverse();
    let (mut cosines, mut sines) = ([0.0; SIZE], [0.0; SIZE]);
    transform.cosines(re, &mut cosines);
    // With the input from back to front, the results are those of sines, but every other one has
    // the wrong sign.
    transform.cosines(&reversed, &mut sines);
    sines.iter_mut().skip(1).step_by(2).for_each(|value| *value = -*value);

    history.newest = (history.newest + PARTS - 1) % PARTS;
    let newest = &mut history.values[2 * SIZE * history.newest..][..2 * SIZE];
    let (low, high) = newest.split_at_mut(SIZE);
    for i in 0..SIZE {
        low[i] = (sines[i] - cosines[i]) * scale;
        high[i] = (cosines[SIZE - 1 - i] + sines[SIZE - 1 - i]) * scale;
    }

    samples.fill(0.0);
    for (i, window) in window.chunks_exact(SIZE).enumerate() {
        // The parts take turns with their first and second half.
        let start = 2 * SIZE * ((history.newest + i) % PARTS) + SIZE * (i % 2);
        let values = &history.values[start..start + SIZE];
        for ((sample, value), factor) in samples.iter_mut().zip(values).zip(window) {
            *sample += value * factor;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tone goes through both filters.
    fn through(filters: &Subbands, bands: usize) {
        let low_bands = filters.splitter.bands;
        let mut after = JoinHistory::new(bands);
        let step = 0.3;
        let input: Vec<f32> = (0..3488).map(|i| (i as f32 * step).sin() * 1000.0).collect();
        let mut output = Vec::new();
        let mut columns = vec![LowColumn::ZERO; (input.len() - BEFORE) / low_bands];
        filters.split(&input, &mut columns);
        for low in columns {
            let mut column = Column::ZERO;
            column.re[..LOW_BANDS].copy_from_slice(&low.re);
            column.im[..LOW_BANDS].copy_from_slice(&low.im);
            let mut samples = vec![0.0; bands];
            filters.join(&mut after, &column, &mut samples);
            output.extend(samples.iter().map(|sample| sample * 32768.0));
        }
        // Compare with the same tone at the rate of the output, with any delay.
        let ratio = bands as f32 / low_bands as f32;
        let output = &output[1000..];
        let (mut re, mut im) = (0.0f64, 0.0f64);
        for (i, &sample) in output.iter().enumerate() {
            let phase = f64::from(i as f32 * step / ratio);
            re += f64::from(sample) * phase.cos();
            im += f64::from(sample) * phase.sin();
        }
        let scale = 2.0 / output.len() as f64;
        let mut worst = 0.0f64;
        for (i, &sample) in output.iter().enumerate() {
            let phase = f64::from(i as f32 * step / ratio);
            let tone = scale * (re * phase.cos() + im * phase.sin());
            worst = worst.max((tone - f64::from(sample)).abs());
        }
        let level = scale * re.hypot(im);
        assert!((level - 1000.0).abs() < 2.0 && worst < 2.0, "level {level}, error {worst}");
    }

    #[test]
    fn split_and_join_keep_the_sound() {
        through(&Subbands::new(LOW_BANDS), BANDS);
        through(&Subbands::new(LOW_BANDS), LOW_BANDS);
        through(&Subbands::new(24), BANDS);
        through(&Subbands::new(16), BANDS);
        through(&Subbands::low_delay(), BANDS);
        through(&Subbands::low_delay(), LOW_BANDS);
    }
}
