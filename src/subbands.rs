//! Splits sound into narrow bands, and puts it together again.
//!
//! The bands have complex samples. There is one for every 32 samples of the input. When the output has
//! twice the rate, that is one for every 64 samples there. The input can also have a quarter of the
//! rate, and then there is one for every 16 samples of it.

use crate::filterbank::{Complex, Transform, Values};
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

/// Bands of the input when the output has four times the rate.
pub(crate) const FEW_BANDS: usize = LOW_BANDS / 2;

/// The window with its signs. They alternate, because that folds it to the size of the transform.
fn window(i: usize) -> f32 {
    WINDOW[i.min(640 - i)] * if i / 128 % 2 == 0 { 1.0 } else { -1.0 }
}

/// What the filters of all channels have in common.
pub(crate) struct Subbands {
    /// The windows for inputs with 32 and 16 bands, in the order of the samples.
    split_windows: [Vec<f32>; 2],
    /// The windows for outputs with 32 and 64 bands.
    join_windows: [Vec<f32>; 2],
    small: Transform<LOW_BANDS, { LOW_BANDS / 2 }>,
    large: Transform<BANDS, { BANDS / 2 }>,
    /// Moves the phase of each band of the input: the factors for the real and the imaginary part.
    twist: [LowColumn; 2],
    /// The cosines for an input with 16 bands, and the same factors for it.
    few_cosines: [[f32; FEW_BANDS]; FEW_BANDS],
    few_twist: [LowColumn; 2],
    /// Moves the phase of each band of an output with the same rate.
    late: LowColumn,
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

impl Subbands {
    pub fn new() -> Self {
        let turn = |k: usize, bands: usize, samples: f64, scale: f64| {
            Complex::from_angle(-PI / bands as f64 * samples * (k as f64 + 0.5), scale)
        };
        // The filter is late by a half and a quarter of a sample, or an eighth for half the bands.
        let twist = |bands: usize, scale: f64| {
            let mut twist = [LowColumn::ZERO; 2];
            for k in 0..bands {
                // The factor of 2 is part of the format.
                let samples = 0.5 + bands as f64 / 128.0;
                let Complex { re, im } = turn(k, bands, samples, 2.0 * scale);
                twist[0].set(k, Complex { re, im });
                // The imaginary part changes its sign in every other band.
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                twist[1].set(k, Complex { re: -im * sign, im: re * sign });
            }
            twist
        };
        let mut late = LowColumn::ZERO;
        for k in 0..LOW_BANDS {
            late.set(k, turn(k, LOW_BANDS, 0.25, 1.0));
        }
        let cosine = |n: usize, k: usize| {
            (PI / FEW_BANDS as f64 * (n as f64 + 0.5) * (k as f64 + 0.5)).cos() as f32
        };
        Subbands {
            split_windows: [2, 4].map(|step| {
                let count = 640 / step;
                (0..count).rev().map(|i| window(step * i)).collect()
            }),
            join_windows: [2, 1].map(|step| (0..640).step_by(step).map(window).collect()),
            small: Transform::new(),
            large: Transform::new(),
            // 32 undoes the scale of the transform.
            twist: twist(LOW_BANDS, LOW_BANDS as f64),
            few_cosines: std::array::from_fn(|k| std::array::from_fn(|n| cosine(n, k))),
            few_twist: twist(FEW_BANDS, 2.0),
            late,
        }
    }

    /// Splits samples into 32 or 16 bands. They start with those before the block.
    pub fn split(&self, samples: &[f32], bands: usize, columns: &mut [LowColumn]) {
        if bands == LOW_BANDS {
            let parts = samples.windows(BEFORE + LOW_BANDS).step_by(LOW_BANDS);
            for (samples, column) in parts.zip(columns) {
                let [first, second] = fold(samples, &self.split_windows[0]);
                let (mut re, mut im) = ([0.0; LOW_BANDS], [0.0; LOW_BANDS]);
                self.small.cosines(&first, &mut re);
                self.small.cosines(&second, &mut im);
                twist(&self.twist, &re, &im, column);
            }
        } else {
            // With half the bands the filter has half the length.
            let samples = &samples[BEFORE / 2..];
            let parts = samples.windows(BEFORE / 2 + FEW_BANDS).step_by(FEW_BANDS);
            for (samples, column) in parts.zip(columns) {
                let sums: [[f32; FEW_BANDS]; 2] = fold(samples, &self.split_windows[1]);
                let [re, im] = sums.map(|sums| {
                    self.few_cosines.map(|row| row.iter().zip(&sums).map(|(a, b)| a * b).sum())
                });
                twist(&self.few_twist, &re, &im, column);
            }
        }
    }

    /// Makes 64 samples from a sample of each band, or 32 when only the lower half is used. They
    /// are from -1 to 1.
    pub fn join(&self, history: &mut JoinHistory, column: &Column, samples: &mut [f32]) {
        if samples.len() == BANDS {
            join(&self.large, &self.join_windows[1], history, &column.re, &column.im, samples);
        } else {
            // With half the samples, the filter is a quarter of a sample early.
            let mut turned = LowColumn::ZERO;
            for k in 0..LOW_BANDS {
                let (re, im) = (self.late.re[k], self.late.im[k]);
                turned.re[k] = column.re[k] * re - column.im[k] * im;
                turned.im[k] = column.re[k] * im + column.im[k] * re;
            }
            join(&self.small, &self.join_windows[0], history, &turned.re, &turned.im, samples);
        }
    }
}

/// Weights the samples and folds them to what the cosine transforms for the real and the imaginary
/// part need.
fn fold<const SIZE: usize>(samples: &[f32], window: &[f32]) -> [[f32; SIZE]; 2] {
    let (mut low, mut high) = ([0.0; SIZE], [0.0; SIZE]);
    for (samples, window) in samples.chunks_exact(2 * SIZE).zip(window.chunks_exact(2 * SIZE)) {
        for i in 0..SIZE {
            low[i] += samples[i] * window[i];
            high[i] += samples[SIZE + i] * window[SIZE + i];
        }
    }
    [
        std::array::from_fn(|i| high[SIZE - 1 - i] - low[i]),
        std::array::from_fn(|i| high[i] + low[SIZE - 1 - i]),
    ]
}

/// Moves the phase of each band. The rest of the column stays empty.
fn twist<const SIZE: usize>(
    [a, b]: &[LowColumn; 2],
    re: &[f32; SIZE],
    im: &[f32; SIZE],
    column: &mut LowColumn,
) {
    for k in 0..SIZE {
        column.re[k] = re[k] * a.re[k] + im[k] * b.re[k];
        column.im[k] = re[k] * a.im[k] + im[k] * b.im[k];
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
    fn through(low_bands: usize, bands: usize) {
        let filters = Subbands::new();
        let mut after = JoinHistory::new(bands);
        let step = 0.3;
        let input: Vec<f32> = (0..3488).map(|i| (i as f32 * step).sin() * 1000.0).collect();
        let mut output = Vec::new();
        let mut columns = vec![LowColumn::ZERO; (input.len() - BEFORE) / low_bands];
        filters.split(&input, low_bands, &mut columns);
        for low in columns {
            let mut column = Column::ZERO;
            column.re[..LOW_BANDS].copy_from_slice(&low.re);
            column.im[..LOW_BANDS].copy_from_slice(&low.im);
            let mut samples = vec![0.0; bands];
            filters.join(&mut after, &column, &mut samples);
            output.extend(samples.iter().map(|sample| sample * 32768.0));
        }
        // Compare with the same tone at the rate of the output, with any delay.
        let ratio = (bands / low_bands) as f32;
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
        through(LOW_BANDS, BANDS);
        through(LOW_BANDS, LOW_BANDS);
        through(FEW_BANDS, BANDS);
    }
}
