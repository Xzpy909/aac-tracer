//! Splits sound into narrow bands, and puts it together again.
//!
//! The bands have complex samples. There is one for every 32 samples of the input, or for every 64
//! samples when the output has twice the rate.

use crate::filterbank::{Complex, Transform};
use crate::tables::subbands::WINDOW;
use std::f64::consts::PI;

/// Bands of the input. The output has twice as many at twice the rate.
pub(crate) const LOW_BANDS: usize = 32;
/// Bands of an output with twice the rate.
pub(crate) const BANDS: usize = 64;

/// One sample of each band.
pub(crate) type Column = [Complex; BANDS];

/// The window with its signs. They alternate, because that folds it to the size of the transform.
fn window() -> Vec<f32> {
    let value = |i: usize| WINDOW[i.min(640 - i)] * if i / 128 % 2 == 0 { 1.0 } else { -1.0 };
    (0..640).map(value).collect()
}

/// What the filters of all channels have in common.
pub(crate) struct Subbands {
    window: Vec<f32>,
    small: Transform,
    large: Transform,
    /// Moves the phase of each band of the input.
    twist: [Complex; LOW_BANDS],
    /// Moves the phase of each band of an output with the same rate.
    late: [Complex; LOW_BANDS],
}

impl Subbands {
    pub fn new() -> Self {
        let turn = |samples: f64, scale: f64| {
            std::array::from_fn(|k| {
                Complex::from_angle(-PI / 32.0 * samples * (k as f64 + 0.5), scale)
            })
        };
        Subbands {
            window: window(),
            small: Transform::new(LOW_BANDS),
            large: Transform::new(BANDS),
            // The factor of 2 is part of the format, and 32 undoes the scale of the transform.
            twist: turn(0.75, 2.0 * 32.0),
            late: turn(0.25, 1.0),
        }
    }

    /// Splits the next 32 samples into bands. The upper half of the bands stays empty.
    ///
    /// `history` has the 288 samples before them.
    pub fn split(&self, history: &mut Vec<f32>, samples: &[f32]) -> Column {
        history.extend_from_slice(samples);
        let mut folded = [0.0; 64];
        for (i, (sample, window)) in
            history.iter().rev().zip(self.window.iter().step_by(2)).enumerate()
        {
            folded[i % 64] += sample * window;
        }
        history.drain(..LOW_BANDS);

        let (low, high) = folded.split_at(32);
        let parts = [low, high].map(|half| (self.small.cosines(half), self.small.sines(half)));
        let [(low_re, low_im), (high_re, high_im)] = parts;
        let mut column = [Complex::default(); BANDS];
        for k in 0..LOW_BANDS {
            // The second half is a quarter of a turn ahead, or behind in every other band.
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            let sum =
                Complex { re: low_re[k] - sign * high_im[k], im: low_im[k] + sign * high_re[k] };
            column[k] = sum.times(self.twist[k]);
        }
        column
    }

    /// Makes 64 samples from a sample of each band, or 32 when only the lower half is used.
    ///
    /// `history` has the last 1280 values of the filter, or 640. The newest are first.
    pub fn join(&self, history: &mut Vec<f32>, column: &Column, samples: &mut [f32]) {
        let bands = samples.len();
        let transform = if bands == BANDS { &self.large } else { &self.small };
        let mut values = column[..bands].to_vec();
        if bands == LOW_BANDS {
            // With half the samples, the filter is a quarter of a sample early.
            values.iter_mut().zip(&self.late).for_each(|(value, turn)| *value = value.times(*turn));
        }
        let re: Vec<f32> = values.iter().map(|value| value.re).collect();
        let im: Vec<f32> = values.iter().map(|value| value.im).collect();
        let (cosines, sines) = (transform.cosines(&re), transform.sines(&im));
        history.truncate(18 * bands);
        // The transform divides by the number of bands, but the format always by 64.
        let scale = bands as f32 / BANDS as f32;
        let newest = (0..bands)
            .map(|n| (sines[n] - cosines[n]) * scale)
            .chain((0..bands).rev().map(|n| (cosines[n] + sines[n]) * scale));
        history.splice(..0, newest);

        let step = BANDS / bands;
        for (k, sample) in samples.iter_mut().enumerate() {
            *sample = 0.0;
            for n in 0..5 {
                let (first, second) = (k + 2 * n * bands, k + (2 * n + 1) * bands);
                *sample += history[k + 4 * n * bands] * self.window[first * step];
                *sample += history[k + (4 * n + 3) * bands] * self.window[second * step];
            }
        }
    }
}

/// The state of [`Subbands::split`] before the first sample.
pub(crate) fn split_history() -> Vec<f32> {
    vec![0.0; 288]
}

/// The state of [`Subbands::join`] before the first sample, for so many bands.
pub(crate) fn join_history(bands: usize) -> Vec<f32> {
    vec![0.0; 20 * bands]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tone goes through both filters.
    fn through(bands: usize) {
        let filters = Subbands::new();
        let (mut before, mut after) = (split_history(), join_history(bands));
        let step = 0.3;
        let input: Vec<f32> = (0..3200).map(|i| (i as f32 * step).sin() * 1000.0).collect();
        let mut output = Vec::new();
        for samples in input.chunks_exact(LOW_BANDS) {
            let column = filters.split(&mut before, samples);
            let mut samples = vec![0.0; bands];
            filters.join(&mut after, &column, &mut samples);
            output.extend(samples);
        }
        // Compare with the same tone at the rate of the output, with any delay.
        let ratio = (bands / LOW_BANDS) as f32;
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
        assert!((level - 1000.0).abs() < 2.0 && worst < 1.0, "level {level}, error {worst}");
    }

    #[test]
    fn split_and_join_keep_the_sound() {
        through(BANDS);
        through(LOW_BANDS);
    }
}
