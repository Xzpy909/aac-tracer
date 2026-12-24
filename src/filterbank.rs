//! Turns the spectrum into sound.

use std::f64::consts::PI;

/// Samples per channel in a block.
pub(crate) const BLOCK: usize = 1024;
/// Samples per channel in one of the eight short parts of a block.
pub(crate) const SHORT: usize = BLOCK / 8;

/// How the 2048 samples that come from a block fade in and out. Neighbors overlap by half.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Sequence {
    #[default]
    Long,
    /// Goes from long to short windows.
    Start,
    /// Eight short windows.
    Short,
    /// Goes from short to long windows.
    Stop,
}

/// The shape of a fade.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Shape {
    #[default]
    Sine,
    Kaiser,
}

pub(crate) struct Filterbank {
    long: Transform,
    short: Transform,
    /// The rising halves of the windows, first for sine and then for Kaiser.
    long_windows: [Vec<f32>; 2],
    short_windows: [Vec<f32>; 2],
}

/// What a channel keeps from one block to the next.
#[derive(Clone)]
pub(crate) struct Overlap {
    samples: Vec<f32>,
    shape: Shape,
}

impl Overlap {
    pub fn new() -> Self {
        Overlap { samples: vec![0.0; BLOCK], shape: Shape::Sine }
    }
}

impl Filterbank {
    pub fn new() -> Self {
        Filterbank {
            long: Transform::new(BLOCK),
            short: Transform::new(SHORT),
            long_windows: [sine_window(BLOCK), kaiser_window(BLOCK, 4.0)],
            short_windows: [sine_window(SHORT), kaiser_window(SHORT, 6.0)],
        }
    }

    /// Gives the samples of a block. With short windows, `spectrum` has one spectrum after the
    /// other.
    pub fn run(
        &self,
        spectrum: &[f32; BLOCK],
        sequence: Sequence,
        shape: Shape,
        overlap: &mut Overlap,
    ) -> Vec<f32> {
        // Where the short fade is in a half that is made for the change to short windows
        const FLAT: usize = (BLOCK - SHORT) / 2;
        let mut samples = vec![0.0; 2 * BLOCK];
        let long_in = &self.long_windows[overlap.shape as usize];
        let long_out = &self.long_windows[shape as usize];
        let short_in = &self.short_windows[overlap.shape as usize];
        let short_out = &self.short_windows[shape as usize];

        if sequence == Sequence::Short {
            let mut part = [0.0; 2 * SHORT];
            for (i, spectrum) in spectrum.chunks_exact(SHORT).enumerate() {
                self.short.run(spectrum, &mut part);
                let (rise, fall) = part.split_at_mut(SHORT);
                fade_in(rise, if i == 0 { short_in } else { short_out });
                fade_out(fall, short_out);
                for (sum, sample) in samples[FLAT + i * SHORT..].iter_mut().zip(&part) {
                    *sum += sample;
                }
            }
        } else {
            self.long.run(spectrum, &mut samples);
            let (rise, fall) = samples.split_at_mut(BLOCK);
            if sequence == Sequence::Stop {
                rise[..FLAT].fill(0.0);
                fade_in(&mut rise[FLAT..FLAT + SHORT], short_in);
            } else {
                fade_in(rise, long_in);
            }
            if sequence == Sequence::Start {
                fade_out(&mut fall[FLAT..FLAT + SHORT], short_out);
                fall[FLAT + SHORT..].fill(0.0);
            } else {
                fade_out(fall, long_out);
            }
        }

        let rest = samples.split_off(BLOCK);
        for (sample, old) in samples.iter_mut().zip(&overlap.samples) {
            *sample += old;
        }
        *overlap = Overlap { samples: rest, shape };
        samples
    }
}

fn fade_in(samples: &mut [f32], window: &[f32]) {
    for (sample, factor) in samples.iter_mut().zip(window) {
        *sample *= factor;
    }
}

fn fade_out(samples: &mut [f32], window: &[f32]) {
    for (sample, factor) in samples.iter_mut().zip(window.iter().rev()) {
        *sample *= factor;
    }
}

fn sine_window(size: usize) -> Vec<f32> {
    (0..size).map(|i| (PI / (2 * size) as f64 * (i as f64 + 0.5)).sin() as f32).collect()
}

/// A window made from the sums of a Kaiser window.
fn kaiser_window(size: usize, alpha: f64) -> Vec<f32> {
    let kernel: Vec<f64> = (0..=size)
        .map(|i| {
            let x = 2.0 * i as f64 / size as f64 - 1.0;
            bessel(PI * alpha * (1.0 - x * x).sqrt())
        })
        .collect();
    let total: f64 = kernel.iter().sum();
    let sums = kernel[..size].iter().scan(0.0, |sum, value| {
        *sum += value;
        Some(*sum)
    });
    sums.map(|sum| (sum / total).sqrt() as f32).collect()
}

/// The modified Bessel function of the first kind with order 0.
fn bessel(x: f64) -> f64 {
    let (mut sum, mut term) = (1.0, 1.0);
    for i in 1..100 {
        term *= (x / 2.0 / f64::from(i)).powi(2);
        sum += term;
    }
    sum
}

/// The inverse modified cosine transform, from `size` values to twice as many samples.
pub(crate) struct Transform {
    size: usize,
    /// Factors around the Fourier transform. They also hold the scale.
    twist: Vec<Complex>,
    /// The roots of unity for the Fourier transform.
    roots: Vec<Complex>,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Complex {
    pub re: f32,
    pub im: f32,
}

impl Complex {
    pub fn from_angle(angle: f64, scale: f64) -> Self {
        Complex { re: (angle.cos() * scale) as f32, im: (angle.sin() * scale) as f32 }
    }

    pub fn times(self, other: Self) -> Self {
        Complex {
            re: self.re * other.re - self.im * other.im,
            im: self.re * other.im + self.im * other.re,
        }
    }
}

impl Transform {
    pub fn new(size: usize) -> Self {
        // The format wants a factor of 1 / size for the whole transform. It is applied twice.
        let scale = (1.0 / size as f64).sqrt();
        let angle = |i: usize| -PI * (8 * i + 1) as f64 / (8 * size) as f64;
        let points = size / 2;
        let root = |i: usize| -2.0 * PI * i as f64 / points as f64;
        Transform {
            size,
            twist: (0..points).map(|i| Complex::from_angle(angle(i), scale)).collect(),
            roots: (0..points / 2).map(|i| Complex::from_angle(root(i), 1.0)).collect(),
        }
    }

    fn run(&self, input: &[f32], output: &mut [f32]) {
        let size = self.size;
        let half = size / 2;
        let cosines = self.cosines(input);
        // The symmetries of the cosines give the other samples.
        for i in 0..half {
            output[i] = cosines[half + i];
            output[size - 1 - i] = -cosines[half + i];
            output[size + i] = -cosines[half - 1 - i];
            output[2 * size - 1 - i] = -cosines[half - 1 - i];
        }
    }

    /// A cosine transform of type 4, divided by its size.
    pub fn cosines(&self, input: &[f32]) -> Vec<f32> {
        let size = self.size;
        // It is made from a Fourier transform with half the size.
        let mut points: Vec<Complex> = (0..size / 2)
            .map(|i| Complex { re: input[2 * i], im: input[size - 1 - 2 * i] }.times(self.twist[i]))
            .collect();
        self.fourier(&mut points);
        let mut cosines = vec![0.0; size];
        for (i, (point, &twist)) in points.iter().zip(&self.twist).enumerate() {
            let point = point.times(twist);
            cosines[2 * i] = point.re;
            cosines[size - 1 - 2 * i] = -point.im;
        }
        cosines
    }

    /// The same with sines.
    pub fn sines(&self, input: &[f32]) -> Vec<f32> {
        let reversed: Vec<f32> = input.iter().rev().copied().collect();
        let mut sines = self.cosines(&reversed);
        sines.iter_mut().skip(1).step_by(2).for_each(|value| *value = -*value);
        sines
    }

    fn fourier(&self, points: &mut [Complex]) {
        let count = points.len();
        let shift = usize::BITS - count.trailing_zeros();
        for i in 0..count {
            let other = i.reverse_bits() >> shift;
            if i < other {
                points.swap(i, other);
            }
        }
        let mut width = 1;
        while width < count {
            let step = count / (2 * width);
            for group in points.chunks_exact_mut(2 * width) {
                let (low, high) = group.split_at_mut(width);
                for (i, (a, b)) in low.iter_mut().zip(high).enumerate() {
                    let product = b.times(self.roots[i * step]);
                    *b = Complex { re: a.re - product.re, im: a.im - product.im };
                    *a = Complex { re: a.re + product.re, im: a.im + product.im };
                }
            }
            width *= 2;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Numbers without a pattern, from -1 to 1.
    fn noise(count: usize) -> Vec<f32> {
        let mut state = 1u32;
        let mut next = || {
            state = state.wrapping_mul(69069).wrapping_add(1);
            (state as i32 as f64 / f64::from(1u32 << 31)) as f32
        };
        (0..count).map(|_| next()).collect()
    }

    #[test]
    fn transform_follows_its_definition() {
        for size in [SHORT, BLOCK] {
            let input = noise(size);
            let mut output = vec![0.0; 2 * size];
            Transform::new(size).run(&input, &mut output);
            for (n, &sample) in output.iter().enumerate().step_by(7) {
                let phase = PI / size as f64 * (n as f64 + 0.5 + size as f64 / 2.0);
                let sum: f64 = input
                    .iter()
                    .enumerate()
                    .map(|(k, &x)| f64::from(x) * (phase * (k as f64 + 0.5)).cos())
                    .sum();
                assert!((sum / size as f64 - f64::from(sample)).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn overlapping_windows_keep_the_power() {
        for window in [sine_window(BLOCK), kaiser_window(BLOCK, 4.0), kaiser_window(SHORT, 6.0)] {
            for (a, b) in window.iter().zip(window.iter().rev()) {
                assert!((a * a + b * b - 1.0).abs() < 1e-6);
            }
        }
    }
}
