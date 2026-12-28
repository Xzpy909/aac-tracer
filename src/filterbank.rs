//! Turns the spectrum into sound.

use std::borrow::Cow;
use std::f64::consts::PI;

/// Samples per channel in a block.
pub(crate) const BLOCK: usize = 1024;
/// Samples per channel in one of the eight short parts of a block.
pub(crate) const SHORT: usize = BLOCK / 8;
/// Where the short fade is in a half that is made for the change to short windows.
const FLAT: usize = (BLOCK - SHORT) / 2;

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
    /// A long window between short ones. Only xHE-AAC has it.
    StopStart,
}

/// The shape of a fade.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Shape {
    #[default]
    Sine,
    Kaiser,
}

pub(crate) struct Filterbank {
    long: Transform<BLOCK, { BLOCK / 2 }>,
    short: Transform<SHORT, { SHORT / 2 }>,
    /// The rising halves of the windows, first for sine and then for Kaiser.
    long_windows: [Vec<f32>; 2],
    short_windows: [Vec<f32>; 2],
}

/// What a channel keeps from one block to the next.
#[derive(Clone)]
pub(crate) struct Overlap {
    samples: Vec<f32>,
    shape: Shape,
    /// The results of the last two blocks, or nothing if they are not needed.
    history: Vec<f32>,
    /// The last results of a transform, for one that needs another fade: from the center of the
    /// overlap on, with the opposite sign. The first half is the same in reverse.
    end: Vec<f32>,
    /// The rising window of the next block, when it is a special one.
    rise: Option<Vec<f32>>,
}

impl Overlap {
    /// The state before the first block. With `history` it can predict.
    pub fn new(history: bool) -> Self {
        let history = vec![0.0; if history { 2 * BLOCK } else { 0 }];
        let samples = vec![0.0; BLOCK];
        Overlap { samples, shape: Shape::Sine, history, end: Vec::new(), rise: None }
    }

    /// The overlap after something else than a block. `rise` is the window of the next block, up to
    /// where it is complete.
    pub fn after(samples: Vec<f32>, rise: Vec<f32>) -> Self {
        Overlap { samples, rise: Some(rise), ..Overlap::new(false) }
    }

    /// The end of the last block, for something else than a block after it. `fade` is the rising half
    /// of a window around the center of the overlap.
    pub fn with_fade(&self, fade: &[f32]) -> Vec<f32> {
        const HALF: usize = BLOCK / 2;
        let mut samples = self.samples.clone();
        for (i, value) in self.end.iter().enumerate() {
            samples[HALF - 1 - i] = -value;
            samples[HALF + i] = -value;
        }
        let start = HALF - fade.len() / 2;
        for (sample, factor) in samples[start..].iter_mut().zip(fade.iter().rev()) {
            *sample *= factor;
        }
        samples[start + fade.len()..].fill(0.0);
        samples
    }

    /// The shape at the end of the last block.
    pub fn shape(&self) -> Shape {
        self.shape
    }
}

impl Filterbank {
    pub fn new() -> Self {
        Filterbank {
            long: Transform::new(),
            short: Transform::new(),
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
        let short_out = &self.short_windows[shape as usize];
        let mut samples = std::mem::take(&mut overlap.samples);
        let mut rest = vec![0.0; BLOCK];
        let special_rise = overlap.rise.take();
        overlap.end.clear();

        if sequence == Sequence::Short {
            let first = match &special_rise {
                Some(rise) => &rise[FLAT..FLAT + SHORT],
                None => &self.short_windows[overlap.shape as usize],
            };
            let (mut cosines, mut sums) = ([0.0; SHORT], [0.0; BLOCK + SHORT]);
            for (i, spectrum) in spectrum.chunks_exact(SHORT).enumerate() {
                self.short.cosines(spectrum.try_into().unwrap(), &mut cosines);
                let (rise, fall) = sums[i * SHORT..(i + 2) * SHORT].split_at_mut(SHORT);
                add_rise(rise, &cosines, if i == 0 { first } else { short_out });
                add_fall(fall, &cosines, short_out);
            }
            let (now, later) = sums.split_at(BLOCK - FLAT);
            samples[FLAT..].iter_mut().zip(now).for_each(|(sample, sum)| *sample += sum);
            rest[..later.len()].copy_from_slice(later);
            overlap.end.extend(&cosines[..SHORT / 2]);
        } else {
            let mut cosines = [0.0; BLOCK];
            self.long.cosines(spectrum, &mut cosines);
            let [rise, fall] = self.windows(sequence, overlap.shape, shape);
            add_rise(&mut samples, &cosines, special_rise.as_deref().unwrap_or(&rise));
            add_fall(&mut rest, &cosines, &fall);
            overlap.end.extend(&cosines[..BLOCK / 2]);
        }
        if !overlap.history.is_empty() {
            overlap.history.copy_within(BLOCK.., 0);
            // Predictions that go on for long in damaged files must not grow without end.
            const LOUDEST: f32 = 1e6;
            for (kept, sample) in overlap.history[BLOCK..].iter_mut().zip(&samples) {
                *kept = sample.clamp(-LOUDEST, LOUDEST);
            }
        }
        (overlap.samples, overlap.shape) = (rest, shape);
        samples
    }

    /// The windows of a block without short ones, for both halves. The second one is from back to
    /// front.
    fn windows(&self, sequence: Sequence, before: Shape, after: Shape) -> [Cow<'_, [f32]>; 2] {
        let window = |edge: bool, shape: Shape| {
            if !edge {
                return Cow::Borrowed(&self.long_windows[shape as usize][..]);
            }
            // Next to a short window, the block is silent first and then has a short fade.
            let mut window = vec![1.0; BLOCK];
            window[..FLAT].fill(0.0);
            window[FLAT..FLAT + SHORT].copy_from_slice(&self.short_windows[shape as usize]);
            Cow::Owned(window)
        };
        let both = sequence == Sequence::StopStart;
        [
            window(both || sequence == Sequence::Stop, before),
            window(both || sequence == Sequence::Start, after),
        ]
    }

    /// Predicts the spectrum of the next block from the sound `lag` samples before it. The block has
    /// no short windows.
    pub fn predict(
        &self,
        lag: usize,
        factor: f32,
        sequence: Sequence,
        shape: Shape,
        overlap: &Overlap,
    ) -> [f32; BLOCK] {
        // The start of the next block is known in part. After that there is silence.
        let mut sound = vec![0.0; 2 * BLOCK];
        let known = overlap.history.iter().chain(&overlap.samples).skip(2 * BLOCK - lag);
        sound.iter_mut().zip(known).for_each(|(sample, known)| *sample = known * factor);
        self.spectrum(&mut sound, sequence, overlap.shape, shape)
    }

    /// The opposite of `run`: gives the spectrum of 2048 samples.
    fn spectrum(
        &self,
        sound: &mut [f32],
        sequence: Sequence,
        before: Shape,
        after: Shape,
    ) -> [f32; BLOCK] {
        let [rise, fall] = self.windows(sequence, before, after);
        let (first, second) = sound.split_at_mut(BLOCK);
        first.iter_mut().zip(&*rise).for_each(|(sample, factor)| *sample *= factor);
        second.iter_mut().zip(fall.iter().rev()).for_each(|(sample, factor)| *sample *= factor);
        // The symmetries of the cosines fold the samples to half of their number.
        const HALF: usize = BLOCK / 2;
        let folded = std::array::from_fn(|i| {
            if i < HALF {
                -second[HALF - 1 - i] - second[HALF + i]
            } else {
                first[i - HALF] - first[BLOCK + HALF - 1 - i]
            }
        });
        let mut spectrum = [0.0; BLOCK];
        self.long.cosines(&folded, &mut spectrum);
        // That transform divides by the size. The format has a factor of 2 here instead.
        spectrum.map(|value| value * (2 * BLOCK) as f32)
    }
}

// The cosine transform gives half of the samples. The others follow from its symmetries.

/// Adds the first half of the samples of a window, which gets louder.
fn add_rise(samples: &mut [f32], cosines: &[f32], window: &[f32]) {
    let half = cosines.len() / 2;
    let (low, high) = samples.split_at_mut(half);
    let (low_window, high_window) = window.split_at(half);
    for ((sample, value), factor) in low.iter_mut().zip(&cosines[half..]).zip(low_window) {
        *sample += value * factor;
    }
    let values = cosines[half..].iter().rev();
    for ((sample, value), factor) in high.iter_mut().zip(values).zip(high_window) {
        *sample -= value * factor;
    }
}

/// Adds the second half, which gets quieter.
fn add_fall(samples: &mut [f32], cosines: &[f32], window: &[f32]) {
    let half = cosines.len() / 2;
    let (low, high) = samples.split_at_mut(half);
    let (low_window, high_window) = window.split_at(half);
    let values = cosines[..half].iter().rev();
    for ((sample, value), factor) in low.iter_mut().zip(values).zip(high_window.iter().rev()) {
        *sample -= value * factor;
    }
    for ((sample, value), factor) in
        high.iter_mut().zip(&cosines[..half]).zip(low_window.iter().rev())
    {
        *sample -= value * factor;
    }
}

pub(crate) fn sine_window(size: usize) -> Vec<f32> {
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

/// Complex numbers, with the real and imaginary parts apart so that several are calculated at once.
#[derive(Clone, Copy)]
pub(crate) struct Values<const COUNT: usize> {
    pub re: [f32; COUNT],
    pub im: [f32; COUNT],
}

impl<const COUNT: usize> Values<COUNT> {
    pub const ZERO: Self = Values { re: [0.0; COUNT], im: [0.0; COUNT] };

    pub fn get(&self, i: usize) -> Complex {
        Complex { re: self.re[i], im: self.im[i] }
    }

    pub fn set(&mut self, i: usize, value: Complex) {
        (self.re[i], self.im[i]) = (value.re, value.im);
    }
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
}

/// Four numbers that are calculated at once.
#[derive(Clone, Copy)]
struct Four([f32; 4]);

impl Four {
    #[inline(always)]
    fn load(list: &[f32], position: usize) -> Self {
        let list = &list[position..position + 4];
        Four([list[0], list[1], list[2], list[3]])
    }

    #[inline(always)]
    fn store(self, list: &mut [f32], position: usize) {
        list[position..position + 4].copy_from_slice(&self.0);
    }
}

macro_rules! operator {
    ($trait:ident, $name:ident, $sign:tt) => {
        impl std::ops::$trait for Four {
            type Output = Four;

            #[inline(always)]
            fn $name(self, other: Four) -> Four {
                let (a, b) = (self.0, other.0);
                Four([a[0] $sign b[0], a[1] $sign b[1], a[2] $sign b[2], a[3] $sign b[3]])
            }
        }
    };
}
operator!(Add, add, +);
operator!(Sub, sub, -);
operator!(Mul, mul, *);

/// Four complex numbers.
#[derive(Clone, Copy)]
struct Points {
    re: Four,
    im: Four,
}

impl Points {
    /// Four times the same number.
    fn all(value: Complex) -> Self {
        Points { re: Four([value.re; 4]), im: Four([value.im; 4]) }
    }

    fn from_fn(value: impl Fn(usize) -> Complex) -> Self {
        let values = [0, 1, 2, 3].map(value);
        Points { re: Four(values.map(|value| value.re)), im: Four(values.map(|value| value.im)) }
    }

    #[inline(always)]
    fn load<const COUNT: usize>(values: &Values<COUNT>, position: usize) -> Self {
        Points { re: Four::load(&values.re, position), im: Four::load(&values.im, position) }
    }

    #[inline(always)]
    fn store<const COUNT: usize>(self, values: &mut Values<COUNT>, position: usize) {
        self.re.store(&mut values.re, position);
        self.im.store(&mut values.im, position);
    }

    #[inline(always)]
    fn plus(self, other: Self) -> Self {
        Points { re: self.re + other.re, im: self.im + other.im }
    }

    #[inline(always)]
    fn minus(self, other: Self) -> Self {
        Points { re: self.re - other.re, im: self.im - other.im }
    }

    #[inline(always)]
    fn times(self, other: Self) -> Self {
        Points {
            re: self.re * other.re - self.im * other.im,
            im: self.re * other.im + self.im * other.re,
        }
    }
}

/// A Fourier transform of four points, for four of them at once. The results are not turned yet.
#[inline(always)]
fn butterfly([a, b, c, d]: [Points; 4]) -> [Points; 4] {
    let (sum, difference) = (a.plus(c), a.minus(c));
    let (other_sum, other) = (b.plus(d), b.minus(d));
    [
        sum.plus(other_sum),
        Points { re: difference.re + other.im, im: difference.im - other.re },
        sum.minus(other_sum),
        Points { re: difference.re - other.im, im: difference.im + other.re },
    ]
}

/// Cosine transforms of type 4 with `SIZE` values. `HALF` is half of that.
pub(crate) struct Transform<const SIZE: usize, const HALF: usize> {
    /// Factors around the Fourier transform. They also hold the scale.
    twist: Vec<Points>,
    /// For the steps of the Fourier transform: roots of unity, with their squares and cubes.
    roots: Vec<[Points; 3]>,
}

impl<const SIZE: usize, const HALF: usize> Transform<SIZE, HALF> {
    pub fn new() -> Self {
        // The format wants a factor of 1 / size for the whole transform. It is applied twice.
        let scale = (1.0 / SIZE as f64).sqrt();
        let twist =
            |i: usize| Complex::from_angle(-PI * (8 * i + 1) as f64 / (8 * SIZE) as f64, scale);
        let root = |i: usize| Complex::from_angle(-2.0 * PI * i as f64 / HALF as f64, 1.0);
        Transform {
            twist: (0..HALF / 4).map(|n| Points::from_fn(|i| twist(4 * n + i))).collect(),
            roots: (0..HALF / 16)
                .map(|n| [1, 2, 3].map(|power| Points::from_fn(|i| root(power * (4 * n + i)))))
                .collect(),
        }
    }

    /// A cosine transform, divided by its size.
    pub fn cosines(&self, input: &[f32; SIZE], output: &mut [f32; SIZE]) {
        // It is made from a Fourier transform with half the size.
        let (mut points, mut other) = (Values::<HALF>::ZERO, Values::<HALF>::ZERO);
        for (n, &twist) in self.twist.iter().enumerate().take(HALF / 4) {
            let (low, high) = (&input[8 * n..8 * n + 8], &input[SIZE - 8 - 8 * n..SIZE - 8 * n]);
            let value = Points {
                re: Four([low[0], low[2], low[4], low[6]]),
                im: Four([high[7], high[5], high[3], high[1]]),
            };
            value.times(twist).store(&mut points, 4 * n);
        }
        let points = self.fourier(&mut points, &mut other);
        for (n, &twist) in self.twist.iter().enumerate().take(HALF / 4) {
            let Points { re: Four(re), im: Four(im) } = Points::load(points, 4 * n).times(twist);
            let low = &mut output[8 * n..8 * n + 8];
            (low[0], low[2], low[4], low[6]) = (re[0], re[1], re[2], re[3]);
            let high = &mut output[SIZE - 8 - 8 * n..SIZE - 8 * n];
            (high[7], high[5], high[3], high[1]) = (-im[0], -im[1], -im[2], -im[3]);
        }
    }

    /// Each step goes from one of the lists to the other, which puts the results in order. Gives
    /// the list with the results.
    fn fourier<'a>(
        &self,
        mut from: &'a mut Values<HALF>,
        mut to: &'a mut Values<HALF>,
    ) -> &'a Values<HALF> {
        let quarter = HALF / 4;
        for (n, roots) in self.roots.iter().enumerate().take(HALF / 16) {
            let parts = [0, 1, 2, 3].map(|i| Points::load(from, i * quarter + 4 * n));
            let [a, b, c, d] = butterfly(parts);
            let parts = [a, b.times(roots[0]), c.times(roots[1]), d.times(roots[2])];
            // The four results of each point go next to each other.
            for i in 0..4 {
                let re = Four(parts.map(|part| part.re.0[i]));
                let im = Four(parts.map(|part| part.im.0[i]));
                Points { re, im }.store(to, 16 * n + 4 * i);
            }
        }
        std::mem::swap(&mut from, &mut to);

        let (mut left, mut stride) = (quarter, 4);
        while left >= 4 {
            for n in 0..left / 4 {
                let roots = self.roots[n * stride / 4]
                    .map(|p| Points::all(Complex { re: p.re.0[0], im: p.im.0[0] }));
                for i in (0..stride).step_by(4) {
                    let parts =
                        [0, 1, 2, 3].map(|j| Points::load(from, n * stride + j * quarter + i));
                    let mut parts = butterfly(parts);
                    if n > 0 {
                        for (part, root) in parts[1..].iter_mut().zip(roots) {
                            *part = part.times(root);
                        }
                    }
                    for (j, part) in parts.into_iter().enumerate() {
                        part.store(to, (4 * n + j) * stride + i);
                    }
                }
            }
            std::mem::swap(&mut from, &mut to);
            (left, stride) = (left / 4, 4 * stride);
        }
        if left == 2 {
            for i in (0..HALF / 2).step_by(4) {
                let (a, b) = (Points::load(from, i), Points::load(from, HALF / 2 + i));
                a.plus(b).store(to, i);
                a.minus(b).store(to, HALF / 2 + i);
            }
            std::mem::swap(&mut from, &mut to);
        }
        from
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

    fn check<const SIZE: usize, const HALF: usize>() {
        let input = noise(SIZE);
        let mut output = [0.0; SIZE];
        Transform::<SIZE, HALF>::new().cosines(input[..].try_into().unwrap(), &mut output);
        for (n, &value) in output.iter().enumerate() {
            let phase = PI / SIZE as f64 * (n as f64 + 0.5);
            let parts = input.iter().enumerate();
            let sum: f64 =
                parts.map(|(k, &x)| f64::from(x) * (phase * (k as f64 + 0.5)).cos()).sum();
            assert!((sum / SIZE as f64 - f64::from(value)).abs() < 1e-6);
        }
    }

    #[test]
    fn transforms_follow_their_definition() {
        check::<32, 16>();
        check::<64, 32>();
        check::<128, 64>();
        check::<256, 128>();
        check::<512, 256>();
        check::<1024, 512>();
    }

    #[test]
    fn windows_follow_their_definition() {
        let spectrum: [f32; BLOCK] = noise(BLOCK).try_into().unwrap();
        let mut overlap = Overlap::new(false);
        let first = Filterbank::new().run(&spectrum, Sequence::Long, Shape::Sine, &mut overlap);
        for (n, &sample) in first.iter().chain(&overlap.samples).enumerate().step_by(7) {
            let time = n as f64 + 0.5;
            let phase = PI / BLOCK as f64 * (time + BLOCK as f64 / 2.0);
            let parts = spectrum.iter().enumerate();
            let sum: f64 =
                parts.map(|(k, &x)| f64::from(x) * (phase * (k as f64 + 0.5)).cos()).sum();
            let window = (PI / (2 * BLOCK) as f64 * time).sin();
            assert!((sum / BLOCK as f64 * window - f64::from(sample)).abs() < 1e-6);
        }
    }

    #[test]
    fn spectrum_is_the_opposite() {
        let filterbank = Filterbank::new();
        let sound = noise(5 * BLOCK);
        let (sine, kaiser) = (Shape::Sine, Shape::Kaiser);
        // The shape at the start of each block, and at its end
        let blocks = [
            (Sequence::Long, sine, sine),
            (Sequence::Long, sine, kaiser),
            (Sequence::Start, kaiser, sine),
            (Sequence::Stop, sine, kaiser),
        ];
        let mut overlap = Overlap::new(true);
        for (i, (sequence, before, after)) in blocks.into_iter().enumerate() {
            let mut part = sound[i * BLOCK..(i + 2) * BLOCK].to_vec();
            let spectrum = filterbank.spectrum(&mut part, sequence, before, after);
            let result = filterbank.run(&spectrum, sequence, after, &mut overlap);
            if i > 0 {
                let expected = &sound[i * BLOCK..];
                assert!(result.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-5), "{i}");
            }
        }
        // The last two results are kept.
        let kept = overlap.history.iter().zip(&sound[2 * BLOCK..]);
        assert!(
            kept.clone().count() == 2 * BLOCK
                && kept.into_iter().all(|(a, b)| (a - b).abs() < 1e-5)
        );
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
