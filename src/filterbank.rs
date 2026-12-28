//! Turns the spectrum into sound.

use crate::tables::low_delay::{WINDOW_480, WINDOW_512};
use std::borrow::Cow;
use std::f64::consts::PI;

/// The most samples per channel in a block. AAC LD, AAC ELD and some kinds of xHE-AAC have less.
pub(crate) const BLOCK: usize = 1024;

/// How the samples that come from a block fade in and out. There are twice as many as in a block, and
/// neighbors overlap by half.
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
    /// The one of a Kaiser window. AAC LD has a shorter fade instead.
    Kaiser,
}

pub(crate) struct Filterbank {
    /// Samples per channel in a block.
    block: usize,
    /// Samples per channel in one of the eight short parts of a block.
    part: usize,
    long: Box<dyn Cosines>,
    short: Box<dyn Cosines>,
    /// The rising halves of the windows, first for sine and then for Kaiser.
    long_windows: [Vec<f32>; 2],
    short_windows: [Vec<f32>; 2],
    /// The only window of AAC ELD. It is four times as long as a block, without the silence at its
    /// start.
    slow_window: Option<&'static [f32]>,
}

/// What a channel keeps from one block to the next.
#[derive(Clone)]
pub(crate) struct Overlap {
    samples: Vec<f32>,
    shape: Shape,
    /// The results of the last blocks, or nothing if they are not needed.
    history: Vec<f32>,
    /// How far back the last prediction was.
    pub lag: usize,
    /// The last results of a transform, for one that needs another fade: from the center of the
    /// overlap on, with the opposite sign. The first half is the same in reverse.
    end: Vec<f32>,
    /// The rising window of the next block, when it is a special one.
    rise: Option<Vec<f32>>,
}

impl Overlap {
    /// The state before the first block. It keeps the results of `history` blocks for predictions.
    pub fn new(block: usize, history: usize) -> Self {
        let (samples, history) = (vec![0.0; block], vec![0.0; history * block]);
        Overlap { samples, shape: Shape::Sine, history, lag: 0, end: Vec::new(), rise: None }
    }

    /// The overlap after something else than a block. `rise` is the window of the next block, up to
    /// where it is complete.
    pub fn after(samples: Vec<f32>, rise: Vec<f32>) -> Self {
        Overlap { samples, rise: Some(rise), ..Overlap::new(0, 0) }
    }

    /// The end of the last block, for something else than a block after it. `fade` is the rising half
    /// of a window around the center of the overlap.
    pub fn with_fade(&self, fade: &[f32]) -> Vec<f32> {
        let half = self.samples.len() / 2;
        let mut samples = self.samples.clone();
        for (i, value) in self.end.iter().enumerate() {
            samples[half - 1 - i] = -value;
            samples[half + i] = -value;
        }
        let start = half - fade.len() / 2;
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
    /// For blocks with so many samples.
    pub fn new(block: usize) -> Self {
        let part = block / 8;
        Filterbank {
            block,
            part,
            long: cosine_transform(block),
            short: cosine_transform(part),
            long_windows: [sine_window(block), kaiser_window(block, 4.0)],
            short_windows: [sine_window(part), kaiser_window(part, 6.0)],
            slow_window: None,
        }
    }

    /// For AAC LD, or for AAC ELD if it is `enhanced`, with blocks of 512 or 480 samples.
    pub fn low_delay(block: usize, enhanced: bool) -> Self {
        // Three eighths of the window are silent, and the fade takes a quarter.
        let fade = sine_window(block / 4);
        let mut short_fade = vec![0.0; block * 3 / 8];
        short_fade.extend(fade);
        short_fade.resize(block, 1.0);
        let window: &'static [f32] = if block == 480 { &WINDOW_480 } else { &WINDOW_512 };
        Filterbank {
            block,
            part: 0,
            long: cosine_transform(block),
            short: cosine_transform(0),
            long_windows: [sine_window(block), short_fade],
            short_windows: Default::default(),
            slow_window: enhanced.then_some(window),
        }
    }

    /// The state of a channel before the first block. It keeps the results of `history` blocks for
    /// predictions.
    pub fn overlap(&self, history: usize) -> Overlap {
        let mut overlap = Overlap::new(self.block, history);
        if self.slow_window.is_some() {
            overlap.samples.resize(3 * self.block, 0.0);
        }
        overlap
    }

    /// Samples per channel in a block.
    pub fn block(&self) -> usize {
        self.block
    }

    /// Where the short fade is in a half that is made for the change to short windows.
    fn flat(&self) -> usize {
        (self.block - self.part) / 2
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
        if let Some(window) = self.slow_window {
            return self.run_slow(&spectrum[..self.block], window, &mut overlap.samples);
        }
        let (block, part, flat) = (self.block, self.part, self.flat());
        let spectrum = &spectrum[..block];
        let short_out = &self.short_windows[shape as usize];
        let mut samples = std::mem::take(&mut overlap.samples);
        let mut rest = vec![0.0; block];
        let special_rise = overlap.rise.take();
        overlap.end.clear();

        if sequence == Sequence::Short {
            let first = match &special_rise {
                Some(rise) => &rise[flat..flat + part],
                None => &self.short_windows[overlap.shape as usize],
            };
            let (mut cosines, mut sums) = (vec![0.0; part], vec![0.0; block + part]);
            for (i, spectrum) in spectrum.chunks_exact(part).enumerate() {
                self.short.run(spectrum, &mut cosines);
                let (rise, fall) = sums[i * part..(i + 2) * part].split_at_mut(part);
                add_rise(rise, &cosines, if i == 0 { first } else { short_out });
                add_fall(fall, &cosines, short_out);
            }
            let (now, later) = sums.split_at(block - flat);
            samples[flat..].iter_mut().zip(now).for_each(|(sample, sum)| *sample += sum);
            rest[..later.len()].copy_from_slice(later);
            overlap.end.extend(&cosines[..part / 2]);
        } else {
            let mut cosines = [0.0; BLOCK];
            let cosines = &mut cosines[..block];
            self.long.run(spectrum, cosines);
            let [rise, fall] = self.windows(sequence, overlap.shape, shape);
            add_rise(&mut samples, cosines, special_rise.as_deref().unwrap_or(&rise));
            add_fall(&mut rest, cosines, &fall);
            overlap.end.extend(&cosines[..block / 2]);
        }
        if !overlap.history.is_empty() {
            let start = overlap.history.len() - block;
            overlap.history.copy_within(block.., 0);
            // Predictions that go on for long in damaged files must not grow without end.
            const LOUDEST: f32 = 1e6;
            for (kept, sample) in overlap.history[start..].iter_mut().zip(&samples) {
                *kept = sample.clamp(-LOUDEST, LOUDEST);
            }
        }
        (overlap.samples, overlap.shape) = (rest, shape);
        samples
    }

    /// Does the same with the window of AAC ELD. `rest` has the sum of all blocks before, for three
    /// blocks from now on.
    fn run_slow(&self, spectrum: &[f32], window: &[f32], rest: &mut [f32]) -> Vec<f32> {
        let block = self.block;
        let mut cosines = [0.0; BLOCK];
        let cosines = &mut cosines[..block];
        self.long.run(spectrum, cosines);
        // The cosines go on in both directions: the same in reverse, but with the opposite sign
        // after the end. The window starts a quarter of a block before the start.
        let quarter = block / 4;
        let value = |i: usize| match i / block {
            0 => -cosines[i],
            1 => cosines[2 * block - 1 - i],
            2 => cosines[i - 2 * block],
            _ => -cosines[4 * block - 1 - i],
        };
        let mut sums = vec![0.0; 4 * block];
        sums[..3 * block].copy_from_slice(rest);
        for (i, (sum, factor)) in sums.iter_mut().zip(window).enumerate() {
            *sum +=
                factor * if i < quarter { -cosines[quarter - 1 - i] } else { value(i - quarter) };
        }
        rest.copy_from_slice(&sums[block..]);
        sums.truncate(block);
        sums
    }

    /// The windows of a block without short ones, for both halves. The second one is from back to
    /// front.
    fn windows(&self, sequence: Sequence, before: Shape, after: Shape) -> [Cow<'_, [f32]>; 2] {
        let window = |edge: bool, shape: Shape| {
            if !edge {
                return Cow::Borrowed(&self.long_windows[shape as usize][..]);
            }
            // Next to a short window, the block is silent first and then has a short fade.
            let flat = self.flat();
            let mut window = vec![1.0; self.block];
            window[..flat].fill(0.0);
            window[flat..flat + self.part].copy_from_slice(&self.short_windows[shape as usize]);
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
        let mut sound = vec![0.0; 2 * self.block];
        let known = overlap
            .history
            .iter()
            .chain(&overlap.samples)
            .skip(overlap.history.len().saturating_sub(lag));
        sound.iter_mut().zip(known).for_each(|(sample, known)| *sample = known * factor);
        self.spectrum(&mut sound, sequence, overlap.shape, shape)
    }

    /// The opposite of `run`: gives the spectrum of twice as many samples as in a block.
    fn spectrum(
        &self,
        sound: &mut [f32],
        sequence: Sequence,
        before: Shape,
        after: Shape,
    ) -> [f32; BLOCK] {
        let [rise, fall] = self.windows(sequence, before, after);
        let (first, second) = sound.split_at_mut(self.block);
        first.iter_mut().zip(&*rise).for_each(|(sample, factor)| *sample *= factor);
        second.iter_mut().zip(fall.iter().rev()).for_each(|(sample, factor)| *sample *= factor);
        // The symmetries of the cosines fold the samples to half of their number.
        let (block, half) = (self.block, self.block / 2);
        let fold = |i: usize| {
            if i < half {
                -second[half - 1 - i] - second[half + i]
            } else {
                first[i - half] - first[block + half - 1 - i]
            }
        };
        let folded: Vec<f32> = (0..block).map(fold).collect();
        let mut spectrum = [0.0; BLOCK];
        self.long.run(&folded, &mut spectrum[..block]);
        // That transform divides by the size. The format has a factor of 2 here instead.
        spectrum.map(|value| value * (2 * block) as f32)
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

/// Cosine transforms of type 4.
pub(crate) trait Cosines: Send + Sync {
    /// Transforms the input and divides it by its size.
    fn run(&self, input: &[f32], output: &mut [f32]);
}

/// The cosine transforms with so many values.
pub(crate) fn cosine_transform(size: usize) -> Box<dyn Cosines> {
    match size {
        32 => Box::new(Transform::<32, 16>::new()),
        64 => Box::new(Transform::<64, 32>::new()),
        96 => Box::new(Transform::<96, 48>::new()),
        128 => Box::new(Transform::<128, 64>::new()),
        192 => Box::new(Transform::<192, 96>::new()),
        256 => Box::new(Transform::<256, 128>::new()),
        384 => Box::new(Transform::<384, 192>::new()),
        480 => Box::new(Transform::<480, 240>::new()),
        512 => Box::new(Transform::<512, 256>::new()),
        768 => Box::new(Transform::<768, 384>::new()),
        1024 => Box::new(Transform::<1024, 512>::new()),
        _ => Box::new(Direct::new(size)),
    }
}

/// Small transforms, without any shortcuts.
struct Direct {
    /// All cosines, one list for each value of the output.
    cosines: Vec<f32>,
}

impl Direct {
    fn new(size: usize) -> Self {
        let step = PI / size as f64;
        let cosine = |n: usize, k: usize| (step * (n as f64 + 0.5) * (k as f64 + 0.5)).cos();
        let cosines = (0..size)
            .flat_map(|n| (0..size).map(move |k| (cosine(n, k) / size as f64) as f32))
            .collect();
        Direct { cosines }
    }
}

impl Cosines for Direct {
    fn run(&self, input: &[f32], output: &mut [f32]) {
        for (value, cosines) in output.iter_mut().zip(self.cosines.chunks_exact(input.len())) {
            *value = cosines.iter().zip(input).map(|(a, b)| a * b).sum();
        }
    }
}

/// A Fourier transform of three points, for four of them at once. The results are not turned yet.
#[inline(always)]
fn triangle([a, b, c]: [Points; 3]) -> [Points; 3] {
    const HEIGHT: f32 = 0.866_025_4;
    let (sum, difference) = (b.plus(c), b.minus(c));
    let middle = Points { re: a.re - sum.re * Four([0.5; 4]), im: a.im - sum.im * Four([0.5; 4]) };
    let side =
        Points { re: difference.im * Four([HEIGHT; 4]), im: difference.re * Four([HEIGHT; 4]) };
    [
        a.plus(sum),
        Points { re: middle.re + side.re, im: middle.im - side.im },
        Points { re: middle.re - side.re, im: middle.im + side.im },
    ]
}

/// A Fourier transform of five points, for four of them at once.
#[inline(always)]
fn pentagon([a, b, c, d, e]: [Points; 5]) -> [Points; 5] {
    // The cosines and sines of a fifth and of two fifths of a turn
    const COSINES: [f32; 2] = [0.309_017, -0.809_017];
    const SINES: [f32; 2] = [0.951_056_5, 0.587_785_24];
    let scale = |points: Points, factor: f32| {
        let factor = Four([factor; 4]);
        Points { re: points.re * factor, im: points.im * factor }
    };
    let (near, far) = (b.plus(e), c.plus(d));
    let (near_side, far_side) = (b.minus(e), c.minus(d));
    let middle = |x: f32, y: f32| a.plus(scale(near, x)).plus(scale(far, y));
    let side = |x: f32, y: f32| {
        let sum = scale(near_side, x).plus(scale(far_side, y));
        Points { re: sum.im, im: Four([0.0; 4]) - sum.re }
    };
    let first = (middle(COSINES[0], COSINES[1]), side(SINES[0], SINES[1]));
    let second = (middle(COSINES[1], COSINES[0]), side(SINES[1], -SINES[0]));
    [
        a.plus(near).plus(far),
        first.0.plus(first.1),
        second.0.plus(second.1),
        second.0.minus(second.1),
        first.0.minus(first.1),
    ]
}

/// Fast transforms with `SIZE` values. `HALF` is half of that.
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
            roots: (0..HALF.div_ceil(12))
                .map(|n| [1, 2, 3].map(|power| Points::from_fn(|i| root(power * (4 * n + i)))))
                .collect(),
        }
    }

    /// Does the same as [`Cosines::run`].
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
        while left % 4 == 0 {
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
        if left % 3 == 0 {
            let third = HALF / 3;
            left /= 3;
            for n in 0..left {
                let [first, second, _] = self.roots[n * stride / 4]
                    .map(|p| Points::all(Complex { re: p.re.0[0], im: p.im.0[0] }));
                for i in (0..stride).step_by(4) {
                    let parts = [0, 1, 2].map(|j| Points::load(from, n * stride + j * third + i));
                    let [a, b, c] = triangle(parts);
                    a.store(to, 3 * n * stride + i);
                    b.times(first).store(to, (3 * n + 1) * stride + i);
                    c.times(second).store(to, (3 * n + 2) * stride + i);
                }
            }
            std::mem::swap(&mut from, &mut to);
        }
        if left == 5 {
            for i in (0..HALF / 5).step_by(4) {
                let parts = [0, 1, 2, 3, 4].map(|j| Points::load(from, j * (HALF / 5) + i));
                for (j, part) in pentagon(parts).into_iter().enumerate() {
                    part.store(to, j * (HALF / 5) + i);
                }
            }
            std::mem::swap(&mut from, &mut to);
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

impl<const SIZE: usize, const HALF: usize> Cosines for Transform<SIZE, HALF> {
    fn run(&self, input: &[f32], output: &mut [f32]) {
        const WRONG: &str = "the size fits";
        self.cosines(input.try_into().expect(WRONG), output.try_into().expect(WRONG));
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

    fn check(transform: &dyn Cosines, size: usize) {
        let input = noise(size);
        let mut output = vec![0.0; size];
        transform.run(&input, &mut output);
        for (n, &value) in output.iter().enumerate() {
            let phase = PI / size as f64 * (n as f64 + 0.5);
            let parts = input.iter().enumerate();
            let sum: f64 =
                parts.map(|(k, &x)| f64::from(x) * (phase * (k as f64 + 0.5)).cos()).sum();
            assert!((sum / size as f64 - f64::from(value)).abs() < 1e-6, "{size}");
        }
    }

    #[test]
    fn transforms_follow_their_definition() {
        check(&Transform::<32, 16>::new(), 32);
        for size in [16, 24, 48, 64, 96, 128, 192, 256, 384, 480, 512, 768, 1024] {
            check(&*cosine_transform(size), size);
        }
    }

    #[test]
    fn windows_follow_their_definition() {
        let spectrum: [f32; BLOCK] = noise(BLOCK).try_into().unwrap();
        let mut overlap = Overlap::new(BLOCK, 0);
        let first =
            Filterbank::new(BLOCK).run(&spectrum, Sequence::Long, Shape::Sine, &mut overlap);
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
        check_opposite(Filterbank::new(BLOCK), 5);
        check_opposite(Filterbank::low_delay(512, false), 3);
        check_opposite(Filterbank::low_delay(480, false), 3);
    }

    /// Checks some kinds of blocks, starting with those that all formats have.
    fn check_opposite(filterbank: Filterbank, count: usize) {
        let block = filterbank.block;
        let sound = noise(count * block);
        let (sine, kaiser) = (Shape::Sine, Shape::Kaiser);
        // The shape at the start of each block, and at its end
        let blocks = [
            (Sequence::Long, sine, sine),
            (Sequence::Long, sine, kaiser),
            (Sequence::Start, kaiser, sine),
            (Sequence::Stop, sine, kaiser),
        ];
        let mut overlap = Overlap::new(block, 2);
        for (i, (sequence, before, after)) in blocks.into_iter().take(count - 1).enumerate() {
            let mut part = sound[i * block..(i + 2) * block].to_vec();
            let spectrum = filterbank.spectrum(&mut part, sequence, before, after);
            let result = filterbank.run(&spectrum, sequence, after, &mut overlap);
            if i > 0 {
                let expected = &sound[i * block..];
                assert!(result.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-5), "{i}");
            }
        }
        // The last two results are kept.
        let kept = overlap.history.iter().zip(&sound[(count - 3) * block..]);
        let first = if count == 3 { block } else { 0 };
        assert_eq!(kept.len(), 2 * block);
        assert!(kept.skip(first).all(|(a, b)| (a - b).abs() < 1e-5));
    }

    #[test]
    fn overlapping_windows_keep_the_power() {
        for window in [sine_window(BLOCK), kaiser_window(BLOCK, 4.0), kaiser_window(BLOCK / 8, 6.0)]
        {
            for (a, b) in window.iter().zip(window.iter().rev()) {
                assert!((a * a + b * b - 1.0).abs() < 1e-6);
            }
        }
    }
}
