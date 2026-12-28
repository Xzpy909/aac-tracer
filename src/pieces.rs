//! Divides the lowest subbands further, because the ear hears low frequencies in more detail. Both
//! forms of stereo from one channel need this.

use crate::filterbank::{Complex, Values};
use crate::highs::sound::{COLUMNS, EXTRA};
use crate::subbands::{Column, BANDS};
use std::f64::consts::PI;

/// Subbands that are divided further.
pub(crate) const DIVIDED: usize = 3;
/// How many pieces that gives.
pub(crate) const PIECES: usize = 10;
/// Samples before the current one that this needs. It needs as many after it.
const REACH: usize = EXTRA;
/// The number of pieces and subbands together. The pieces are first.
pub(crate) const ALL: usize = PIECES + BANDS - DIVIDED;

/// The first half of the filters that divide subbands, with the middle.
const EIGHT: [f64; 7] = [
    0.00746082949812,
    0.02270420949825,
    0.04546865930473,
    0.07266113929591,
    0.09885108575264,
    0.11793710567217,
    0.125,
];
const TWO: [f64; 7] = [0.0, 0.01899487526049, 0.0, -0.07293139167538, 0.0, 0.30596630545168, 0.5];

/// One sample of each piece and of each subband above them.
pub(crate) type Sample = Values<ALL>;
/// The samples of the lowest subbands for a block, with those before and after it. A block can have up
/// to twice as many as usual.
pub(crate) type Lowest = [Values<{ REACH + 2 * (COLUMNS + EXTRA) }>; DIVIDED];

pub(crate) struct Divider {
    /// The last samples of the lowest subbands.
    before: [Values<REACH>; DIVIDED],
    /// The factors of each filter, for each sample.
    eight: [Values<8>; 2 * REACH + 1],
    two: [f32; 2 * REACH + 1],
}

impl Divider {
    pub fn new() -> Self {
        let mirrored = |half: &[f64; 7], n: usize| half[n.min(2 * REACH - n)];
        let eight = std::array::from_fn(|n| {
            let mut factors = Values::ZERO;
            for k in 0..8 {
                let angle = -2.0 * PI / 8.0 * (k as f64 + 0.5) * (n as f64 - REACH as f64);
                factors.set(k, Complex::from_angle(angle, mirrored(&EIGHT, n)));
            }
            factors
        });
        Divider {
            before: [Values::ZERO; DIVIDED],
            eight,
            two: std::array::from_fn(|n| mirrored(&TWO, n) as f32),
        }
    }

    /// Collects the samples of the lowest subbands. `columns` has `count` of them for a block,
    /// and then those after it.
    pub fn collect(&mut self, columns: &[Column], count: usize) -> Lowest {
        let mut lowest = [Values::ZERO; DIVIDED];
        for (k, (lowest, before)) in lowest.iter_mut().zip(&mut self.before).enumerate() {
            lowest.re[..REACH].copy_from_slice(&before.re);
            lowest.im[..REACH].copy_from_slice(&before.im);
            for (i, column) in columns.iter().enumerate() {
                lowest.set(REACH + i, column.get(k));
            }
            before.re.copy_from_slice(&lowest.re[count..count + REACH]);
            before.im.copy_from_slice(&lowest.im[count..count + REACH]);
        }
        lowest
    }

    /// Divides the lowest subbands of column number `i` of a block. The others stay as they are.
    pub fn divide(&self, lowest: &Lowest, i: usize, column: &Column) -> Sample {
        let mut all = Sample::ZERO;
        self.divide_lowest(lowest, i, &mut all);
        all.re[PIECES..].copy_from_slice(&column.re[DIVIDED..]);
        all.im[PIECES..].copy_from_slice(&column.im[DIVIDED..]);
        all
    }

    /// The current sample is `REACH` after `start`.
    fn divide_lowest<const COUNT: usize>(
        &self,
        lowest: &[Values<COUNT>; DIVIDED],
        start: usize,
        pieces: &mut Sample,
    ) {
        let range = start..start + 2 * REACH + 1;
        let samples = |band: usize| {
            lowest[band].re[range.clone()].iter().zip(&lowest[band].im[range.clone()])
        };
        let mut eight = Values::<8>::ZERO;
        for (factors, (&re, &im)) in self.eight.iter().zip(samples(0)) {
            for k in 0..8 {
                eight.re[k] += re * factors.re[k] - im * factors.im[k];
                eight.im[k] += re * factors.im[k] + im * factors.re[k];
            }
        }
        // Two of the filters let through what others leave out.
        for (k, piece) in [0, 1, 2, 3, 3, 2, 4, 5].into_iter().enumerate() {
            pieces.re[piece] += eight.re[k];
            pieces.im[piece] += eight.im[k];
        }
        for (band, values) in lowest.iter().enumerate().skip(1) {
            let mut sum = Complex::default();
            for ((re, im), factor) in samples(band).zip(&self.two) {
                sum.re += re * factor;
                sum.im += im * factor;
            }
            let middle = values.get(start + REACH);
            pieces.set(4 + 2 * band, sum);
            let rest = Complex { re: middle.re - sum.re, im: middle.im - sum.im };
            pieces.set(5 + 2 * band, rest);
        }
    }
}

/// Puts the pieces together again.
pub(crate) fn join(all: &Sample) -> Column {
    let mut column = Column::ZERO;
    for k in 0..PIECES {
        column.re[subband(k)] += all.re[k];
        column.im[subband(k)] += all.im[k];
    }
    column.re[DIVIDED..].copy_from_slice(&all.re[PIECES..]);
    column.im[DIVIDED..].copy_from_slice(&all.im[PIECES..]);
    column
}

/// The subband that a piece or subband is in.
pub(crate) fn subband(k: usize) -> usize {
    match k {
        0..=5 => 0,
        6..=7 => 1,
        8..=9 => 2,
        _ => k - PIECES + DIVIDED,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pieces_add_up() {
        let divider = Divider::new();
        let mut samples = [Values::<{ 2 * REACH + 1 }>::ZERO; DIVIDED];
        samples.iter_mut().for_each(|band| band.set(REACH, Complex { re: 1.0, im: 2.0 }));
        let mut pieces = Values::ZERO;
        divider.divide_lowest(&samples, 0, &mut pieces);
        for band in 0..DIVIDED {
            let sum: f32 = (0..PIECES).filter(|&k| subband(k) == band).map(|k| pieces.im[k]).sum();
            assert!((sum - 2.0).abs() < 1e-6);
        }
    }
}
