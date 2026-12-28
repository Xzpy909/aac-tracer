//! Filters for the sound of a voice: they do what the mouth does with the sound of the vocal cords.

use super::lattice::read_point;
use crate::bits::BitReader;
use crate::error::Result;
use crate::tables::speech::FREQUENCIES;
use std::f64::consts::PI;

pub(super) const ORDER: usize = 16;

/// A filter as frequencies in ascending order, two for each resonance. The highest possible one is
/// 6400.
pub(super) type Frequencies = [f32; ORDER];

const HIGHEST: f32 = 6400.0;
/// The frequencies are at least this far apart.
const GAP: f32 = 50.0;

/// The filters where nothing else is known.
pub(super) fn flat() -> Frequencies {
    std::array::from_fn(|i| (i + 1) as f32 * 375.0)
}

/// Reads the filters of a packet. A packet has four parts, and the first filter is for its start.
/// The others are for the end of each part. `lengths` says how many parts each block has. Filters
/// inside of a block are not stored and stay empty. `start` is there when it is already known.
pub(super) fn read_filters(
    bits: &mut BitReader,
    lengths: &[usize],
    start: Option<&Frequencies>,
) -> Result<[Frequencies; 5]> {
    let mut filters = [[0.0; ORDER]; 5];
    filters[4] = read_absolute(bits)?;
    filters[0] = match start {
        Some(&start) => start,
        None => read_absolute_or_from(bits, &filters[4])?,
    };
    if lengths[0] < 4 {
        filters[2] = read_absolute_or_from(bits, &filters[4])?;
    }
    if lengths[0] < 2 {
        filters[1] = if !bits.flag()? {
            read_change(bits, &filters[2], Kind::Sparse)?
        } else if !bits.flag()? {
            read_absolute(bits)?
        } else {
            middle(&filters[0], &filters[2])
        };
    }
    if lengths.last() == Some(&1) {
        filters[3] = if !bits.flag()? {
            read_change(bits, &middle(&filters[2], &filters[4]), Kind::Small)?
        } else if !bits.flag()? {
            read_absolute(bits)?
        } else {
            let near = if bits.flag()? { &filters[4] } else { &filters[2] };
            read_change(bits, near, Kind::Sparse)?
        };
    }
    Ok(filters)
}

fn middle(a: &Frequencies, b: &Frequencies) -> Frequencies {
    std::array::from_fn(|i| 0.5 * (a[i] + b[i]))
}

/// What a filter is stored relative to. Each kind has its own scale, and its own code for how many
/// bits the numbers take.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Table,
    Small,
    Sparse,
    Large,
}

fn read_absolute(bits: &mut BitReader) -> Result<Frequencies> {
    let start = &FREQUENCIES[bits.size(8)?];
    read_change(bits, start, Kind::Table)
}

fn read_absolute_or_from(bits: &mut BitReader, near: &Frequencies) -> Result<Frequencies> {
    if bits.flag()? {
        read_change(bits, near, Kind::Large)
    } else {
        read_absolute(bits)
    }
}

/// Reads the difference to a filter that is known.
fn read_change(bits: &mut BitReader, near: &Frequencies, kind: Kind) -> Result<Frequencies> {
    let sizes = read_sizes(bits, kind)?;
    let changes = [read_point(bits, sizes[0])?, read_point(bits, sizes[1])?];
    let scale = match kind {
        Kind::Table => 60.0,
        Kind::Small => 65.0,
        Kind::Sparse => 64.0,
        Kind::Large => 63.0,
    } / 400.0;
    // Where the frequencies are close together, smaller changes matter.
    let distance = |i: usize| {
        let low = if i > 0 { near[i - 1] } else { 0.0 };
        near.get(i).unwrap_or(&HIGHEST) - low
    };
    let mut filter = *near;
    let mut lowest = GAP;
    for (i, (frequency, &change)) in filter.iter_mut().zip(changes.iter().flatten()).enumerate() {
        *frequency += scale * (distance(i) * distance(i + 1)).sqrt() * change as f32;
        *frequency = frequency.max(lowest);
        lowest = *frequency + GAP;
    }
    let mut highest = HIGHEST - GAP;
    for frequency in filter.iter_mut().rev() {
        *frequency = frequency.min(highest);
        highest = *frequency - GAP;
    }
    Ok(filter)
}

/// Reads the sizes of both points.
fn read_sizes(bits: &mut BitReader, kind: Kind) -> Result<[u32; 2]> {
    let mut sizes = [0; 2];
    if kind == Kind::Small {
        for size in &mut sizes {
            *size = read_size(bits)?;
        }
        return Ok(sizes);
    }
    for size in &mut sizes {
        *size = 2 + bits.bits(2)?;
    }
    for size in sizes.iter_mut().filter(|size| **size == 5) {
        let ones = read_ones(bits)?;
        *size = match (kind, ones) {
            (Kind::Sparse, 0) => 0,
            (Kind::Sparse, _) => ones + 4,
            (_, 0) => 5,
            (_, 1) => 6,
            (_, 2) => 0,
            _ => ones + 4,
        };
    }
    Ok(sizes)
}

/// Reads the size of a point without any other hint.
pub(super) fn read_size(bits: &mut BitReader) -> Result<u32> {
    let ones = read_ones(bits)?;
    Ok(if ones > 0 { ones + 1 } else { 0 })
}

fn read_ones(bits: &mut BitReader) -> Result<u32> {
    let mut count = 0;
    while bits.flag()? {
        count += 1;
    }
    Ok(count)
}

/// A filter as cosines of its frequencies. In between two filters, they change step by step.
pub(super) fn cosines(filter: &Frequencies) -> [f32; ORDER] {
    filter.map(|frequency| (f64::from(frequency) * PI / f64::from(HIGHEST)).cos() as f32)
}

/// A filter as the weights of the samples before.
#[derive(Clone)]
pub(super) struct Filter([f32; ORDER]);

impl Filter {
    pub fn new(cosines: &[f32; ORDER]) -> Self {
        // Every second cosine belongs to a polynomial with symmetric factors, and the others to one
        // with opposite factors. Only the first half of the factors is calculated.
        const HALF: usize = ORDER / 2;
        let polynomial = |first: usize| {
            let mut factors = [0.0f64; HALF + 1];
            factors[0] = 1.0;
            for i in 1..=HALF {
                let double = -2.0 * f64::from(cosines[first + 2 * (i - 1)]);
                let before = if i > 1 { factors[i - 2] } else { 0.0 };
                factors[i] = double * factors[i - 1] + 2.0 * before;
                for j in (1..i).rev() {
                    let before = if j > 1 { factors[j - 2] } else { 0.0 };
                    factors[j] += double * factors[j - 1] + before;
                }
            }
            factors
        };
        let (even, odd) = (polynomial(0), polynomial(1));
        let mut weights = [0.0; ORDER];
        for i in 0..HALF {
            let (sum, difference) = (even[i + 1] + even[i], odd[i + 1] - odd[i]);
            weights[i] = (0.5 * (sum + difference)) as f32;
            weights[ORDER - 1 - i] = (0.5 * (sum - difference)) as f32;
        }
        Filter(weights)
    }

    /// The filter with weaker resonances.
    pub fn soften(&self) -> Self {
        let mut factor = 1.0;
        Filter(self.0.map(|weight| {
            factor *= 0.92;
            weight * factor
        }))
    }

    /// What is left of a sample when the filter is undone. `samples` ends with it, and starts as
    /// many samples before as the filter needs.
    pub fn undo(&self, samples: &[f32]) -> f32 {
        let (&last, before) = samples.split_last().expect("there is a sample");
        last + self.sum(before)
    }

    /// Filters all samples after the first ones, which are the results from before.
    pub fn run(&self, samples: &mut [f32]) {
        // Filters in damaged files can make the sound louder and louder.
        const LOUDEST: f32 = 1e9;
        for i in ORDER..samples.len() {
            samples[i] = (samples[i] - self.sum(&samples[..i])).clamp(-LOUDEST, LOUDEST);
        }
    }

    fn sum(&self, before: &[f32]) -> f32 {
        let before = &before[before.len() - ORDER..];
        self.0.iter().zip(before.iter().rev()).map(|(weight, sample)| weight * sample).sum()
    }

    /// How loud the filter makes `count` parts of the spectrum.
    pub fn response(&self, count: usize) -> Vec<f32> {
        let size = |i: usize| {
            let (sin, cos) = (PI * (i as f64 + 0.5) / count as f64).sin_cos();
            let (mut re, mut im) = (0.0, 0.0);
            for &weight in self.0.iter().rev() {
                let sum = re + f64::from(weight);
                (re, im) = (sum * cos + im * sin, im * cos - sum * sin);
            }
            re += 1.0;
            (1.0 / (re.hypot(im) + 1e-7)) as f32
        };
        (0..count).map(size).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_filter_changes_nothing() {
        // The frequencies have the same distance, up to both ends.
        let even = std::array::from_fn(|i| HIGHEST * (i + 1) as f32 / (ORDER + 1) as f32);
        assert!(Filter::new(&cosines(&even)).0.iter().all(|weight| weight.abs() < 1e-5));
    }

    #[test]
    fn filter_can_be_undone() {
        let filter = Filter::new(&cosines(&FREQUENCIES[20]));
        let sound: Vec<f32> = (0..100).map(|i| (i * i % 17) as f32).collect();
        let mut filtered = sound.clone();
        filter.run(&mut filtered);
        assert_ne!(filtered, sound);
        for i in ORDER..sound.len() {
            assert!((filter.undo(&filtered[..=i]) - sound[i]).abs() < 1e-2);
        }
    }

    #[test]
    fn response_is_the_one_of_the_filter() {
        // The sound of a single impulse has the spectrum of the filter.
        let filter = Filter::new(&cosines(&FREQUENCIES[7])).soften();
        let mut sound = vec![0.0; 1000];
        sound[ORDER] = 1.0;
        filter.run(&mut sound);
        for (i, size) in filter.response(64).into_iter().enumerate() {
            let angle = PI * (i as f64 + 0.5) / 64.0;
            let (mut re, mut im) = (0.0, 0.0);
            for (n, &sample) in sound.iter().enumerate() {
                let (sin, cos) = (angle * n as f64).sin_cos();
                re += f64::from(sample) * cos;
                im += f64::from(sample) * sin;
            }
            assert!((re.hypot(im) - f64::from(size)).abs() < 1e-2 * f64::from(size));
        }
    }
}
