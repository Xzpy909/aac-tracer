//! Reads the data of one channel: an `individual_channel_stream`.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::filterbank::{Sequence, Shape, BLOCK, SHORT};
use crate::shaping::Shaping;
use crate::tables::bands::Bands;
use crate::tables::huffman::{self, Codes};
use std::sync::OnceLock;

/// How the coefficients of a block are arranged. The channels of a pair can share it.
#[derive(Clone)]
pub(crate) struct Arrangement {
    pub sequence: Sequence,
    pub shape: Shape,
    /// How many bands there are data for.
    pub bands: usize,
    /// Where the bands end, in each window.
    pub ends: &'static [u16],
    /// The first window after each group. The windows of a group share their scale factors.
    pub groups: Vec<usize>,
}

/// One band of one group of windows.
#[derive(Clone, Copy)]
pub(crate) struct GroupBand {
    /// The position in lists that have an entry for each band of each group.
    pub index: usize,
    first_window: usize,
    end_window: usize,
    start: usize,
    end: usize,
}

impl GroupBand {
    /// Where the coefficients of the band are, for each window.
    pub fn ranges(self) -> impl Iterator<Item = std::ops::Range<usize>> {
        (self.first_window..self.end_window)
            .map(move |window| window * SHORT + self.start..window * SHORT + self.end)
    }
}

impl Arrangement {
    pub fn read(bits: &mut BitReader, bands: &'static Bands) -> Result<Self> {
        bits.flag()?; // reserved
        let sequence = match bits.bits(2)? {
            0 => Sequence::Long,
            1 => Sequence::Start,
            2 => Sequence::Short,
            _ => Sequence::Stop,
        };
        let shape = if bits.flag()? { Shape::Kaiser } else { Shape::Sine };
        let (count, ends, groups);
        if sequence == Sequence::Short {
            count = bits.size(4)?;
            ends = bands.short;
            let mut list = Vec::with_capacity(8);
            for window in 1..8 {
                if !bits.flag()? {
                    list.push(window);
                }
            }
            list.push(8);
            groups = list;
        } else {
            count = bits.size(6)?;
            ends = bands.long;
            groups = vec![1];
            if bits.flag()? {
                return Err(DecodeError::Unsupported("prediction from earlier blocks"));
            }
        }
        if count > ends.len() {
            return Err(DecodeError::Invalid("there are too many bands"));
        }
        Ok(Arrangement { sequence, shape, bands: count, ends, groups })
    }

    /// The bands that there are data for, in the order of the stream.
    pub fn group_bands(&self) -> impl Iterator<Item = GroupBand> + '_ {
        self.groups.iter().enumerate().flat_map(move |(group, &end_window)| {
            let first_window = if group == 0 { 0 } else { self.groups[group - 1] };
            (0..self.bands).map(move |band| GroupBand {
                index: group * self.bands + band,
                first_window,
                end_window,
                start: self.start(band),
                end: usize::from(self.ends[band]),
            })
        })
    }

    /// Where a band starts, or where the last one ends.
    pub fn start(&self, band: usize) -> usize {
        if band == 0 {
            0
        } else {
            usize::from(self.ends[band - 1])
        }
    }
}

/// How a band is stored.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Content {
    Zero,
    /// Coefficients, with one of the codebooks 1 to 11.
    Coded(u8),
    /// Only the energy is known.
    Noise,
    /// The band is a scaled copy from the left channel, maybe with the sign changed.
    Copy {
        negative: bool,
    },
}

pub(crate) struct Channel {
    pub arrangement: Arrangement,
    /// For each band of each group.
    pub contents: Vec<Content>,
    /// The scale factors. For noise it is the energy, and for copies the scale, in steps of a
    /// quarter of a power of two.
    pub factors: Vec<i32>,
    pub shaping: Option<Shaping>,
    pub spectrum: Box<[f32; BLOCK]>,
}

impl Channel {
    /// Reads a channel. `shared` is the arrangement when it was stored in front of a pair.
    pub fn read(
        bits: &mut BitReader,
        bands: &'static Bands,
        shared: Option<&Arrangement>,
    ) -> Result<Self> {
        let gain = bits.bits(8)? as i32;
        let arrangement = match shared {
            Some(shared) => shared.clone(),
            None => Arrangement::read(bits, bands)?,
        };
        let contents = read_contents(bits, &arrangement)?;
        let factors = read_factors(bits, &contents, gain)?;
        let short = arrangement.sequence == Sequence::Short;
        let mut pulses = Vec::new();
        if bits.flag()? {
            if short {
                return Err(DecodeError::Invalid("pulses in a block with short windows"));
            }
            pulses = read_pulses(bits, &arrangement)?;
        }
        let shaping = match bits.flag()? {
            true => Some(Shaping::read(bits, &arrangement, bands.filter_limits[short as usize])?),
            false => None,
        };
        if bits.flag()? {
            return Err(DecodeError::Unsupported("gain control"));
        }
        let mut numbers = read_numbers(bits, &arrangement, &contents)?;
        for (position, height) in pulses {
            let number = &mut numbers[position];
            *number += if *number > 0 { height } else { -height };
        }

        let mut spectrum = Box::new([0.0; BLOCK]);
        for band in arrangement.group_bands() {
            // Pulses may also be in bands that are zero. They have no scale factor then.
            if let Content::Coded(_) = contents[band.index] {
                let scale = quarter_power(factors[band.index] - 100);
                for range in band.ranges() {
                    for (value, &number) in spectrum[range.clone()].iter_mut().zip(&numbers[range])
                    {
                        *value = expand(number) * scale;
                    }
                }
            }
        }
        Ok(Channel { arrangement, contents, factors, shaping, spectrum })
    }
}

/// Two to the power of `exponent / 4`. Exponents that only damaged files have are limited.
pub(crate) fn quarter_power(exponent: i32) -> f32 {
    2f32.powf(exponent.clamp(-240, 240) as f32 / 4.0)
}

/// Undoes the compression of large numbers: the power of 4/3, with the sign kept.
fn expand(number: i32) -> f32 {
    static TABLE: OnceLock<Vec<f32>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        (0..8192 + 64).map(|number| f64::from(number).powf(4.0 / 3.0) as f32).collect()
    });
    let value = table[number.unsigned_abs() as usize];
    if number < 0 {
        -value
    } else {
        value
    }
}

fn read_contents(bits: &mut BitReader, arrangement: &Arrangement) -> Result<Vec<Content>> {
    let width = if arrangement.sequence == Sequence::Short { 3 } else { 5 };
    let more = (1 << width) - 1;
    let mut contents = Vec::with_capacity(arrangement.groups.len() * arrangement.bands);
    for group in 1..=arrangement.groups.len() {
        let end = group * arrangement.bands;
        while contents.len() < end {
            let content = match bits.bits(4)? {
                0 => Content::Zero,
                book @ 1..=11 => Content::Coded(book as u8),
                12 => return Err(DecodeError::Invalid("a codebook does not exist")),
                13 => Content::Noise,
                14 => Content::Copy { negative: true },
                _ => Content::Copy { negative: false },
            };
            loop {
                let part = bits.size(width)?;
                if contents.len() + part > end {
                    return Err(DecodeError::Invalid("a section has too many bands"));
                }
                contents.resize(contents.len() + part, content);
                if part != more {
                    break;
                }
            }
        }
    }
    Ok(contents)
}

fn read_factors(bits: &mut BitReader, contents: &[Content], gain: i32) -> Result<Vec<i32>> {
    let mut factor = gain;
    let mut position = 0;
    let mut energy = gain - 90;
    let mut first_noise = true;
    let change = |bits: &mut BitReader| -> Result<i32> {
        Ok(bits.symbol(&huffman::SCALE_FACTORS)? as i32 - 60)
    };
    contents
        .iter()
        .map(|content| match content {
            Content::Zero => Ok(0),
            Content::Coded(_) => {
                factor += change(bits)?;
                if !(0..=255).contains(&factor) {
                    return Err(DecodeError::Invalid("a scale factor is out of range"));
                }
                Ok(factor)
            }
            Content::Noise => {
                energy += if first_noise { bits.bits(9)? as i32 - 256 } else { change(bits)? };
                first_noise = false;
                Ok(energy)
            }
            Content::Copy { .. } => {
                position += change(bits)?;
                Ok(position)
            }
        })
        .collect()
}

/// Gives the positions and heights of numbers that are stored apart, to make the others smaller.
fn read_pulses(bits: &mut BitReader, arrangement: &Arrangement) -> Result<Vec<(usize, i32)>> {
    let count = bits.size(2)? + 1;
    let band = bits.size(6)?;
    if band > arrangement.ends.len() {
        return Err(DecodeError::Invalid("a pulse is out of range"));
    }
    let mut position = arrangement.start(band);
    let mut pulses = Vec::with_capacity(count);
    for _ in 0..count {
        position += bits.size(5)?;
        let height = bits.bits(4)? as i32;
        if position >= BLOCK {
            return Err(DecodeError::Invalid("a pulse is out of range"));
        }
        pulses.push((position, height));
    }
    Ok(pulses)
}

/// What the symbols of a codebook mean.
struct Codebook {
    codes: Codes,
    /// How many numbers one symbol stands for.
    dimension: usize,
    /// How many different values each number can have.
    values: usize,
    /// If not, the signs are stored after the symbol.
    signed: bool,
}

static CODEBOOKS: [Codebook; 11] = {
    const fn book(codes: Codes, dimension: usize, values: usize, signed: bool) -> Codebook {
        Codebook { codes, dimension, values, signed }
    }
    [
        book(huffman::SPECTRUM_1, 4, 3, true),
        book(huffman::SPECTRUM_2, 4, 3, true),
        book(huffman::SPECTRUM_3, 4, 3, false),
        book(huffman::SPECTRUM_4, 4, 3, false),
        book(huffman::SPECTRUM_5, 2, 9, true),
        book(huffman::SPECTRUM_6, 2, 9, true),
        book(huffman::SPECTRUM_7, 2, 8, false),
        book(huffman::SPECTRUM_8, 2, 8, false),
        book(huffman::SPECTRUM_9, 2, 13, false),
        book(huffman::SPECTRUM_10, 2, 13, false),
        book(huffman::SPECTRUM_11, 2, 17, false),
    ]
};

/// Reads the coefficients as they are stored, before scaling.
fn read_numbers(
    bits: &mut BitReader,
    arrangement: &Arrangement,
    contents: &[Content],
) -> Result<[i32; BLOCK]> {
    let mut numbers = [0; BLOCK];
    for band in arrangement.group_bands() {
        let Content::Coded(book) = contents[band.index] else { continue };
        let codebook = &CODEBOOKS[usize::from(book) - 1];
        for range in band.ranges() {
            for part in numbers[range].chunks_exact_mut(codebook.dimension) {
                read_symbol(bits, codebook, part)?;
                if book == 11 {
                    for number in part {
                        if number.abs() == 16 {
                            *number = number.signum() * read_large(bits)?;
                        }
                    }
                }
            }
        }
    }
    Ok(numbers)
}

fn read_symbol(bits: &mut BitReader, codebook: &Codebook, numbers: &mut [i32]) -> Result<()> {
    let mut symbol = bits.symbol(&codebook.codes)?;
    let middle = if codebook.signed { codebook.values / 2 } else { 0 };
    for number in numbers.iter_mut().rev() {
        *number = (symbol % codebook.values) as i32 - middle as i32;
        symbol /= codebook.values;
    }
    if !codebook.signed {
        for number in numbers.iter_mut().filter(|number| **number != 0) {
            if bits.flag()? {
                *number = -*number;
            }
        }
    }
    Ok(())
}

/// A number from 16 to 8191.
fn read_large(bits: &mut BitReader) -> Result<i32> {
    let mut width = 4;
    while bits.flag()? {
        width += 1;
        if width > 12 {
            return Err(DecodeError::Invalid("a coefficient is too large"));
        }
    }
    Ok(1 << width | bits.bits(width)? as i32)
}
