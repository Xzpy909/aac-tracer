//! Reads the data of one channel: an `individual_channel_stream`.

use crate::bits::{BitReader, Book};
use crate::error::{DecodeError, Result};
use crate::filterbank::{Sequence, Shape, BLOCK};
use crate::prediction::{Prediction, Profile};
use crate::shaping::Shaping;
use crate::tables::bands::Bands;
use crate::tables::huffman::{self, Codes};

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
    pub groups: [usize; 8],
    pub group_count: usize,
    pub prediction: Prediction,
}

/// One band of one group of windows.
#[derive(Clone, Copy)]
pub(crate) struct GroupBand {
    /// The position in lists that have an entry for each band of each group.
    pub index: usize,
    first_window: usize,
    end_window: usize,
    /// The size of a window.
    window: usize,
    start: usize,
    end: usize,
}

impl GroupBand {
    /// Where the band starts in its windows.
    pub fn start(&self) -> usize {
        self.start
    }

    /// Where the coefficients of the band are, for each window.
    pub fn ranges(self) -> impl Iterator<Item = std::ops::Range<usize>> {
        (self.first_window..self.end_window).map(move |number| {
            let window = number * self.window;
            window + self.start..window + self.end
        })
    }
}

impl Arrangement {
    pub fn read(bits: &mut BitReader, bands: &'static Bands, profile: Profile) -> Result<Self> {
        let (mut arrangement, predicted) = Self::read_shared(bits, bands, profile)?;
        if predicted {
            arrangement.prediction = Prediction::read(bits, profile, arrangement.bands)?;
        }
        Ok(arrangement)
    }

    /// Reads all but the prediction, and whether there is data for that.
    pub fn read_shared(
        bits: &mut BitReader,
        bands: &'static Bands,
        profile: Profile,
    ) -> Result<(Self, bool)> {
        if profile == Profile::EnhancedLowDelay {
            // There is only one kind of window.
            let (mut groups, prediction) = ([0; 8], Prediction::Missing);
            groups[0] = 1;
            let arrangement = Arrangement {
                sequence: Sequence::Long,
                shape: Shape::Sine,
                bands: bits.size(6)?,
                ends: bands.long,
                groups,
                group_count: 1,
                prediction,
            };
            arrangement.check_count()?;
            return Ok((arrangement, false));
        }
        bits.flag()?; // reserved
        let arrangement = Self::read_windows(bits, bands)?;
        if profile == Profile::LowDelay && arrangement.sequence != Sequence::Long {
            return Err(DecodeError::Invalid("AAC LD only has long windows"));
        }
        let predicted = !arrangement.is_short() && bits.flag()?;
        Ok((arrangement, predicted))
    }

    /// Reads the arrangement of a block of xHE-AAC. `last` is from the block before.
    pub fn read_usac(bits: &mut BitReader, bands: &'static Bands, last: Sequence) -> Result<Self> {
        let mut arrangement = Self::read_windows(bits, bands)?;
        // There is no number for long windows between short ones.
        let after_short = matches!(last, Sequence::Start | Sequence::Short | Sequence::StopStart);
        if arrangement.sequence == Sequence::Start && after_short {
            arrangement.sequence = Sequence::StopStart;
        }
        Ok(arrangement)
    }

    /// Reads the number of bands again. For xHE-AAC, as the channels of a pair can have different ones.
    pub fn read_count(&mut self, bits: &mut BitReader) -> Result<()> {
        self.bands = bits.size(if self.is_short() { 4 } else { 6 })?;
        self.check_count()
    }

    fn check_count(&self) -> Result<()> {
        if self.bands > self.ends.len() {
            return Err(DecodeError::Invalid("there are too many bands"));
        }
        Ok(())
    }

    fn read_windows(bits: &mut BitReader, bands: &'static Bands) -> Result<Self> {
        let sequence = match bits.bits(2)? {
            0 => Sequence::Long,
            1 => Sequence::Start,
            2 => Sequence::Short,
            _ => Sequence::Stop,
        };
        let shape = if bits.flag()? { Shape::Kaiser } else { Shape::Sine };
        let (count, ends);
        let (mut groups, mut group_count) = ([0; 8], 0);
        if sequence == Sequence::Short {
            count = bits.size(4)?;
            ends = bands.short;
            for window in 1..=8 {
                if window == 8 || !bits.flag()? {
                    groups[group_count] = window;
                    group_count += 1;
                }
            }
        } else {
            count = bits.size(6)?;
            ends = bands.long;
            (groups[0], group_count) = (1, 1);
        }
        let prediction = Prediction::Missing;
        let arrangement =
            Arrangement { sequence, shape, bands: count, ends, groups, group_count, prediction };
        arrangement.check_count()?;
        Ok(arrangement)
    }

    pub fn is_short(&self) -> bool {
        self.sequence == Sequence::Short
    }

    /// How many coefficients each window has.
    pub fn window(&self) -> usize {
        self.start(self.ends.len())
    }

    /// The bands that there are data for, in the order of the stream.
    pub fn group_bands(&self) -> impl Iterator<Item = GroupBand> + '_ {
        self.groups[..self.group_count].iter().enumerate().flat_map(move |(group, &end_window)| {
            let first_window = if group == 0 { 0 } else { self.groups[group - 1] };
            (0..self.bands).map(move |band| GroupBand {
                index: group * self.bands + band,
                first_window,
                end_window,
                window: self.window(),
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
        profile: Profile,
        shared: Option<&Arrangement>,
    ) -> Result<Self> {
        let gain = bits.bits(8)? as i32;
        let arrangement = match shared {
            Some(shared) => shared.clone(),
            None => Arrangement::read(bits, bands, profile)?,
        };
        let contents = read_contents(bits, &arrangement)?;
        let factors = read_factors(bits, &contents, gain)?;
        let short = arrangement.sequence == Sequence::Short;
        let mut pulses = Vec::new();
        if profile != Profile::EnhancedLowDelay && bits.flag()? {
            if short {
                return Err(DecodeError::Invalid("pulses in a block with short windows"));
            }
            pulses = read_pulses(bits, &arrangement)?;
        }
        const GAINS: DecodeError = DecodeError::Unsupported("gain control");
        let shaped = bits.flag()?;
        // AAC LD has the filters after this.
        if profile == Profile::LowDelay && bits.flag()? {
            return Err(GAINS);
        }
        let limit = bands.filter_limits[short as usize];
        let shaping = shaped.then(|| Shaping::read(bits, &arrangement, limit, 5)).transpose()?;
        if !matches!(profile, Profile::LowDelay | Profile::EnhancedLowDelay) && bits.flag()? {
            return Err(GAINS);
        }
        let mut spectrum = Box::new([0.0; BLOCK]);
        for band in arrangement.group_bands() {
            if let Content::Coded(book) = contents[band.index] {
                let scale = quarter_power(factors[band.index] - 100);
                for range in band.ranges() {
                    read_values(bits, book, scale, &mut spectrum[range])?;
                }
            }
        }
        for (position, height) in pulses {
            let band =
                arrangement.group_bands().find(|band| (band.start..band.end).contains(&position));
            // Pulses may also be in bands that are zero. They have no scale factor then.
            let Some(band) = band.filter(|b| matches!(contents[b.index], Content::Coded(_))) else {
                continue;
            };
            let scale = quarter_power(factors[band.index] - 100);
            let value = &mut spectrum[position];
            let number = f64::from(value.abs() / scale).powf(0.75).round() as i32 + height;
            let size = expand(number) * scale;
            *value = if *value > 0.0 { size } else { -size };
        }
        Ok(Channel { arrangement, contents, factors, shaping, spectrum })
    }
}

/// Two to the power of `exponent / 4`. Exponents that only damaged files have are limited.
pub(crate) fn quarter_power(exponent: i32) -> f32 {
    const PARTS: [f32; 4] = [1.0, 1.189_207_1, std::f32::consts::SQRT_2, 1.681_792_9];
    let exponent = exponent.clamp(-240, 240);
    let whole = f32::from_bits(((exponent >> 2) + 127) as u32 * (1 << 23));
    PARTS[(exponent & 3) as usize] * whole
}

/// Undoes the compression of large numbers: the power of 4/3.
fn expand(number: i32) -> f32 {
    f64::from(number).powf(4.0 / 3.0) as f32
}

fn read_contents(bits: &mut BitReader, arrangement: &Arrangement) -> Result<Vec<Content>> {
    let width = if arrangement.sequence == Sequence::Short { 3 } else { 5 };
    let more = (1 << width) - 1;
    let mut contents = Vec::with_capacity(arrangement.group_count * arrangement.bands);
    for group in 1..=arrangement.group_count {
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

/// Reads the difference between two scale factors.
pub(crate) fn read_change(bits: &mut BitReader) -> Result<i32> {
    static BOOK: Book = Book::new(huffman::SCALE_FACTORS);
    Ok(bits.symbol(&BOOK)? as i32 - 60)
}

fn read_factors(bits: &mut BitReader, contents: &[Content], gain: i32) -> Result<Vec<i32>> {
    let mut factor = gain;
    let mut position = 0;
    let mut energy = gain - 90;
    let mut first_noise = true;
    contents
        .iter()
        .map(|content| match content {
            Content::Zero => Ok(0),
            Content::Coded(_) => {
                factor += read_change(bits)?;
                if !(0..=255).contains(&factor) {
                    return Err(DecodeError::Invalid("a scale factor is out of range"));
                }
                Ok(factor)
            }
            Content::Noise => {
                energy += if first_noise { bits.bits(9)? as i32 - 256 } else { read_change(bits)? };
                first_noise = false;
                Ok(energy)
            }
            Content::Copy { .. } => {
                position += read_change(bits)?;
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
        if position >= arrangement.window() {
            return Err(DecodeError::Invalid("a pulse is out of range"));
        }
        pulses.push((position, height));
    }
    Ok(pulses)
}

/// What the symbols of a codebook mean.
struct Codebook {
    book: Book,
    /// The two or four numbers that a symbol stands for.
    numbers: &'static [[i8; 4]],
    /// How many signs follow a symbol.
    signs: &'static [u8],
}

/// The numbers for all symbols of a codebook, where each has one of `values` values. The last
/// number changes first. `lowest` is the smallest value.
const fn numbers<const SYMBOLS: usize>(
    dimension: usize,
    values: usize,
    lowest: i8,
) -> [[i8; 4]; SYMBOLS] {
    let mut list = [[0; 4]; SYMBOLS];
    let mut symbol = 0;
    while symbol < SYMBOLS {
        let (mut rest, mut i) = (symbol, dimension);
        while i > 0 {
            i -= 1;
            list[symbol][i] = (rest % values) as i8 + lowest;
            rest /= values;
        }
        symbol += 1;
    }
    list
}

/// How many of the numbers are not 0, for each symbol.
const fn signs<const SYMBOLS: usize>(numbers: &[[i8; 4]; SYMBOLS]) -> [u8; SYMBOLS] {
    let mut list = [0; SYMBOLS];
    let mut i = 0;
    while i < 4 * SYMBOLS {
        list[i / 4] += (numbers[i / 4][i % 4] != 0) as u8;
        i += 1;
    }
    list
}

static CODEBOOKS: [Codebook; 11] = {
    static NO_SIGNS: [u8; 81] = [0; 81];
    static FOURS: [[i8; 4]; 81] = numbers(4, 3, -1);
    static FOURS_WITH_SIGNS: [[i8; 4]; 81] = numbers(4, 3, 0);
    static FOURS_SIGNS: [u8; 81] = signs(&FOURS_WITH_SIGNS);
    static PAIRS: [[i8; 4]; 81] = numbers(2, 9, -4);
    static PAIRS_TO_7: [[i8; 4]; 64] = numbers(2, 8, 0);
    static SIGNS_TO_7: [u8; 64] = signs(&PAIRS_TO_7);
    static PAIRS_TO_12: [[i8; 4]; 169] = numbers(2, 13, 0);
    static SIGNS_TO_12: [u8; 169] = signs(&PAIRS_TO_12);
    static PAIRS_TO_16: [[i8; 4]; 289] = numbers(2, 17, 0);
    static SIGNS_TO_16: [u8; 289] = signs(&PAIRS_TO_16);

    const fn book(codes: Codes, numbers: &'static [[i8; 4]], signs: &'static [u8]) -> Codebook {
        Codebook { book: Book::new(codes), numbers, signs }
    }
    [
        book(huffman::SPECTRUM_1, &FOURS, &NO_SIGNS),
        book(huffman::SPECTRUM_2, &FOURS, &NO_SIGNS),
        book(huffman::SPECTRUM_3, &FOURS_WITH_SIGNS, &FOURS_SIGNS),
        book(huffman::SPECTRUM_4, &FOURS_WITH_SIGNS, &FOURS_SIGNS),
        book(huffman::SPECTRUM_5, &PAIRS, &NO_SIGNS),
        book(huffman::SPECTRUM_6, &PAIRS, &NO_SIGNS),
        book(huffman::SPECTRUM_7, &PAIRS_TO_7, &SIGNS_TO_7),
        book(huffman::SPECTRUM_8, &PAIRS_TO_7, &SIGNS_TO_7),
        book(huffman::SPECTRUM_9, &PAIRS_TO_12, &SIGNS_TO_12),
        book(huffman::SPECTRUM_10, &PAIRS_TO_12, &SIGNS_TO_12),
        book(huffman::SPECTRUM_11, &PAIRS_TO_16, &SIGNS_TO_16),
    ]
};

/// Reads the coefficients of a band.
fn read_values(bits: &mut BitReader, book: u8, scale: f32, values: &mut [f32]) -> Result<()> {
    let codebook = &CODEBOOKS[usize::from(book) - 1];
    match book {
        1 | 2 => read_parts::<4, true, false>(bits, codebook, scale, values),
        3 | 4 => read_parts::<4, false, false>(bits, codebook, scale, values),
        5 | 6 => read_parts::<2, true, false>(bits, codebook, scale, values),
        11 => read_parts::<2, false, true>(bits, codebook, scale, values),
        _ => read_parts::<2, false, false>(bits, codebook, scale, values),
    }
}

/// Reads coefficients in parts of `COUNT`. If the codebook is `SIGNED`, its numbers have signs, and
/// if not, they are stored apart. With `LARGE`, the highest number stands for larger ones.
fn read_parts<const COUNT: usize, const SIGNED: bool, const LARGE: bool>(
    bits: &mut BitReader,
    codebook: &Codebook,
    scale: f32,
    values: &mut [f32],
) -> Result<()> {
    /// The powers of 4/3 of the numbers from 0.
    const POWERS: [f32; 17] = [
        0.0,
        1.0,
        2.519_842_1,
        4.326_749,
        6.349_604,
        8.549_88,
        10.902_723,
        13.390_518,
        16.0,
        18.720_755,
        21.544_348,
        24.463_781,
        27.473_143,
        30.567_35,
        33.741_99,
        36.993_18,
        40.317_474,
    ];
    let scaled = POWERS.map(|power| power * scale);
    for part in values.chunks_exact_mut(COUNT) {
        let (symbol, mut signs) = if SIGNED {
            (bits.symbol(&codebook.book)?, 0)
        } else {
            bits.symbol_and_signs(&codebook.book, codebook.signs)?
        };
        let numbers = codebook.numbers[symbol];
        for (value, number) in part.iter_mut().zip(numbers) {
            let size = scaled[usize::from(number.unsigned_abs()).min(16)];
            let negative = if SIGNED { number < 0 } else { signs >> 63 == 1 };
            *value = f32::from_bits(size.to_bits() ^ u32::from(negative) << 31);
            signs <<= u32::from(number != 0);
        }
        if LARGE {
            for (value, number) in part.iter_mut().zip(numbers) {
                if number == 16 {
                    *value = (expand(read_large(bits)?) * scale).copysign(*value);
                }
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
