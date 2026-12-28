//! Reads the data of a packet.

use super::filter::{read_filters, read_size, Frequencies};
use super::lattice::read_point;
use super::pulses::{read_pulses, STEP};
use super::Parts;
use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::usac::numbers::Sizes;

/// The data of a packet for one channel.
pub(super) struct Packet {
    /// Whether the noise between low harmonics is removed.
    pub with_bass: bool,
    /// The filter at the start, when music was before it
    pub start: Option<Frequencies>,
    /// For the border with music before the packet
    pub correction: Option<Correction>,
    pub blocks: Vec<Block>,
}

/// One or several parts that are coded together.
pub(super) struct Block {
    /// How many parts there are.
    pub parts: usize,
    /// The filter at the end.
    pub filter: Frequencies,
    /// For the border before the block.
    pub correction: Option<Vec<f32>>,
    pub data: Data,
}

pub(super) enum Data {
    /// The second number is how loud the sound is, in decibels.
    Pulses(Vec<Step>, f32),
    Spectrum(Spectrum),
}

/// The data of a step in a part with pulses.
pub(super) struct Step {
    pub pitch: Pitch,
    /// Whether the repeated sound keeps its high frequencies.
    pub bright: bool,
    pub pulses: [f32; STEP],
    /// Which gains it has.
    pub gains: usize,
}

pub(super) struct Spectrum {
    /// How loud the noise is in places without numbers.
    pub noise: f32,
    /// How loud the spectrum is, without its shape.
    pub level: f32,
    pub numbers: Vec<i16>,
}

/// How many samples there are between two repetitions.
#[derive(Clone, Copy)]
pub(super) struct Pitch {
    pub samples: usize,
    pub quarters: usize,
}

impl Pitch {
    /// The number of samples without a fraction.
    pub fn rounded(self) -> usize {
        self.samples + usize::from(self.quarters > 2)
    }
}

/// What makes up for the missing overlap at the border between music and pulses.
pub(crate) struct Correction {
    pub(super) gain: f32,
    /// A spectrum with as many values as half of the fade has.
    pub(super) numbers: Vec<f32>,
}

impl Correction {
    pub fn read(bits: &mut BitReader, count: usize) -> Result<Self> {
        let gain = 10f32.powf(bits.bits(7)? as f32 / 28.0);
        Ok(Correction { gain, numbers: read_numbers(bits, count)? })
    }
}

fn read_numbers(bits: &mut BitReader, count: usize) -> Result<Vec<f32>> {
    let mut numbers = Vec::with_capacity(count);
    while numbers.len() < count {
        let size = read_size(bits)?;
        numbers.extend(read_point(bits, size)?.map(|number| number as f32));
    }
    Ok(numbers)
}

impl Packet {
    /// `after_pulses` says how the packet before ends.
    pub fn read(
        bits: &mut BitReader,
        independent: bool,
        parts: Parts,
        range: PitchRange,
        after_pulses: bool,
        before: &Frequencies,
        sizes: &mut Sizes,
    ) -> Result<Self> {
        let pulse_mode = bits.size(3)?;
        let mode = bits.bits(5)?;
        // How many parts the blocks have, and which ones have a spectrum
        let (lengths, spectra): (&[usize], u32) = match mode {
            0..=15 => (&[1, 1, 1, 1], mode),
            16..=19 => (&[2, 1, 1], (mode & 3) << 1 | 1),
            20..=23 => (&[1, 1, 2], mode & 3 | 4),
            24 => (&[2, 2], 3),
            25 => (&[4], 1),
            _ => return Err(DecodeError::Invalid("a speech packet has no known form")),
        };
        let with_bass = bits.flag()?;
        let after_speech = bits.flag()?;
        let with_correction = bits.flag()?;

        let mut data = Vec::with_capacity(lengths.len());
        let mut after_pulses = after_pulses;
        let mut first_spectrum = true;
        for (i, &count) in lengths.iter().enumerate() {
            let pulses = spectra >> i & 1 == 0;
            let stored =
                if i == 0 { after_speech && with_correction } else { pulses != after_pulses };
            let correction =
                if stored { Some(read_numbers(bits, parts.half_fade())?) } else { None };
            let block = if pulses {
                read_steps(bits, parts.steps(), pulse_mode, range)?
            } else {
                let first = std::mem::take(&mut first_spectrum);
                read_spectrum(bits, count * parts.size, first, independent, sizes)?
            };
            data.push((count, correction, block));
            after_pulses = pulses;
        }

        let filters = read_filters(bits, lengths, (after_speech).then_some(before))?;
        let correction = if !after_speech && with_correction {
            let count = if bits.flag()? { parts.half_fade() / 2 } else { parts.half_fade() };
            Some(Correction::read(bits, count)?)
        } else {
            None
        };
        let mut end = 0;
        let blocks = data.into_iter().map(|(parts, correction, data)| {
            end += parts;
            Block { parts, filter: filters[end], correction, data }
        });
        let blocks = blocks.collect();
        let start = (!after_speech).then_some(filters[0]);
        Ok(Packet { with_bass, start, correction, blocks })
    }
}

fn read_steps(bits: &mut BitReader, count: usize, mode: usize, range: PitchRange) -> Result<Data> {
    let level = bits.bits(2)? as f32 * 12.0 + 18.0;
    let mut steps: Vec<Step> = Vec::with_capacity(count);
    for i in 0..count {
        // Most steps have a pitch that is close to the one of another step. Only the first one does
        // not, and the third one if there are four.
        let other = if count == 3 { 0 } else { i / 2 * 2 };
        let pitch = match steps.get(other) {
            Some(before) => range.read_near(bits, before.pitch)?,
            None => range.read(bits)?,
        };
        steps.push(Step {
            pitch,
            bright: bits.flag()?,
            pulses: read_pulses(bits, mode)?,
            gains: bits.size(7)?,
        });
    }
    Ok(Data::Pulses(steps, level))
}

fn read_spectrum(
    bits: &mut BitReader,
    count: usize,
    first: bool,
    independent: bool,
    sizes: &mut Sizes,
) -> Result<Data> {
    let noise = 0.0625 * (8 - bits.bits(3)?) as f32;
    let level = 10f32.powf(bits.bits(7)? as f32 / 28.0);
    if first && (independent || bits.flag()?) {
        sizes.restart();
    }
    let mut numbers = vec![0; count];
    sizes.read(bits, count, &mut numbers)?;
    Ok(Data::Spectrum(Spectrum { noise, level, numbers }))
}

/// The shortest and longest pitch, which depend on the sample rate.
#[derive(Clone, Copy)]
pub(super) struct PitchRange {
    first: usize,
    /// Until here it has quarters of samples.
    fine: usize,
    pub last: usize,
}

impl PitchRange {
    pub fn new(rate: u32) -> Result<Self> {
        if !(6000..=24000).contains(&rate) {
            return Err(DecodeError::Unsupported("speech in xHE-AAC with this sample rate"));
        }
        let first = (rate as usize * 34 + 6400) / 12800;
        Ok(PitchRange { first, fine: 162 - first, last: 27 + 6 * first })
    }

    /// Reads a pitch without another one before.
    fn read(self, bits: &mut BitReader) -> Result<Pitch> {
        /// Until here it has halves of samples.
        const HALVES: usize = 160;
        let number = bits.size(9)?;
        let quarters = 4 * (self.fine - self.first);
        let halves = 2 * (HALVES - self.fine);
        Ok(if number < quarters {
            Pitch { samples: self.first + number / 4, quarters: number % 4 }
        } else if number < quarters + halves {
            let number = number - quarters;
            Pitch { samples: self.fine + number / 2, quarters: number % 2 * 2 }
        } else {
            Pitch { samples: HALVES + number - quarters - halves, quarters: 0 }
        })
    }

    /// Reads a pitch that is close to the one before.
    fn read_near(self, bits: &mut BitReader, before: Pitch) -> Result<Pitch> {
        let first = before.samples.saturating_sub(8).max(self.first).min(self.last - 15);
        let number = bits.size(6)?;
        Ok(Pitch { samples: first + number / 4, quarters: number % 4 })
    }
}
