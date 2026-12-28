//! Reads the data of one channel: an `fd_channel_stream`.

use super::numbers::Sizes;
use super::speech::{Correction, Speech, Tools};
use crate::bits::BitReader;
use crate::channel::{quarter_power, read_change, Arrangement, GroupBand};
use crate::error::{DecodeError, Result};
use crate::filterbank::{Filterbank, Overlap, Sequence, Shape, BLOCK};
use crate::shaping::Shaping;
use crate::tables::bands::Bands;

pub(crate) struct Channel {
    pub arrangement: Arrangement,
    pub shaping: Option<Shaping>,
    pub spectrum: Box<[f32; BLOCK]>,
    /// For the border with speech before the block
    correction: Option<Correction>,
}

/// What a channel keeps from one block to the next.
pub(crate) struct State {
    sizes: Sizes,
    noise: u32,
    /// The form of the last block.
    pub sequence: Sequence,
    overlap: Overlap,
    /// Is there after the first block with speech.
    speech: Option<Box<Speech>>,
    /// Whether the last block had speech.
    speaks: bool,
}

impl State {
    pub fn new(side: usize, block: usize) -> Self {
        State {
            sizes: Sizes::new(),
            // The format gives these numbers, so all decoders make the same noise.
            noise: [0x3039, 0x10932][side],
            sequence: Sequence::Long,
            overlap: Overlap::new(block, false),
            speech: None,
            speaks: false,
        }
    }

    /// The shape at the end of the last block.
    pub fn shape(&self) -> Shape {
        self.overlap.shape()
    }

    /// Reads a block with speech and gives its samples.
    pub fn read_speech(
        &mut self,
        bits: &mut BitReader,
        tools: &Tools,
        independent: bool,
        rate: u32,
    ) -> Result<Vec<f32>> {
        let speech = match &mut self.speech {
            Some(speech) => speech,
            None => self.speech.insert(Box::new(Speech::new(rate, tools.parts)?)),
        };
        if !self.speaks {
            let short = self.sequence == Sequence::Short;
            speech.enter(&self.overlap.with_fade(tools.fade(short)), short);
        }
        self.speaks = true;
        // The block after it goes on as after short windows.
        self.sequence = Sequence::Short;
        speech.decode(bits, tools, independent, &mut self.sizes, &mut self.noise)
    }

    /// Gives the samples of a block with music.
    pub fn sound(&mut self, filterbank: &Filterbank, tools: &Tools, channel: &Channel) -> Vec<f32> {
        let Arrangement { sequence, shape, .. } = channel.arrangement;
        let short = sequence == Sequence::Short;
        let mut speech = self.speech.as_mut().filter(|_| self.speaks);
        self.speaks = false;
        if let Some(speech) = &speech {
            self.overlap = speech.leave(tools, short, channel.correction.as_ref());
        }
        let mut samples = filterbank.run(&channel.spectrum, sequence, shape, &mut self.overlap);
        if let Some(speech) = &mut speech {
            speech.finish(short, &mut samples);
        }
        samples
    }
}

/// Where the filters for noise shaping of a channel are.
pub(crate) enum ShapingData {
    Missing,
    /// They were in front of the pair.
    Known(Shaping),
    Following,
}

/// Reads the filters for noise shaping.
pub(crate) fn read_shaping(
    bits: &mut BitReader,
    arrangement: &Arrangement,
    bands: &Bands,
) -> Result<Shaping> {
    // For low sample rates they can go higher than in plain AAC.
    let limit = match bands.filter_limits[usize::from(arrangement.is_short())] {
        limit if bands.short.len() < 15 => limit,
        _ => arrangement.ends.len(),
    };
    Shaping::read(bits, arrangement, limit, 4)
}

impl Channel {
    /// Reads a channel. `shared` is the arrangement when it was stored in front of a pair.
    pub fn read(
        bits: &mut BitReader,
        bands: &'static Bands,
        with_noise: bool,
        independent: bool,
        shared: Option<Arrangement>,
        shaping: ShapingData,
        state: &mut State,
    ) -> Result<Self> {
        let gain = bits.bits(8)? as i32;
        let (mut noise_level, mut noise_offset) = (0, 0);
        if with_noise {
            noise_level = bits.bits(3)?;
            noise_offset = bits.bits(5)? as i32 - 16;
        }
        let arrangement = match shared {
            Some(shared) => shared,
            None => Arrangement::read_usac(bits, bands, state.sequence)?,
        };
        let mut factor = gain;
        let mut factors = Vec::with_capacity(arrangement.group_count * arrangement.bands);
        for i in 0..arrangement.group_count * arrangement.bands {
            if i > 0 {
                factor += read_change(bits)?;
            }
            if !(0..=255).contains(&factor) {
                return Err(DecodeError::Invalid("a scale factor is out of range"));
            }
            factors.push(factor);
        }
        let shaping = match shaping {
            ShapingData::Missing => None,
            ShapingData::Known(shaping) => Some(shaping),
            ShapingData::Following => Some(read_shaping(bits, &arrangement, bands)?),
        };

        if independent || bits.flag()? {
            state.sizes.restart();
        }
        let window = arrangement.window();
        let block = if arrangement.is_short() { 8 * window } else { window };
        let mut numbers = [0; BLOCK];
        for numbers in numbers[..block].chunks_exact_mut(window) {
            state.sizes.read(bits, arrangement.start(arrangement.bands), numbers)?;
        }
        let correction = match bits.flag()? {
            true => Some(Correction::read(
                bits,
                if arrangement.is_short() { window / 2 } else { window / 8 },
            )?),
            false => None,
        };

        let mut spectrum = Box::new([0.0; BLOCK]);
        for band in arrangement.group_bands() {
            let empty = band.ranges().all(|range| numbers[range].iter().all(|&n| n == 0));
            let mut factor = factors[band.index];
            if empty {
                factor += noise_offset;
            }
            let scale = quarter_power(factor - 100);
            for range in band.ranges() {
                for (value, &number) in spectrum[range.clone()].iter_mut().zip(&numbers[range]) {
                    *value = expand(number) * scale;
                }
            }
            if with_noise && has_noise(&arrangement, &band) {
                // A level of 0 is silent, but the random numbers still go on.
                let level = match noise_level {
                    0 => 0.0,
                    _ => ((noise_level as f32 - 14.0) / 3.0).exp2() * scale,
                };
                for value in band.ranges().flatten() {
                    if numbers[value] == 0 {
                        state.noise = state.noise.wrapping_mul(69069).wrapping_add(5);
                        let negative = state.noise & 0x10000 != 0;
                        spectrum[value] = if negative { -level } else { level };
                    }
                }
            }
        }
        state.sequence = arrangement.sequence;
        Ok(Channel { arrangement, shaping, spectrum, correction })
    }
}

/// The lowest bands never get noise.
fn has_noise(arrangement: &Arrangement, band: &GroupBand) -> bool {
    band.start() >= arrangement.window() * 5 / 32
}

/// Undoes the compression of large numbers: the power of 4/3.
fn expand(number: i16) -> f32 {
    const POWERS: [f32; 8] =
        [0.0, 1.0, 2.519_842_1, 4.326_749, 6.349_604, 8.549_88, 10.902_723, 13.390_518];
    let size = match POWERS.get(usize::from(number.unsigned_abs())) {
        Some(&power) => power,
        None => {
            let size = f64::from(number.unsigned_abs());
            (size * size.cbrt()) as f32
        }
    };
    size.copysign(f32::from(number))
}
