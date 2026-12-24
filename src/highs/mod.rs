//! The high frequencies of HE-AAC.
//!
//! HE-AAC only has the low frequencies as plain AAC, with half the sample rate. The high ones are
//! copies of the low ones, and the stream has their levels.

pub(crate) mod bands;
mod data;
mod grid;
pub(crate) mod sound;

use crate::bits::BitReader;
use crate::error::Result;
use crate::subbands::{Column, Subbands};
use bands::{Bands, Header};
use data::{read_sides, Previous, Side};
use sound::{Channel, Space};

/// The high frequencies of a single channel or a pair.
pub(crate) struct Highs {
    /// The rate that the bands are for.
    rate: u32,
    header: Option<(Header, Bands)>,
    previous: Vec<Previous>,
    channels: Vec<Channel>,
    /// What the current packet has. There is one for each channel, or none.
    sides: Vec<Side>,
}

impl Highs {
    /// The output has 64 subbands, or 32 if it has the same rate as the core.
    pub fn new(channels: usize, core_rate: u32, output_bands: usize) -> Self {
        Highs {
            rate: 2 * core_rate,
            header: None,
            previous: vec![Previous::new(); channels],
            channels: (0..channels).map(|_| Channel::new(output_bands)).collect(),
            sides: Vec::new(),
        }
    }

    /// Reads the data for a packet with so many channels, after the type of the extension. If the
    /// data for parametric stereo follow, gives the place where they start.
    ///
    /// Without a header there is nothing to read yet, and there are only low frequencies.
    pub fn read<'a>(
        &mut self,
        mut bits: BitReader<'a>,
        channels: usize,
        checksum: bool,
    ) -> Result<Option<BitReader<'a>>> {
        let bits = &mut bits;
        self.clear();
        if checksum {
            bits.skip(10)?;
        }
        if bits.flag()? {
            let header = Header::read(bits)?;
            if self.header.as_ref().map(|old| old.0) != Some(header) {
                let restart = self.header.as_ref().map(|old| old.0.tuning) != Some(header.tuning);
                self.header = None;
                self.header = Some((header, Bands::new(&header, self.rate)?));
                if restart {
                    self.channels.iter_mut().for_each(Channel::restart);
                }
            }
        }
        let Some((header, bands)) = &self.header else {
            return Ok(None);
        };
        let mut previous = self.previous.clone();
        self.sides = read_sides(bits, header, bands, &mut previous[..channels])?;
        self.previous = previous;

        const PARAMETRIC_STEREO: u32 = 2;
        if bits.flag()? {
            if bits.bits(4)? == 15 {
                bits.skip(8)?;
            }
            if bits.bits(2)? == PARAMETRIC_STEREO {
                return Ok(Some(bits.clone()));
            }
        }
        Ok(None)
    }

    /// Splits the samples of the core of a channel into the columns of `space`, and adds the high
    /// frequencies.
    pub fn split(
        &mut self,
        channel: usize,
        filters: &Subbands,
        samples: &[f32],
        space: &mut Space,
    ) {
        let side = match (&self.header, self.sides.get(channel)) {
            (Some((header, bands)), Some(side)) => Some((side, header, bands)),
            _ => None,
        };
        self.channels[channel].split(filters, samples, side, space);
    }

    /// Makes sound from a column.
    pub fn join(
        &mut self,
        channel: usize,
        filters: &Subbands,
        column: &Column,
        samples: &mut [f32],
    ) {
        self.channels[channel].join(filters, column, samples);
    }

    pub fn channels(&self) -> usize {
        self.channels.len()
    }

    /// Forgets the data of the last packet.
    pub fn clear(&mut self) {
        self.sides.clear();
    }
}
