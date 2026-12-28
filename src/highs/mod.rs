//! The high frequencies of HE-AAC.
//!
//! HE-AAC only has the low frequencies as plain AAC, with half the sample rate. The high ones are
//! copies of the low ones, and the stream has their levels.

pub(crate) mod bands;
mod data;
mod grid;
mod harmonic;
mod predicted;
pub(crate) mod sound;

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::subbands::{Column, Subbands};
use crate::usac::Tools;
use bands::{Bands, Header};
use data::{read_sides, Flavor, Previous, Side, UsacForm};
use sound::{Channel, Form, Space};

/// The high frequencies of a single channel or a pair.
pub(crate) struct Highs {
    form: Form,
    /// The rate that the bands are for.
    rate: u32,
    header: Option<(Header, Bands)>,
    /// How the levels are predicted. With 0 the stream has them.
    predicted: usize,
    previous: Vec<Previous>,
    channels: Vec<Channel>,
    /// What the current packet has. There is one for each channel, or none.
    sides: Vec<Side>,
}

impl Highs {
    /// `rate` is the one with the high frequencies. The output has 64 subbands, or 32 if it leaves the
    /// upper half away.
    pub fn new(channels: usize, rate: u32, output_bands: usize, form: Form) -> Self {
        Highs {
            form,
            rate,
            header: None,
            predicted: 0,
            previous: vec![Previous::new(); channels],
            channels: (0..channels).map(|_| Channel::new(output_bands, form)).collect(),
            sides: Vec::new(),
        }
    }

    /// Reads the data for a packet with so many channels, after the type of the extension. If the
    /// data for parametric stereo follow, gives the place where they start.
    ///
    /// Without a header there is nothing to read yet, and there are only low frequencies.
    pub fn read<'a>(
        &mut self,
        bits: &mut BitReader<'a>,
        channels: usize,
        checksum: bool,
    ) -> Result<Option<BitReader<'a>>> {
        self.clear();
        if checksum {
            bits.skip(10)?;
        }
        if bits.flag()? {
            self.change_header(Header::read(bits)?)?;
        }
        let Some((header, bands)) = &self.header else {
            return Ok(None);
        };
        let flavor = match self.form.low_delay() {
            true => Flavor::LowDelay(self.form.steps),
            false => Flavor::Plain,
        };
        let mut previous = self.previous.clone();
        self.sides = read_sides(bits, header, bands, &mut previous[..channels], flavor)?;
        self.previous = previous;

        const PARAMETRIC_STEREO: u32 = 2;
        if bits.flag()? {
            let mut size = bits.size(4)?;
            if size == 15 {
                size += bits.size(8)?;
            }
            let mut content = bits.clone();
            let complete = bits.skip(8 * size);
            if self.form.low_delay() {
                complete?;
            } else if content.bits(2)? == PARAMETRIC_STEREO {
                return Ok(Some(content));
            }
        }
        Ok(None)
    }

    /// Reads the data for a packet of xHE-AAC, with so many channels.
    pub fn read_usac(
        &mut self,
        bits: &mut BitReader,
        channels: usize,
        tools: &Tools,
        independent: bool,
    ) -> Result<()> {
        self.clear();
        let new_details = independent || bits.flag()?;
        let new_header = independent || new_details && bits.flag()?;
        let mut header = self.header.as_ref().map(|(header, _)| *header);
        let mut details =
            header.map(|header| (header.coarse, header.tuning.crossover, header.flat));
        if new_details {
            details = Some((bits.flag()?, bits.size(4)?, bits.flag()?));
            let before = self.predicted;
            self.predicted = if tools.predicted { bits.size(2)? } else { 0 };
            if self.predicted != before {
                self.channels.iter_mut().for_each(Channel::forget_gains);
            }
        }
        if new_header {
            header = Some(if bits.flag()? { tools.header } else { Header::read_short(bits)? });
        }
        let (Some(mut header), Some((coarse, crossover, flat))) = (header, details) else {
            return Err(DecodeError::Invalid("the high frequencies have no header"));
        };
        (header.coarse, header.tuning.crossover, header.flat) = (coarse, crossover, flat);
        self.change_header(header)?;
        let (header, bands) = self.header.as_ref().expect("the header was just set");
        let flavor = Flavor::Usac(UsacForm {
            independent,
            stretched: tools.stretched,
            shaped: tools.shaped,
            predicted: self.predicted,
        });
        self.sides = read_sides(bits, header, bands, &mut self.previous[..channels], flavor)?;
        Ok(())
    }

    /// Uses a header that comes from the settings of the stream, or from a packet.
    pub fn change_header(&mut self, header: Header) -> Result<()> {
        if self.header.as_ref().map(|old| old.0) != Some(header) {
            let restart = self.header.as_ref().map(|old| old.0.tuning) != Some(header.tuning);
            self.header = None;
            self.header = Some((header, Bands::new(&header, self.rate, self.form.low_bands)?));
            if restart {
                self.channels.iter_mut().for_each(Channel::restart);
            }
        }
        Ok(())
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
        self.split_low(channel, filters, samples, space);
        self.add_highs(channel, space);
    }

    /// Splits the samples of the core of a channel into the new low subbands of `space`.
    pub fn split_low(
        &mut self,
        channel: usize,
        filters: &Subbands,
        samples: &[f32],
        space: &mut Space,
    ) {
        self.channels[channel].split(filters, samples, space.new_low());
    }

    /// Makes the columns of `space` from the new low subbands there, and adds the high
    /// frequencies.
    pub fn add_highs(&mut self, channel: usize, space: &mut Space) {
        let side = match (&self.header, self.sides.get(channel)) {
            (Some((header, bands)), Some(side)) => Some((side, header, bands)),
            _ => None,
        };
        self.channels[channel].add_highs(side, space);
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

    /// How many columns a block has.
    pub fn columns(&self) -> usize {
        self.form.columns()
    }

    /// Forgets the data of the last packet.
    pub fn clear(&mut self) {
        self.sides.clear();
    }
}
