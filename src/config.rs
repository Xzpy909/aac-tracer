//! What has to be known about a stream before its first packet can be decoded.

use crate::bits::BitReader;
use crate::channels::Layout;
use crate::error::{DecodeError, Result};

/// The sample rates that have a number in the stream.
pub(crate) const SAMPLE_RATES: [u32; 13] =
    [96000, 88200, 64000, 48000, 44100, 32000, 24000, 22050, 16000, 12000, 11025, 8000, 7350];

/// The settings of an AAC stream.
///
/// MP4 and Matroska files store them apart from the packets, under the name
/// `AudioSpecificConfig`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AudioConfig {
    pub(crate) sample_rate: u32,
    /// The number of the bands to use, which depend on the sample rate.
    pub(crate) rate_index: usize,
    /// Is not there when the packets describe the layout themselves.
    pub(crate) layout: Option<Layout>,
}

const LC: u32 = 2;
const SBR: u32 = 5;
const PARAMETRIC_STEREO: u32 = 29;

impl AudioConfig {
    /// Reads an `AudioSpecificConfig`: the `CodecPrivate` of Matroska, or the content of the
    /// `DecoderSpecificInfo` in the `esds` box of MP4.
    pub fn new(data: &[u8]) -> Result<Self> {
        let mut bits = BitReader::new(data);
        let mut object_type = read_object_type(&mut bits)?;
        let (sample_rate, rate_index) = read_sample_rate(&mut bits)?;
        let channel_configuration = bits.bits(4)? as u8;
        if object_type == SBR || object_type == PARAMETRIC_STEREO {
            // The rate that is played, and the type of the part below it.
            read_sample_rate(&mut bits)?;
            object_type = read_object_type(&mut bits)?;
        }
        if object_type != LC {
            return Err(DecodeError::Unsupported(match object_type {
                1 => "AAC Main",
                3 => "AAC SSR",
                4 => "AAC LTP",
                23 => "AAC LD",
                39 => "AAC ELD",
                42 => "USAC",
                _ => "this type of MPEG-4 audio",
            }));
        }
        if bits.flag()? {
            return Err(DecodeError::Unsupported("blocks with 960 samples"));
        }
        if bits.flag()? {
            bits.skip(14)?; // the delay of a stream this one depends on
        }
        bits.flag()?; // has nothing to say for LC
        let layout = match channel_configuration {
            0 => Some(Layout::read(&mut bits)?),
            number => Some(Layout::from_number(number)?),
        };
        Ok(AudioConfig { sample_rate, rate_index, layout })
    }

    /// The settings in the header of an ADTS packet.
    pub(crate) fn from_adts(sample_rate: u32, channel_configuration: u8) -> Result<Self> {
        let layout = match channel_configuration {
            0 => None,
            number => Some(Layout::from_number(number)?),
        };
        Ok(AudioConfig { sample_rate, rate_index: rate_index(sample_rate), layout })
    }
}

fn read_object_type(bits: &mut BitReader) -> Result<u32> {
    match bits.bits(5)? {
        31 => Ok(32 + bits.bits(6)?),
        number => Ok(number),
    }
}

/// Gives the rate and its number.
fn read_sample_rate(bits: &mut BitReader) -> Result<(u32, usize)> {
    let rate = match bits.size(4)? {
        15 => bits.bits(24)?,
        index => {
            *SAMPLE_RATES.get(index).ok_or(DecodeError::Invalid("the sample rate is not known"))?
        }
    };
    if rate == 0 {
        return Err(DecodeError::Invalid("the sample rate is 0"));
    }
    Ok((rate, rate_index(rate)))
}

/// The number of the closest rate that the format has bands for.
fn rate_index(rate: u32) -> usize {
    const LOWEST: [u32; 11] =
        [92017, 75132, 55426, 46009, 37566, 27713, 23004, 18783, 13856, 11502, 9391];
    LOWEST.iter().position(|&lowest| rate >= lowest).unwrap_or(LOWEST.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plain_and_extended() {
        let plain = AudioConfig::new(&[0x12, 0x10]).unwrap();
        assert_eq!((plain.sample_rate, plain.rate_index), (44100, 4));
        // HE-AAC with 24000 Hz below 48000 Hz: 00101 0110 0010 0011 00010 000
        let extended = AudioConfig::new(&[0x2b, 0x11, 0x88, 0x00]).unwrap();
        assert_eq!((extended.sample_rate, extended.rate_index), (24000, 6));
        assert_eq!(plain.layout, extended.layout);
    }

    #[test]
    fn known_rates_have_their_own_number() {
        for (i, &rate) in SAMPLE_RATES.iter().enumerate() {
            assert_eq!(rate_index(rate), i.min(11));
        }
    }

    #[test]
    fn cut_off() {
        assert!(AudioConfig::new(&[]).is_err());
        assert!(AudioConfig::new(&[0x12]).is_err());
    }
}
