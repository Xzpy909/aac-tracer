//! What has to be known about a stream before its first packet can be decoded.

use crate::bits::BitReader;
use crate::channels::{ElementKind, Layout};
use crate::error::{DecodeError, Result};
use crate::filterbank::BLOCK;
use crate::highs::bands::Header;
use crate::prediction::Profile;
use crate::usac::UsacConfig;

/// The sample rates that have a number in the stream.
pub(crate) const SAMPLE_RATES: [u32; 13] =
    [96000, 88200, 64000, 48000, 44100, 32000, 24000, 22050, 16000, 12000, 11025, 8000, 7350];

/// The settings of an AAC stream.
///
/// MP4 and Matroska files store them apart from the packets, under the name
/// `AudioSpecificConfig`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AudioConfig {
    pub(crate) profile: Profile,
    /// Samples per channel in a packet, without what high frequencies add.
    pub(crate) block: usize,
    pub(crate) sample_rate: u32,
    /// The number of the bands to use, which depend on the sample rate.
    pub(crate) rate_index: usize,
    /// Is not there when the packets describe the layout themselves.
    pub(crate) layout: Option<Layout>,
    pub(crate) highs: HighsConfig,
    /// Is there for xHE-AAC. It has everything again, with more details.
    pub(crate) usac: Option<UsacConfig>,
}

/// What the settings say about the high frequencies of HE-AAC.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum HighsConfig {
    /// Nothing. The packets may have them anyway.
    Unknown,
    Missing,
    Present {
        /// Whether the output has twice the sample rate of the core.
        doubled: bool,
        /// Whether there is parametric stereo. If not, the packets may have it anyway.
        stereo: bool,
    },
    /// The ones of AAC ELD.
    LowDelay {
        doubled: bool,
        /// Whether there is a checksum in front of the data.
        checksum: bool,
        /// For each element that is not only for low frequencies.
        headers: Vec<Header>,
    },
}

const MAIN: u32 = 1;
const LC: u32 = 2;
const LTP: u32 = 4;
const SBR: u32 = 5;
const LOW_DELAY: u32 = 23;
const PARAMETRIC_STEREO: u32 = 29;
const ENHANCED_LOW_DELAY: u32 = 39;
const USAC: u32 = 42;

impl AudioConfig {
    /// Reads an `AudioSpecificConfig`: the `CodecPrivate` of Matroska, or the content of the
    /// `DecoderSpecificInfo` in the `esds` box of MP4.
    pub fn new(data: &[u8]) -> Result<Self> {
        let mut bits = BitReader::new(data);
        let mut object_type = read_object_type(&mut bits)?;
        let (sample_rate, rate_index) = read_sample_rate(&mut bits)?;
        let channel_configuration = bits.bits(4)? as u8;
        let mut highs = HighsConfig::Unknown;
        if object_type == SBR || object_type == PARAMETRIC_STEREO {
            // The rate that is played, and the type of the part below it.
            let (output_rate, _) = read_sample_rate(&mut bits)?;
            highs = HighsConfig::Present {
                doubled: output_rate != sample_rate,
                stereo: object_type == PARAMETRIC_STEREO,
            };
            object_type = read_object_type(&mut bits)?;
        }
        if object_type == USAC {
            // These settings have everything again.
            let usac = UsacConfig::read(&mut bits)?;
            return Ok(AudioConfig {
                profile: Profile::LowComplexity,
                block: usac.block,
                sample_rate: usac.core_rate,
                rate_index: self::rate_index(usac.core_rate),
                layout: Some(usac.layout.clone()),
                highs: HighsConfig::Missing,
                usac: Some(usac),
            });
        }
        let unsupported = match object_type {
            MAIN | LC | LTP | LOW_DELAY | ENHANCED_LOW_DELAY => None,
            3 => Some("AAC SSR"),
            _ => Some("this type of MPEG-4 audio"),
        };
        if let Some(what) = unsupported {
            return Err(DecodeError::Unsupported(what));
        }
        let profile = profile(object_type, rate_index);
        if matches!(profile, Profile::LowDelay | Profile::EnhancedLowDelay) {
            let (block, layout, highs) = read_low_delay(&mut bits, profile, channel_configuration)?;
            return Ok(AudioConfig {
                profile,
                block,
                sample_rate,
                rate_index,
                layout: Some(layout),
                highs,
                usac: None,
            });
        }
        if bits.flag()? {
            return Err(DecodeError::Unsupported("blocks with 960 samples"));
        }
        if bits.flag()? {
            bits.skip(14)?; // the delay of a stream this one depends on
        }
        bits.flag()?; // has nothing to say for these types
        let layout = match channel_configuration {
            0 => Some(Layout::read(&mut bits)?),
            number => Some(Layout::from_number(number)?),
        };
        if highs == HighsConfig::Unknown {
            // Old decoders do not look at what follows, so nothing here is an error.
            highs = read_extension(&mut bits, sample_rate).unwrap_or(HighsConfig::Unknown);
        }
        Ok(AudioConfig {
            profile,
            block: BLOCK,
            sample_rate,
            rate_index,
            layout,
            highs,
            usac: None,
        })
    }

    /// The settings in the header of an ADTS packet.
    pub(crate) fn from_adts(
        object_type: u8,
        sample_rate: u32,
        channel_configuration: u8,
    ) -> Result<Self> {
        let layout = match channel_configuration {
            0 => None,
            number => Some(Layout::from_number(number)?),
        };
        let rate_index = rate_index(sample_rate);
        Ok(AudioConfig {
            profile: profile(u32::from(object_type), rate_index),
            block: BLOCK,
            sample_rate,
            rate_index,
            layout,
            highs: HighsConfig::Unknown,
            usac: None,
        })
    }
}

fn profile(object_type: u32, rate_index: usize) -> Profile {
    match object_type {
        MAIN => Profile::main(rate_index),
        LTP => Profile::LongTerm,
        LOW_DELAY => Profile::LowDelay,
        ENHANCED_LOW_DELAY => Profile::EnhancedLowDelay,
        _ => Profile::LowComplexity,
    }
}

/// Reads the settings of AAC LD or AAC ELD: the size of the blocks, the layout and the
/// high frequencies.
fn read_low_delay(
    bits: &mut BitReader,
    profile: Profile,
    channel_configuration: u8,
) -> Result<(usize, Layout, HighsConfig)> {
    let block = if bits.flag()? { 480 } else { 512 };
    let enhanced = profile == Profile::EnhancedLowDelay;
    let layout;
    let mut highs = HighsConfig::Missing;
    let more = if enhanced {
        layout = Layout::from_number(channel_configuration)?;
        true
    } else {
        if bits.flag()? {
            bits.skip(14)?; // the delay of a stream this one depends on
        }
        let more = bits.flag()?;
        layout = match channel_configuration {
            0 => Layout::read(bits)?,
            number => Layout::from_number(number)?,
        };
        more
    };
    if more && bits.bits(3)? != 0 {
        return Err(DecodeError::Unsupported("protection against errors"));
    }
    if enhanced {
        if bits.flag()? {
            let (doubled, checksum) = (bits.flag()?, bits.flag()?);
            let elements = layout.elements.iter();
            let elements = elements.filter(|element| element.kind != ElementKind::LowFrequency);
            let headers = elements.map(|_| Header::read(bits)).collect::<Result<_>>()?;
            highs = HighsConfig::LowDelay { doubled, checksum, headers };
        }
        // Everything that follows can be left out. It is about more channels.
        while bits.bits(4)? != 0 {
            let mut size = bits.size(4)?;
            if size == 15 {
                size += bits.size(8)?;
                if size == 15 + 255 {
                    size += bits.size(16)?;
                }
            }
            bits.skip(8 * size)?;
        }
    } else if more {
        bits.flag()?; // reserved
    }
    if bits.bits(2)? > 1 {
        return Err(DecodeError::Unsupported("protection against errors"));
    }
    Ok((block, layout, highs))
}

/// Reads what HE-AAC adds after the settings of plain AAC.
fn read_extension(bits: &mut BitReader, sample_rate: u32) -> Result<HighsConfig> {
    if bits.bits(11)? != 0x2b7 || read_object_type(bits)? != SBR {
        return Ok(HighsConfig::Unknown);
    }
    if !bits.flag()? {
        return Ok(HighsConfig::Missing);
    }
    let (output_rate, _) = read_sample_rate(bits)?;
    let stereo = bits.bits(11).is_ok_and(|mark| mark == 0x548) && bits.flag()?;
    Ok(HighsConfig::Present { doubled: output_rate != sample_rate, stereo })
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
pub(crate) fn rate_index(rate: u32) -> usize {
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
        assert_eq!(plain.highs, HighsConfig::Unknown);
        let present = HighsConfig::Present { doubled: true, stereo: false };
        assert_eq!(extended.highs, present);
        // The same, but with 24000 Hz first and the rest after it: 00010 0110 0010 000,
        // 01010110111 00101 1 0011
        let compatible = AudioConfig::new(&[0x13, 0x10, 0x56, 0xe5, 0x98]).unwrap();
        assert_eq!((compatible.sample_rate, compatible.highs), (24000, present));
        // And with a mark for parametric stereo: 10101001000 1
        let stereo = AudioConfig::new(&[0x13, 0x08, 0x56, 0xe5, 0x9d, 0x48, 0x80]).unwrap();
        assert_eq!(stereo.highs, HighsConfig::Present { doubled: true, stereo: true });
    }

    #[test]
    fn object_types() {
        let profile = |data| AudioConfig::new(data).map(|config| config.profile);
        assert_eq!(profile(&[0x0a, 0x10]), Ok(Profile::Main { bands: 40 }));
        assert_eq!(profile(&[0x12, 0x10]), Ok(Profile::LowComplexity));
        assert_eq!(profile(&[0x1a, 0x10]), Err(DecodeError::Unsupported("AAC SSR")));
        assert_eq!(profile(&[0x22, 0x10]), Ok(Profile::LongTerm));
        assert_eq!(profile(&[0xba, 0x10, 0x00]), Ok(Profile::LowDelay));
        assert_eq!(profile(&[0xf8, 0xe8, 0x40, 0x00]), Ok(Profile::EnhancedLowDelay));
    }

    #[test]
    fn enhanced_low_delay() {
        // Type 39, 24000 Hz, 6 channels, 480 samples, 000, high frequencies with twice the rate and
        // a checksum, three headers of 16 bits, one extension with two bytes, and the end:
        // 11111 000111 0110 0110 1 000 1 11, 3 times 0 0001 0010 011 00 00, 0011 0010 and 16 bits,
        // 0000 00
        let data = [0xf8, 0xec, 0xd1, 0xc2, 0x4c, 0x02, 0x4c, 0x02, 0x4c, 0x0c, 0xbf, 0xff, 0xc0];
        let config = AudioConfig::new(&data).unwrap();
        assert_eq!((config.sample_rate, config.block), (24000, 480));
        let HighsConfig::LowDelay { doubled, checksum, headers } = config.highs else { panic!() };
        assert!(doubled && checksum && headers.len() == 3 && headers[0] == headers[2]);
        // The same without the high frequencies
        let config = AudioConfig::new(&[0xf8, 0xec, 0xd0, 0x00]).unwrap();
        assert_eq!(config.highs, HighsConfig::Missing);
        // And with protection against errors
        let protected = DecodeError::Unsupported("protection against errors");
        assert_eq!(AudioConfig::new(&[0xf8, 0xec, 0xd8, 0x00]), Err(protected));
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
