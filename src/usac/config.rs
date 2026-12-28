//! The settings of an xHE-AAC stream, a `UsacConfig`.

use super::surround::Settings as Surround;
use crate::bits::BitReader;
use crate::channels::{Element, ElementKind, Layout, Speaker};
use crate::config::SAMPLE_RATES;
use crate::error::{DecodeError, Result};
use crate::highs::bands::Header;
use crate::highs::sound::Form;
use crate::subbands::BANDS;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct UsacConfig {
    /// The rate below the high frequencies.
    pub core_rate: u32,
    /// The rate of the output.
    pub rate: u32,
    /// Samples per channel in a packet, below the high frequencies.
    pub block: usize,
    /// How many of the 64 subbands of the output the core has. All of them if there are no high
    /// frequencies.
    pub core_bands: usize,
    pub layout: Layout,
    /// The parts of every packet, in their order.
    pub parts: Vec<Part>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Part {
    /// The channels of an element of the layout.
    Channels {
        kind: ElementKind,
        /// Whether noise takes the place of coefficients that are 0.
        noise: bool,
        highs: Option<Tools>,
        /// How a pair is made from one channel, if it is.
        surround: Option<Surround>,
    },
    /// Data that are not a part of the sound.
    Extension {
        /// Whether they have the packets before, for a start in the middle of a stream.
        earlier: bool,
        /// In bytes.
        usual_size: usize,
        /// Whether the data can go on in the next packet.
        divided: bool,
    },
}

/// What the packets can use to make the high frequencies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Tools {
    /// They can be made by stretching the low ones, not only by copying them.
    pub stretched: bool,
    /// They can follow the loudness of the low ones in time.
    pub shaped: bool,
    /// Their levels can be predicted from the low ones.
    pub predicted: bool,
    /// The header for packets that do not have their own.
    pub header: Header,
}

/// A number with `counts[0]` bits. When it is the highest one possible, more follow.
pub(crate) fn read_long(bits: &mut BitReader, counts: [u32; 3]) -> Result<usize> {
    let mut sum = 0;
    for count in counts {
        let part = if count == 0 { 0 } else { bits.size(count)? };
        sum += part;
        if part + 1 != 1 << count {
            break;
        }
    }
    Ok(sum)
}

impl UsacConfig {
    pub fn read(bits: &mut BitReader) -> Result<Self> {
        let rate = match bits.size(5)? {
            31 => bits.bits(24)?,
            index => {
                const MORE_RATES: [u32; 13] = [
                    57600, 51200, 40000, 38400, 34150, 28800, 25600, 20000, 19200, 17075, 14400,
                    12800, 9600,
                ];
                let more = || index.checked_sub(15).and_then(|index| MORE_RATES.get(index));
                *SAMPLE_RATES
                    .get(index)
                    .or_else(more)
                    .ok_or(DecodeError::Invalid("the sample rate is not known"))?
            }
        };
        let (block, core_bands) = match bits.bits(3)? {
            0 => (768, BANDS),
            1 => (1024, BANDS),
            2 => (768, 24),
            3 => (1024, 32),
            4 => (1024, 16),
            _ => return Err(DecodeError::Invalid("the block size is not known")),
        };
        let core_rate = (u64::from(rate) * core_bands as u64 / BANDS as u64) as u32;
        if core_rate == 0 {
            return Err(DecodeError::Invalid("the sample rate is 0"));
        }
        let speakers = read_speakers(bits)?;

        let count = read_long(bits, [4, 8, 16])? + 1;
        let mut parts = Vec::new();
        for _ in 0..count {
            parts.push(read_part(bits, core_bands < BANDS)?);
        }
        let kinds: Vec<ElementKind> = parts
            .iter()
            .filter_map(|part| match part {
                Part::Channels { kind, .. } => Some(*kind),
                Part::Extension { .. } => None,
            })
            .collect();
        // What can follow here, such as the loudness, is not needed.
        let layout = place(&kinds, &speakers)?;
        Ok(UsacConfig { core_rate, rate, block, core_bands, layout, parts })
    }
}

impl UsacConfig {
    /// How the high frequencies are made, if there are any. It is the same for all channels, because
    /// they must have the same delay.
    pub fn form(&self) -> Option<Form> {
        let stretched = |part: &Part| match part {
            Part::Channels { highs: Some(tools), .. } => tools.stretched,
            _ => false,
        };
        let stretched = self.parts.iter().any(stretched);
        let per_step = if self.core_bands == 16 { 4 } else { 2 };
        let form = Form { low_bands: self.core_bands, per_step, stretched, ..Form::DOUBLE };
        (self.core_bands < BANDS).then_some(form)
    }
}

/// Reads the speakers of all channels, in the order of the packets.
fn read_speakers(bits: &mut BitReader) -> Result<Vec<Speaker>> {
    use Speaker::*;
    match bits.bits(5)? as u8 {
        0 => {}
        8 => return Ok(vec![FrontLeft, FrontRight]),
        9 => return Ok(vec![FrontLeft, FrontRight, BackCenter]),
        10 => return Ok(vec![FrontLeft, FrontRight, BackLeft, BackRight]),
        number => {
            let layout = Layout::from_number(number)?;
            let speakers =
                layout.elements.iter().flat_map(|e| e.speakers.into_iter().take(e.channels()));
            return Ok(speakers.collect());
        }
    }
    let count = read_long(bits, [5, 8, 16])?;
    let positions = (0..count).map(|_| bits.bits(5)).collect::<Result<Vec<_>>>()?;
    // Without other speakers in the back, the ones around the listener are what is called back in
    // the layouts with a number.
    let more_back = positions.iter().any(|position| (8..=10).contains(position));
    let speaker = |position| match position {
        0 => FrontLeft,
        1 => FrontRight,
        2 => FrontCenter,
        3 => LowFrequency,
        4 if !more_back => BackLeft,
        5 if !more_back => BackRight,
        4 | 13 => SideLeft,
        5 | 14 => SideRight,
        6 => FrontLeftOfCenter,
        7 => FrontRightOfCenter,
        8 => BackLeft,
        9 => BackRight,
        10 => BackCenter,
        17 => TopFrontLeft,
        18 => TopFrontRight,
        _ => Unknown,
    };
    Ok(positions.into_iter().map(speaker).collect())
}

/// Gives the speakers to the elements.
fn place(kinds: &[ElementKind], speakers: &[Speaker]) -> Result<Layout> {
    const WRONG: DecodeError = DecodeError::Invalid("the channels do not fit to the speakers");
    let mut speakers = speakers.iter().copied();
    let mut elements = Vec::with_capacity(kinds.len());
    for &kind in kinds {
        let first = speakers.next().ok_or(WRONG)?;
        let second = if kind == ElementKind::Pair { speakers.next().ok_or(WRONG)? } else { first };
        elements.push(Element { kind, tag: None, speakers: [first, second] });
    }
    if elements.is_empty() || speakers.next().is_some() {
        return Err(WRONG);
    }
    Ok(Layout { elements })
}

fn read_part(bits: &mut BitReader, with_highs: bool) -> Result<Part> {
    let kind = match bits.bits(2)? {
        0 => ElementKind::Single,
        1 => ElementKind::Pair,
        2 => {
            return Ok(Part::Channels {
                kind: ElementKind::LowFrequency,
                noise: false,
                highs: None,
                surround: None,
            })
        }
        _ => {
            let earlier = read_long(bits, [4, 8, 16])? == 3;
            let settings = read_long(bits, [4, 8, 16])?;
            let usual_size = if bits.flag()? { read_long(bits, [8, 16, 0])? + 1 } else { 0 };
            let divided = bits.flag()?;
            bits.skip(8 * settings)?;
            return Ok(Part::Extension { earlier, usual_size, divided });
        }
    };
    if bits.flag()? {
        return Err(DecodeError::Unsupported("time warping"));
    }
    let noise = bits.flag()?;
    let (mut highs, mut surround) = (None, None);
    if with_highs {
        let (stretched, shaped, predicted) = (bits.flag()?, bits.flag()?, bits.flag()?);
        highs = Some(Tools { stretched, shaped, predicted, header: Header::read_short(bits)? });
        if kind == ElementKind::Pair {
            let form = bits.bits(2)?;
            if form != 0 {
                surround = Some(Surround::read(bits, form)?);
            }
        }
    }
    Ok(Part::Channels { kind, noise, highs, surround })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Packs a string of zeros and ones. Spaces do not count.
    fn pack(text: &str) -> Vec<u8> {
        let digits: Vec<u8> = text.bytes().filter(|&b| b != b' ').map(|b| b - b'0').collect();
        digits.chunks(8).map(|c| (0..8).fold(0, |n, i| n << 1 | c.get(i).unwrap_or(&0))).collect()
    }

    fn settings(text: &str) -> Result<UsacConfig> {
        UsacConfig::read(&mut BitReader::new(&pack(text)))
    }

    #[test]
    fn numbers_with_different_lengths() {
        let mut bits = BitReader::new(&[0b0101_1111, 0b0000_0010, 0b1111_1111, 0b1111_0000, 0, 16]);
        assert_eq!(read_long(&mut bits, [4, 8, 16]), Ok(5));
        assert_eq!(read_long(&mut bits, [4, 8, 16]), Ok(15 + 2));
        assert_eq!(read_long(&mut bits, [4, 8, 16]), Ok(15 + 255 + 1));
    }

    #[test]
    fn stereo_with_an_extension() {
        // 48000 Hz, no high frequencies, layout 2 and two parts. An extension of type 3 with one
        // byte of settings and usually 5 bytes, and a pair with noise.
        let part = "11 0011 0001 1 00000100 0 10101010 01 0 1";
        let found = settings(&format!("00011 001 00010 0001 {part} 0")).unwrap();
        assert_eq!((found.core_rate, found.rate), (48000, 48000));
        assert_eq!(found.layout, Layout::from_number(2).unwrap());
        let parts = [
            Part::Extension { earlier: true, usual_size: 5, divided: false },
            Part::Channels { kind: ElementKind::Pair, noise: true, highs: None, surround: None },
        ];
        assert_eq!(found.parts, parts);
    }

    #[test]
    fn speakers_one_by_one() {
        // Three channels: center, and around the listener. 36000 Hz is not in the list.
        let rate = format!("11111 {:024b} 011", 72000);
        let highs = "000 0100 0100 0 0";
        let text =
            format!("{rate} 00000 00011 00010 00100 00101 0001 00 0 0 {highs} 01 0 0 {highs} 00 0");
        let found = settings(&text).unwrap();
        assert_eq!((found.core_rate, found.rate), (36000, 72000));
        let speakers: Vec<_> = found.layout.elements.iter().map(|e| e.speakers).collect();
        let back = [Speaker::BackLeft, Speaker::BackRight];
        assert_eq!(speakers, [[Speaker::FrontCenter; 2], back]);
        // The same with one speaker too many
        assert!(settings(&text.replacen("00011 00010", "00100 00010 00010", 1)).is_err());
    }
}
