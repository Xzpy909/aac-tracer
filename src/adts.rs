//! Splits ADTS streams, the usual content of `.aac` files, into packets.

use crate::bits::BitReader;
use crate::config::{AudioConfig, SAMPLE_RATES};
use crate::error::{DecodeError, Result};

/// One packet of an ADTS stream, without its header.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct AdtsPacket<'a> {
    /// The MPEG-4 audio object type: 1 for Main, 2 for LC, 3 for SSR and 4 for LTP.
    pub object_type: u8,
    /// Samples per second. For HE-AAC this is usually half of the rate that is played.
    pub sample_rate: u32,
    /// The number that stands for the speaker layout. With 0, the packet itself describes it.
    pub channel_configuration: u8,
    /// How many blocks of audio the packet holds, 1 to 4.
    pub blocks: u8,
    /// Whether there are checksums. With several blocks, each one has its own at its end.
    pub checksum: bool,
    /// The compressed audio.
    pub data: &'a [u8],
}

impl AdtsPacket<'_> {
    /// The settings to make a [`Decoder`](crate::Decoder) with.
    ///
    /// SSR is taken for LC, because files that say they are SSR usually are not. Real SSR would
    /// sound wrong.
    pub fn config(&self) -> Result<AudioConfig> {
        AudioConfig::from_adts(self.object_type, self.sample_rate, self.channel_configuration)
    }
}

/// Goes through the packets of an ADTS stream.
///
/// After damaged data it gives one error, and goes on with the next packet it finds.
#[derive(Clone, Debug)]
pub struct AdtsReader<'a> {
    rest: &'a [u8],
}

impl<'a> AdtsReader<'a> {
    /// Starts at the beginning of `file`. ID3 tags are skipped.
    pub fn new(file: &'a [u8]) -> Self {
        AdtsReader { rest: file }
    }
}

impl<'a> Iterator for AdtsReader<'a> {
    type Item = Result<AdtsPacket<'a>>;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(size) = id3_size(self.rest) {
            self.rest = self.rest.get(size..).unwrap_or(&[]);
        }
        // An ID3v1 tag at the end of the file is 128 bytes long.
        if self.rest.is_empty() || (self.rest.len() == 128 && self.rest.starts_with(b"TAG")) {
            return None;
        }
        match read_packet(self.rest) {
            Ok((packet, rest)) => {
                self.rest = rest;
                Some(Ok(packet))
            }
            Err(error) => {
                let next = (1..self.rest.len()).find(|&i| starts_well(&self.rest[i..]));
                self.rest = next.map_or(&[], |i| &self.rest[i..]);
                Some(Err(error))
            }
        }
    }
}

/// Reads the packet at the start of `data`. Gives the packet and the bytes after it.
fn read_packet(data: &[u8]) -> Result<(AdtsPacket<'_>, &[u8])> {
    let mut bits = BitReader::new(data);
    if bits.bits(12)? != 0xfff {
        return Err(DecodeError::Invalid("a packet does not start with the sync word"));
    }
    bits.bits(1)?; // MPEG-4 or MPEG-2
    if bits.bits(2)? != 0 {
        return Err(DecodeError::Invalid("the layer of a packet is not 0"));
    }
    let checksum = !bits.flag()?;
    let object_type = bits.bits(2)? as u8 + 1;
    let sample_rate = *SAMPLE_RATES
        .get(bits.bits(4)? as usize)
        .ok_or(DecodeError::Invalid("the sample rate is not known"))?;
    bits.bits(1)?; // private
    let channel_configuration = bits.bits(3)? as u8;
    bits.bits(4)?; // original, home and two bits for copyright
    let size = bits.bits(13)? as usize;
    bits.bits(11)?; // how full the buffer is
    let blocks = bits.bits(2)? as u8 + 1;

    // The checksum part also has the position of every block but the first.
    let header = if checksum { 7 + 2 * usize::from(blocks) } else { 7 };
    if size < header {
        return Err(DecodeError::Invalid("a packet is smaller than its header"));
    }
    let packet = data.get(..size).ok_or(DecodeError::Invalid("the last packet is cut off"))?;
    let data_after = &data[size..];
    let data = &packet[header..];
    let packet =
        AdtsPacket { object_type, sample_rate, channel_configuration, blocks, checksum, data };
    Ok((packet, data_after))
}

/// Whether `data` starts with a packet, and something that fits comes after it.
fn starts_well(data: &[u8]) -> bool {
    match read_packet(data) {
        Ok((_, [])) => true,
        Ok((_, [0xff, next, ..])) => next & 0xf6 == 0xf0,
        Ok((_, rest)) => rest.starts_with(b"ID3") || rest.starts_with(b"TAG"),
        Err(_) => id3_size(data).is_some(),
    }
}

/// The size of the ID3v2 tag at the start of `data`, if there is one.
fn id3_size(data: &[u8]) -> Option<usize> {
    let header = data.get(..10)?;
    if !header.starts_with(b"ID3") {
        return None;
    }
    let size = header[6..].iter().fold(0, |size, &byte| size << 7 | usize::from(byte & 0x7f));
    let footer = if header[5] & 0x10 != 0 { 10 } else { 0 };
    Some(10 + size + footer)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An LC packet with 44100 Hz and two channels.
    fn packet(content: &[u8]) -> Vec<u8> {
        let size = content.len() + 7;
        let mut packet = vec![0xff, 0xf1, 0x50, 0x80 | (size >> 11) as u8];
        packet.extend([(size >> 3) as u8, (size << 5) as u8 | 0x1f, 0xfc]);
        packet.extend(content);
        packet
    }

    #[test]
    fn packets_between_tags() {
        let mut file = b"ID3\x04\0\0\0\0\0\x03abc".to_vec();
        file.extend(packet(&[1, 2, 3]));
        file.extend(packet(&[4]));
        file.extend(b"TAG");
        file.resize(file.len() + 125, 0);
        let packets: Vec<_> = AdtsReader::new(&file).map(Result::unwrap).collect();
        assert_eq!(packets.len(), 2);
        assert_eq!((packets[0].object_type, packets[0].sample_rate), (2, 44100));
        assert_eq!((packets[0].channel_configuration, packets[0].blocks), (2, 1));
        assert_eq!((packets[0].data, packets[1].data), (&[1, 2, 3][..], &[4][..]));
    }

    #[test]
    fn goes_on_after_damage() {
        let mut file = packet(&[1]);
        file.extend([0xff, 0, 7]);
        file.extend(packet(&[2]));
        let packets: Vec<_> = AdtsReader::new(&file).collect();
        assert_eq!(packets.len(), 3);
        assert!(packets[1].is_err());
        assert_eq!(packets[2].unwrap().data, [2]);
    }

    #[test]
    fn cut_off_files() {
        let file = packet(&[1, 2, 3]);
        for size in 1..file.len() {
            let packets: Vec<_> = AdtsReader::new(&file[..size]).collect();
            assert!(packets.len() == 1 && packets[0].is_err());
        }
    }
}
