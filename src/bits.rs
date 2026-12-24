//! Reads single bits and numbers from the stream.

use crate::error::{DecodeError, Result};

/// Reads bits from the highest to the lowest bit of each byte.
#[derive(Clone)]
pub(crate) struct BitReader<'a> {
    data: &'a [u8],
    /// In bits, from the start of `data`.
    position: usize,
}

impl<'a> BitReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        BitReader { data, position: 0 }
    }

    pub fn flag(&mut self) -> Result<bool> {
        let byte = self
            .data
            .get(self.position / 8)
            .ok_or(DecodeError::Invalid("a packet ends too early"))?;
        let bit = byte >> (7 - self.position % 8) & 1;
        self.position += 1;
        Ok(bit == 1)
    }

    /// An unsigned number of `count` bits, at most 32.
    pub fn bits(&mut self, count: u32) -> Result<u32> {
        let mut value = 0;
        for _ in 0..count {
            value = value << 1 | u32::from(self.flag()?);
        }
        Ok(value)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_across_bytes() {
        let mut bits = BitReader::new(&[0b1010_0000, 0b1111_1111]);
        assert_eq!(bits.bits(3).unwrap(), 0b101);
        assert_eq!(bits.bits(6).unwrap(), 1);
        assert_eq!(bits.bits(7).unwrap(), 127);
        assert!(bits.flag().is_err());
    }
}
