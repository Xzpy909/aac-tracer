//! Reads single bits, numbers and Huffman codes from the stream.

use crate::error::{DecodeError, Result};
use crate::tables::huffman::Codes;
use crate::tables::trees::Tree;

/// Reads bits from the highest to the lowest bit of each byte.
#[derive(Clone)]
pub(crate) struct BitReader<'a> {
    data: &'a [u8],
    /// In bits, from the start of `data`.
    position: usize,
}

const TOO_SHORT: DecodeError = DecodeError::Invalid("a packet ends too early");

impl<'a> BitReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        BitReader { data, position: 0 }
    }

    pub fn flag(&mut self) -> Result<bool> {
        let byte = self.data.get(self.position / 8).ok_or(TOO_SHORT)?;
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

    /// Like `bits`, for numbers that are used as an index or a size.
    pub fn size(&mut self, count: u32) -> Result<usize> {
        Ok(self.bits(count)? as usize)
    }

    /// Reads a Huffman code. Gives the symbol it stands for.
    pub fn symbol(&mut self, codes: &Codes) -> Result<usize> {
        // The codes of one length follow each other, and `first` is the smallest of them.
        let (mut code, mut first, mut index) = (0, 0, 0);
        for &count in codes.counts {
            code = code << 1 | usize::from(self.flag()?);
            let count = usize::from(count);
            if code < first + count {
                return Ok(usize::from(codes.symbols[index + code - first]));
            }
            first = (first + count) << 1;
            index += count;
        }
        Err(DecodeError::Invalid("a code does not exist"))
    }

    /// Reads a Huffman code for a number with a sign.
    pub fn number(&mut self, tree: &Tree) -> Result<i32> {
        let mut row = 0;
        loop {
            let next = i32::from(tree[row][usize::from(self.flag()?)]);
            match usize::try_from(next) {
                Ok(next) => row = next,
                Err(_) => return Ok(next + 64),
            }
        }
    }

    pub fn skip(&mut self, bits: usize) -> Result<()> {
        if bits > self.remaining() {
            return Err(TOO_SHORT);
        }
        self.position += bits;
        Ok(())
    }

    /// How many bits are left.
    pub fn remaining(&self) -> usize {
        self.data.len() * 8 - self.position
    }

    /// Moves on to the next byte boundary.
    pub fn align(&mut self) {
        self.position = self.position.next_multiple_of(8);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tables::huffman;

    #[test]
    fn numbers_across_bytes() {
        let mut bits = BitReader::new(&[0b1010_0000, 0b1111_1111]);
        assert_eq!(bits.bits(3).unwrap(), 0b101);
        assert_eq!(bits.bits(6).unwrap(), 1);
        assert_eq!(bits.remaining(), 7);
        assert_eq!(bits.bits(7).unwrap(), 127);
        assert!(bits.flag().is_err());
    }

    #[test]
    fn codes_with_different_lengths() {
        // The one code with 1 bit, the first one with 3 bits, and the last one with 19 bits.
        let mut bits = BitReader::new(&[0b0100_1111, 0xff, 0xff, 0xff]);
        assert_eq!(bits.symbol(&huffman::SCALE_FACTORS).unwrap(), 60);
        assert_eq!(bits.symbol(&huffman::SCALE_FACTORS).unwrap(), 59);
        let last = *huffman::SCALE_FACTORS.symbols.last().unwrap();
        assert_eq!(bits.symbol(&huffman::SCALE_FACTORS).unwrap(), usize::from(last));
    }
}
