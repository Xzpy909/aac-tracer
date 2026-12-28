//! Reads single bits, numbers and Huffman codes from the stream.

use crate::error::{DecodeError, Result};
use crate::tables::huffman::Codes;
use crate::tables::surround::LongTree;
use crate::tables::trees::Tree;

/// Reads bits from the highest to the lowest bit of each byte.
#[derive(Clone)]
pub(crate) struct BitReader<'a> {
    data: &'a [u8],
    /// In bits, from the start of `data`.
    position: usize,
}

const NO_CODE: DecodeError = DecodeError::Invalid("a code does not exist");
const TOO_SHORT: DecodeError = DecodeError::Invalid("a packet ends too early");

impl<'a> BitReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        BitReader { data, position: 0 }
    }

    /// The next bits, from the highest one down. At least 57 are filled. After the end of the data
    /// they are 0.
    #[inline]
    fn ahead(&self) -> u64 {
        let start = self.position / 8;
        let bytes = match self.data.get(start..start + 8) {
            Some(bytes) => bytes.try_into().unwrap(),
            None => {
                let rest = self.data.get(start..).unwrap_or(&[]);
                std::array::from_fn(|i| rest.get(i).copied().unwrap_or(0))
            }
        };
        u64::from_be_bytes(bytes) << (self.position % 8)
    }

    #[inline]
    fn advance(&mut self, bits: usize) -> Result<()> {
        if bits > self.remaining() {
            return Err(TOO_SHORT);
        }
        self.position += bits;
        Ok(())
    }

    #[inline]
    pub fn flag(&mut self) -> Result<bool> {
        let next = self.ahead();
        self.advance(1)?;
        Ok(next >> 63 == 1)
    }

    /// An unsigned number of `count` bits, at most 32.
    #[inline]
    pub fn bits(&mut self, count: u32) -> Result<u32> {
        let next = self.ahead();
        self.advance(count as usize)?;
        Ok((next >> 1 >> (63 - count)) as u32)
    }

    /// Like `bits`, for numbers that are used as an index or a size.
    pub fn size(&mut self, count: u32) -> Result<usize> {
        Ok(self.bits(count)? as usize)
    }

    /// Reads a Huffman code. Gives the symbol it stands for.
    #[inline]
    pub fn symbol(&mut self, book: &Book) -> Result<usize> {
        let next = self.ahead();
        let (symbol, length) = book.find(next).ok_or(NO_CODE)?;
        self.advance(length)?;
        Ok(symbol)
    }

    /// Reads a Huffman code, and then a sign for each of the numbers in `signs` that is not 0.
    /// The highest of the bits that come back is the first sign.
    #[inline]
    pub fn symbol_and_signs(&mut self, book: &Book, signs: &[u8]) -> Result<(usize, u64)> {
        let next = self.ahead();
        let (symbol, length) = book.find(next).ok_or(NO_CODE)?;
        self.advance(length + usize::from(signs[symbol]))?;
        Ok((symbol, next << length))
    }

    /// Reads a Huffman code for a number with a sign.
    pub fn number(&mut self, tree: &Tree) -> Result<i32> {
        let next = self.ahead();
        let (mut row, mut length) = (0, 0);
        loop {
            let entry = i32::from(tree[row][(next << length >> 63) as usize]);
            length += 1;
            match usize::try_from(entry) {
                Ok(entry) => row = entry,
                Err(_) => {
                    self.advance(length)?;
                    return Ok(entry + 64);
                }
            }
        }
    }

    /// Reads a code of a [`LongTree`]. Gives nothing for the code of the numbers without their own.
    pub fn long_code(&mut self, tree: &LongTree) -> Result<Option<i32>> {
        let mut row = 0;
        loop {
            let entry = i32::from(tree[2 * row + usize::from(self.flag()?)]);
            match entry {
                1.. => row = entry as usize,
                0 => return Ok(None),
                _ => return Ok(Some(-1 - entry)),
            }
        }
    }

    /// A number of `count` bits, at most 32. After the end of the data it goes on with zeros. Only
    /// [`distance`](Self::distance) can be used after that.
    #[inline]
    pub fn bits_or_zeros(&mut self, count: u32) -> u32 {
        let next = self.ahead();
        self.position += count as usize;
        (next >> 1 >> (63 - count)) as u32
    }

    /// How many bits this is ahead of `earlier`, which reads the same data.
    pub fn distance(&self, earlier: &Self) -> usize {
        self.position - earlier.position
    }

    #[inline]
    pub fn skip(&mut self, bits: usize) -> Result<()> {
        self.advance(bits)
    }

    /// Reads whole bytes, which do not have to start at a byte boundary.
    pub fn bytes(&mut self, count: usize) -> Result<Vec<u8>> {
        if count > self.remaining() / 8 {
            return Err(TOO_SHORT);
        }
        (0..count).map(|_| Ok(self.bits(8)? as u8)).collect()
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

/// Huffman codes with a table that finds the short ones at once.
pub(crate) struct Book {
    codes: Codes,
    /// For all numbers of `FAST` bits: the symbol of the code they start with, times 16, plus the
    /// length of the code. It is 0 when the code is longer.
    fast: [u16; 1 << FAST],
}

const FAST: usize = 9;

impl Book {
    pub const fn new(codes: Codes) -> Self {
        let mut fast = [0; 1 << FAST];
        // The codes are in the order of their size, so they fill the table from the start.
        let (mut position, mut index, mut length) = (0, 0, 1);
        while length <= FAST && length <= codes.counts.len() {
            let mut left = codes.counts[length - 1];
            while left > 0 {
                let end = position + (1 << (FAST - length));
                while position < end {
                    fast[position] = codes.symbols[index] << 4 | length as u16;
                    position += 1;
                }
                index += 1;
                left -= 1;
            }
            length += 1;
        }
        Book { codes, fast }
    }

    /// The symbol and the length of the code at the start of `next`.
    #[inline]
    fn find(&self, next: u64) -> Option<(usize, usize)> {
        let entry = usize::from(self.fast[(next >> (64 - FAST)) as usize]);
        if entry != 0 {
            return Some((entry >> 4, entry & 15));
        }
        // The codes of one length follow each other, and `first` is the smallest of them.
        let (mut first, mut index) = (0, 0);
        for (i, &count) in self.codes.counts.iter().enumerate() {
            let (code, count) = ((next >> (63 - i)) as usize, usize::from(count));
            if code < first + count {
                return Some((usize::from(self.codes.symbols[index + code - first]), i + 1));
            }
            first = (first + count) << 1;
            index += count;
        }
        None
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
        static BOOK: Book = Book::new(huffman::SCALE_FACTORS);
        // The one code with 1 bit, the first one with 3 bits, and the last one with 19 bits.
        let mut bits = BitReader::new(&[0b0100_1111, 0xff, 0xff, 0xff]);
        assert_eq!(bits.symbol(&BOOK).unwrap(), 60);
        assert_eq!(bits.symbol(&BOOK).unwrap(), 59);
        let last = *huffman::SCALE_FACTORS.symbols.last().unwrap();
        assert_eq!(bits.symbol(&BOOK).unwrap(), usize::from(last));
    }
}
