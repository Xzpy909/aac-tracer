//! Reads the coefficients of xHE-AAC. They come in pairs, with arithmetic coding: how many bits a
//! pair takes depends on how likely it is next to the ones around it.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::tables::usac::{BETWEEN, LOWER_BITS, NEIGHBORHOODS, PAIRS};

/// How large the last pairs of a channel were. The next ones are likely to be similar.
#[derive(Clone)]
pub(crate) struct Sizes {
    /// For each pair: the sum of both numbers and 1, up to 15. Before the first block it is empty.
    last: Vec<u8>,
}

/// Larger numbers are not allowed.
const LARGEST: u32 = 8191;

impl Sizes {
    pub fn new() -> Self {
        Sizes { last: Vec::new() }
    }

    /// Forgets the last pairs.
    pub fn restart(&mut self) {
        self.last.clear();
    }

    /// Reads the first `count` numbers of a window. The rest of `numbers` is filled with 0.
    pub fn read(&mut self, bits: &mut BitReader, count: usize, numbers: &mut [i16]) -> Result<()> {
        numbers.fill(0);
        let pairs = numbers.len() / 2;
        // The pairs of the window before, spread to the same length, and a 0 at the end
        let above: Vec<u8> = (0..pairs)
            .map(|i| self.last.get(i * self.last.len() / pairs).copied().unwrap_or(0))
            .chain([0])
            .collect();
        self.last.clear();
        self.last.resize(pairs, 1);
        if count == 0 {
            return Ok(());
        }

        let mut coder = Coder::new(bits);
        // Four sizes, with 4 bits each: three around the same place in the window before, and the
        // last one
        let mut around = u32::from(above[0]) << 12;
        for i in 0..count / 2 {
            let before = if i > 0 { self.last[i - 1] } else { 0 };
            around = (around >> 4 | u32::from(above[i + 1]) << 12) & 0xfff0 | u32::from(before);
            let quiet = i > 3 && self.last[i - 3..i].iter().sum::<u8>() < 5;
            let place = around + (u32::from(quiet) << 16);

            // The highest two bits of both numbers. As long as they are too large, there is one
            // more lower bit.
            let mut lower = 0;
            let symbol = loop {
                let symbol = coder.symbol(&PAIRS[row(place + (lower.min(7) << 17))]);
                if symbol < 16 {
                    break symbol as u32;
                }
                lower += 1;
                if lower > 13 {
                    return Err(DecodeError::Invalid("a coefficient is too large"));
                }
            };
            if symbol == 0 && lower > 0 {
                break; // the rest is 0
            }
            let (mut first, mut second) = (symbol & 3, symbol >> 2);
            for _ in 0..lower {
                let row = match (first, second) {
                    (0, _) => 1,
                    (_, 0) => 0,
                    _ => 2,
                };
                let symbol = coder.symbol(&LOWER_BITS[row]) as u32;
                first = first << 1 | symbol & 1;
                second = second << 1 | symbol >> 1;
            }
            if first.max(second) > LARGEST {
                return Err(DecodeError::Invalid("a coefficient is too large"));
            }
            (numbers[2 * i], numbers[2 * i + 1]) = (first as i16, second as i16);
            self.last[i] = (first + second + 1).min(15) as u8;
        }
        // The coder is always 14 bits ahead.
        let used = coder.bits.distance(bits) - 14;
        bits.skip(used)?;
        for number in numbers[..count].iter_mut().filter(|number| **number != 0) {
            if !bits.flag()? {
                *number = -*number;
            }
        }
        Ok(())
    }
}

/// The row of `PAIRS` for the sizes around a pair.
#[inline]
fn row(place: u32) -> usize {
    const LAST: usize = NEIGHBORHOODS.len() - 1;
    match NEIGHBORHOODS[..LAST].binary_search_by_key(&place, |entry| entry.0) {
        Ok(i) => usize::from(NEIGHBORHOODS[i].1),
        Err(i) => usize::from(BETWEEN[i]),
    }
}

/// An arithmetic decoder. It divides a range by the chances of all symbols, and goes on in the part
/// that the bits point to.
struct Coder<'a> {
    bits: BitReader<'a>,
    low: u32,
    high: u32,
    value: u32,
}

impl<'a> Coder<'a> {
    fn new(bits: &BitReader<'a>) -> Self {
        let mut bits = bits.clone();
        let value = bits.bits_or_zeros(16);
        Coder { bits, low: 0, high: 0xffff, value }
    }

    #[inline]
    fn symbol<const COUNT: usize>(&mut self, chances: &[u16; COUNT]) -> usize {
        let range = self.high - self.low + 1;
        let place = (self.value - self.low + 1) << 14;
        // The chances get smaller, and the last one is 0.
        let symbol =
            chances[..COUNT - 1].iter().take_while(|&&c| u32::from(c) * range >= place).count();
        if symbol > 0 {
            self.high = self.low + ((range * u32::from(chances[symbol - 1])) >> 14) - 1;
        }
        self.low += (range * u32::from(chances[symbol])) >> 14;

        // Bits that will not change any more make room for new ones.
        // The highest bits that both ends have in common are finished.
        let common = (self.low ^ self.high).leading_zeros() - 16;
        let low = self.low << common & 0xffff;
        let high = (self.high << common | ((1 << common) - 1)) & 0xffff;
        // Then the ends can be close to the middle, one on each side. The bits after the highest one
        // are finished there, as they are opposite to it.
        let close = ((!low | high) << 17).leading_zeros().min(15);
        let middle = 0x8000 * ((1 << close) - 1);
        self.low = (low << close) - middle;
        self.high = (high << close | ((1 << close) - 1)) - middle;
        let value = self.value << common & 0xffff;
        self.value = (value << close) - middle + self.bits.bits_or_zeros(common + close);
        symbol
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chances_get_smaller() {
        let ordered = |row: &[u16]| {
            row[0] <= 16384 && row.windows(2).all(|p| p[0] >= p[1]) && row[row.len() - 1] == 0
        };
        assert!(PAIRS.iter().all(|row| ordered(row)));
        assert!(LOWER_BITS.iter().all(|row| ordered(row)));
        assert!(NEIGHBORHOODS.windows(2).all(|pair| pair[0].0 < pair[1].0));
        assert!(NEIGHBORHOODS.iter().all(|entry| usize::from(entry.1) < PAIRS.len()));
        assert!(BETWEEN.iter().all(|&row| usize::from(row) < PAIRS.len()));
    }
}
