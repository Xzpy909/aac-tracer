//! How a block is divided in time.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};

/// Time steps in a block, if it is not one of AAC ELD.
pub(crate) const STEPS: usize = 16;

/// The most envelopes there can be in a block.
const ENVELOPES: usize = 5;
/// The same for envelopes with the same length in xHE-AAC.
const USAC_ENVELOPES: usize = 8;

/// The parts of a block that have their own levels.
#[derive(Clone)]
pub(crate) struct Grid {
    /// The borders of the envelopes, in time steps. The first can start late, and the last can go
    /// on in the next block.
    pub borders: Vec<usize>,
    /// Which envelopes have the fine bands.
    pub fine: Vec<bool>,
    /// The borders of the one or two parts for noise.
    pub noise_borders: Vec<usize>,
    /// The envelope that starts with a sudden sound. It can also be the first one of the next block.
    pub attack: Option<usize>,
    /// Whether the levels have steps of 3 dB, if this does not depend on the header.
    pub coarse: Option<bool>,
}

const WRONG: DecodeError = DecodeError::Invalid("the envelopes are wrong");

impl Grid {
    pub fn read(bits: &mut BitReader, usac: bool) -> Result<Self> {
        let class = bits.bits(2)?;
        if class == 0 {
            // The envelopes have the same length.
            let count = 1 << bits.bits(2)?;
            if count > if usac { USAC_ENVELOPES } else { ENVELOPES } {
                return Err(WRONG);
            }
            let borders: Vec<usize> = (0..=count).map(|i| i * STEPS / count).collect();
            let fine = vec![bits.flag()?; count];
            let mut noise_borders = vec![0, STEPS];
            if count > 1 {
                noise_borders.insert(1, STEPS / 2);
            }
            // The simplest grid always has fine steps for the levels.
            let coarse = (count == 1).then_some(false);
            return Ok(Grid { borders, fine, noise_borders, attack: None, coarse });
        }

        let (free_start, free_end) = (class & 2 != 0, class & 1 != 0);
        let start = if free_start { bits.size(2)? } else { 0 };
        let end = STEPS + if free_end { bits.size(2)? } else { 0 };
        let from_start = if free_start { bits.size(2)? } else { 0 };
        let from_end = if free_end { bits.size(2)? } else { 0 };
        let count = from_start + from_end + 1;
        if count > ENVELOPES {
            return Err(WRONG);
        }
        // The borders are given one by one from the start, and then from the end.
        let mut borders = vec![0; count + 1];
        borders[0] = start;
        borders[count] = end;
        for i in 1..=from_start {
            borders[i] = borders[i - 1] + 2 * bits.size(2)? + 2;
        }
        for i in (count - from_end..count).rev() {
            borders[i] = borders[i + 1].checked_sub(2 * bits.size(2)? + 2).ok_or(WRONG)?;
        }
        if borders.windows(2).any(|pair| pair[0] >= pair[1]) {
            return Err(WRONG);
        }
        let pointer = bits.size((count + 1).next_power_of_two().trailing_zeros())?;
        let mut fine = (0..count).map(|_| bits.flag()).collect::<Result<Vec<_>>>()?;
        if !free_start {
            fine.reverse();
        }

        // The pointer counts from the side that is free, if that is only one.
        let (attack, middle) = if free_end {
            let from_end = (count + 1).checked_sub(pointer).ok_or(WRONG)?;
            ((pointer > 0).then_some(from_end), from_end.min(count - 1))
        } else {
            let middle = match pointer {
                0 => 1,
                1 => count - 1,
                pointer => pointer - 1,
            };
            ((pointer > 1).then(|| pointer - 1), middle)
        };
        let mut noise_borders = vec![start, end];
        if count > 1 {
            if middle == 0 || middle >= count {
                return Err(WRONG);
            }
            noise_borders.insert(1, borders[middle]);
        }
        Ok(Grid { borders, fine, noise_borders, attack, coarse: None })
    }

    /// Reads the grid of a block of AAC ELD, which has 16 or 15 time steps. It never goes on in the
    /// next block.
    pub fn read_low_delay(bits: &mut BitReader, steps: usize) -> Result<Self> {
        if bits.flag()? {
            // There is a sudden sound. The parts depend on where it is.
            let start = bits.size(4)?;
            if start >= steps {
                return Err(WRONG);
            }
            let (mut borders, attack) = match start {
                0 | 1 => (vec![0, start + 4], 0),
                _ if start + 5 < steps => (vec![0, start, start + 4], 1),
                _ => (vec![0, start], 1),
            };
            borders.push(steps);
            let noise_borders = vec![0, borders[1], steps];
            let fine = (1..borders.len()).map(|_| bits.flag()).collect::<Result<_>>()?;
            return Ok(Grid { borders, fine, noise_borders, attack: Some(attack), coarse: None });
        }
        let count = 1 << bits.bits(2)?;
        if count > ENVELOPES {
            return Err(WRONG);
        }
        let coarse = if count == 1 { Some(bits.flag()?) } else { None };
        // The last one can be shorter.
        let length = steps.div_ceil(count);
        let borders: Vec<usize> = (0..=count).map(|i| (i * length).min(steps)).collect();
        let fine = vec![bits.flag()?; count];
        let mut noise_borders = vec![0, steps];
        if count > 1 {
            noise_borders.insert(1, borders[count / 2]);
        }
        Ok(Grid { borders, fine, noise_borders, attack: None, coarse })
    }

    /// Reads the grid for predicted levels. They have a value for each time step, so this is only for
    /// the noise. `start` is where the block before ended.
    pub fn read_predicted(bits: &mut BitReader, start: usize) -> Result<Self> {
        let middle = bits.size(4)?;
        let late = if bits.flag()? { bits.size(2)? + 1 } else { 0 };
        if late > 3 {
            return Err(WRONG);
        }
        let mut borders = vec![start, STEPS + late];
        if middle > 0 {
            if middle <= start {
                return Err(WRONG);
            }
            borders.insert(1, middle);
        }
        let fine = vec![false; borders.len() - 1];
        Ok(Grid { noise_borders: borders.clone(), borders, fine, attack: None, coarse: None })
    }

    /// How far the block goes on in the next one, in time steps.
    pub fn late(&self) -> usize {
        self.borders[self.borders.len() - 1].saturating_sub(STEPS)
    }

    pub fn envelopes(&self) -> usize {
        self.fine.len()
    }

    /// The part for noise that an envelope is in.
    pub fn noise_part(&self, envelope: usize) -> usize {
        usize::from(self.noise_borders.len() > 2 && self.borders[envelope] >= self.noise_borders[1])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn borders_from_both_sides() {
        // Class 3, start 1, end 16 + 2, one border from the start (+4) and one from the end (-6),
        // pointer 2, and the resolutions 1, 0, 1
        let data = [0b1101_1001, 0b0101_1010, 0b1010_0000];
        let grid = Grid::read(&mut BitReader::new(&data), false).unwrap();
        assert_eq!(grid.borders, [1, 5, 12, 18]);
        assert_eq!(grid.fine, [true, false, true]);
        assert_eq!((grid.attack, grid.noise_borders), (Some(2), vec![1, 12, 18]));
    }

    #[test]
    fn every_grid_is_in_order() {
        for start in 0..=u16::MAX {
            let [a, b] = start.to_be_bytes();
            for rest in [0x00, 0x5a, 0xa5, 0xff] {
                let Ok(grid) = Grid::read(&mut BitReader::new(&[a, b, rest, !rest, 0]), true)
                else {
                    continue;
                };
                assert_eq!(grid.borders.len(), grid.envelopes() + 1);
                for borders in [&grid.borders, &grid.noise_borders] {
                    assert!(borders.windows(2).all(|pair| pair[0] < pair[1]));
                    assert!(borders[0] < 4 && borders[borders.len() - 1] < STEPS + 4);
                }
                assert!(grid.attack.is_none_or(|attack| attack <= grid.envelopes()));
            }
        }
    }

    #[test]
    fn every_grid_with_low_delay_is_in_order() {
        for steps in [15, 16] {
            for data in 0..=255u8 {
                let Ok(grid) = Grid::read_low_delay(&mut BitReader::new(&[data, 0]), steps) else {
                    continue;
                };
                assert_eq!(grid.borders.len(), grid.envelopes() + 1);
                for borders in [&grid.borders, &grid.noise_borders] {
                    assert!(borders.windows(2).all(|pair| pair[0] < pair[1]));
                    assert_eq!((borders[0], borders[borders.len() - 1]), (0, steps));
                }
                assert!(grid.attack.is_none_or(|attack| attack < grid.envelopes()));
            }
        }
    }
}
