//! Groups of eight numbers, stored as points of a lattice.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::tables::speech::{Leaders, FAR, NEAR};

/// Reads a point that takes 4 bits for each step of `size`. A size of 1 does not exist.
pub(super) fn read_point(bits: &mut BitReader, size: u32) -> Result<[i32; 8]> {
    if size == 0 {
        return Ok([0; 8]);
    }
    // Only points near the center have a number. Others are a multiple of one of them, with an
    // offset. `doublings` says how large the multiple is.
    let doublings = if size > 4 { (size - 3) / 2 } else { 0 };
    if doublings > 24 {
        return Err(DecodeError::Invalid("a number in the speech part is too large"));
    }
    let size = size - 2 * doublings;
    let index = bits.bits(4 * size)?;
    let near = point(if size == 4 { FAR } else { NEAR }, index);
    if doublings == 0 {
        return Ok(near);
    }
    let mut offset = [0; 8];
    for number in &mut offset {
        *number = bits.bits(doublings)? as i32;
    }
    let offset = place_offset(offset, 1 << doublings);
    Ok(std::array::from_fn(|i| (near[i] << doublings) + offset[i]))
}

/// The point with a number.
fn point(leaders: &Leaders, index: u32) -> [i32; 8] {
    let mut index = index as usize;
    for &(sizes, signs) in leaders {
        for &signs in signs {
            let leader = std::array::from_fn(|i| {
                let size = i32::from(sizes[i]);
                if signs >> (7 - i) & 1 != 0 {
                    -size
                } else {
                    size
                }
            });
            let count = orders(&leader);
            if index < count {
                return reorder(leader, count, index);
            }
            index -= count;
        }
    }
    unreachable!("all numbers with this many bits have a point")
}

/// In how many orders the numbers can be. Equal ones are next to each other.
fn orders(numbers: &[i32]) -> usize {
    let mut count = 1;
    let mut equal = 0;
    for i in 0..numbers.len() {
        equal = if i > 0 && numbers[i] == numbers[i - 1] { equal + 1 } else { 1 };
        count = count * (i + 1) / equal;
    }
    count
}

/// Puts the numbers in the order with number `index` out of `count`.
fn reorder(leader: [i32; 8], count: usize, mut index: usize) -> [i32; 8] {
    let mut left = leader.to_vec();
    let mut count = count;
    std::array::from_fn(|_| {
        let mut first = 0;
        loop {
            // How many orders begin with this number
            let equal = left[first..].iter().take_while(|&&number| number == left[first]).count();
            let with_first = count * equal / left.len();
            if index < with_first {
                count = with_first;
                return left.remove(first);
            }
            index -= with_first;
            first += equal;
        }
    })
}

/// Turns the stored offset into one that is as close to the center as possible.
fn place_offset(stored: [i32; 8], factor: i32) -> [i32; 8] {
    let last = stored[7];
    let mut point = stored.map(|number| last + 2 * number);
    point[7] = last;
    point[0] = last + 4 * stored[0] + 2 * stored[1..7].iter().sum::<i32>();

    // The lattice has points with even numbers and points with odd ones. The closest one is
    // subtracted.
    let mut wanted = point;
    wanted[0] -= 2;
    let (even, even_distance) = nearest_even(wanted, factor);
    let (odd, odd_distance) = nearest_even(wanted.map(|number| number - factor), factor);
    let nearest = if even_distance < odd_distance { even } else { odd.map(|number| number + 1) };
    std::array::from_fn(|i| point[i] - factor * nearest[i])
}

/// The point with even numbers that is closest to `wanted` divided by `factor`, and the square of
/// how far it is from there.
fn nearest_even(wanted: [i32; 8], factor: i32) -> ([i32; 8], i64) {
    let mut point = wanted.map(|number| {
        let half = (factor + number.abs()) / (2 * factor);
        2 * half * number.signum()
    });
    let mut rest: [i32; 8] = std::array::from_fn(|i| wanted[i] - factor * point[i]);
    // The sum has to be a multiple of 4.
    if point.iter().sum::<i32>() % 4 != 0 {
        let mut worst = 0;
        for i in 1..8 {
            if rest[i].abs() > rest[worst].abs() {
                worst = i;
            }
        }
        let step = if rest[worst] < 0 { -2 } else { 2 };
        point[worst] += step;
        rest[worst] -= factor * step;
    }
    (point, rest.iter().map(|&number| i64::from(number).pow(2)).sum())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn every_number_has_its_own_point() {
        for (leaders, count) in [(NEAR, 1 << 12), (FAR, 1 << 16)] {
            let points: HashSet<[i32; 8]> = (0..count).map(|i| point(leaders, i)).collect();
            assert_eq!(points.len(), count as usize);
            assert!(points.iter().all(in_lattice));
        }
    }

    /// All numbers are even or all are odd, and the sum is a multiple of 4.
    fn in_lattice(point: &[i32; 8]) -> bool {
        point.iter().all(|n| (n - point[0]) % 2 == 0) && point.iter().sum::<i32>() % 4 == 0
    }

    #[test]
    fn offsets_are_all_different() {
        // Two offsets must not lead to the same point when the multiples are added.
        let offsets: Vec<[i32; 8]> = (0..1 << 16)
            .map(|bits| place_offset(std::array::from_fn(|i| bits >> (2 * i) & 3), 4))
            .collect();
        assert!(offsets.iter().all(in_lattice));
        assert_eq!(offsets.iter().collect::<HashSet<_>>().len(), offsets.len());
        assert!(offsets.iter().flatten().all(|number| number.abs() <= 10));
    }

    #[test]
    fn large_points_have_an_offset() {
        // Size 5: the point 0 of 12 bits, which is all ones, and 1 bit for each offset
        let mut bits = BitReader::new(&[0, 0, 0]);
        assert_eq!(read_point(&mut bits, 5), Ok([2; 8]));
        assert_eq!(bits.remaining(), 4);
    }
}
