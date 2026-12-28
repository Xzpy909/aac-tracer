//! The new part in the sound of a voice: a few pulses, whose places and signs are stored.

use crate::bits::BitReader;
use crate::error::Result;

/// Samples in a step of the pitch. The pulses come in four tracks: each one has every fourth sample.
pub(super) const STEP: usize = 64;

/// How many bits the first number of each track takes.
const WIDTHS: [[u32; 4]; 8] = [
    [5, 5, 5, 5],
    [9, 9, 5, 5],
    [9, 9, 9, 9],
    [13, 13, 9, 9],
    [13, 13, 13, 13],
    [2, 2, 2, 2],
    [1, 5, 1, 5],
    [1, 5, 5, 5],
];

/// Reads the pulses of a step. `mode` says how many there are.
pub(super) fn read_pulses(bits: &mut BitReader, mode: usize) -> Result<[f32; STEP]> {
    let mut numbers = [0; 4];
    for (number, width) in numbers.iter_mut().zip(WIDTHS[mode]) {
        *number = bits.bits(width)?;
    }
    let mut pulses = Pulses([0.0; STEP]);
    match mode {
        5 => {
            for (track, high) in numbers.into_iter().enumerate() {
                let number = high << 14 | bits.bits(14)?;
                pulses.add_four(track, number);
            }
        }
        6 => {
            // The first number of two chooses the track.
            for (i, pair) in numbers.chunks_exact(2).enumerate() {
                pulses.add(2 * pair[0] as usize + i, 1, pair[1], 4, 0);
            }
        }
        7 => {
            // One track is empty.
            let empty = if numbers[0] == 0 { 1 } else { 3 };
            let tracks = (0..4).filter(|&track| track != empty);
            for (track, &number) in tracks.zip(&numbers[1..]) {
                pulses.add(track, 1, number, 4, 0);
            }
        }
        _ => {
            for (track, (number, width)) in numbers.into_iter().zip(WIDTHS[mode]).enumerate() {
                pulses.add(track, width.div_ceil(4) - 1, number, 4, 0);
            }
        }
    }
    Ok(pulses.0)
}

struct Pulses([f32; STEP]);

impl Pulses {
    fn add_one(&mut self, track: usize, place: u32, negative: bool) {
        self.0[4 * place as usize + track] += if negative { -1.0 } else { 1.0 };
    }

    /// Adds one, two or three pulses. They are in a part of the track that starts at `first` and has
    /// `1 << width` places.
    fn add(&mut self, track: usize, count: u32, number: u32, width: u32, first: u32) {
        let place = |number: u32| first + (number & ((1 << width) - 1));
        match count {
            1 => self.add_one(track, place(number), number >> width & 1 != 0),
            2 => {
                let (one, other) = (place(number >> width), place(number));
                let negative = number >> (2 * width) & 1 != 0;
                self.add_one(track, one, negative);
                // The order of both tells if they have the same sign.
                self.add_one(track, other, negative != (other < one));
            }
            _ => {
                // Two of them are in the same half.
                let half = (number >> (2 * width - 1) & 1) << (width - 1);
                self.add(track, 2, number, width - 1, first + half);
                self.add(track, 1, number >> (2 * width), width, first);
            }
        }
    }

    fn add_four(&mut self, track: usize, number: u32) {
        // How many are in the second half
        match number >> 14 & 3 {
            0 => {
                // All are in one half. Two of them are in the same quarter.
                let first = (number >> 13 & 1) * 8;
                self.add(track, 2, number, 2, first + (number >> 5 & 1) * 4);
                self.add(track, 2, number >> 6, 3, first);
            }
            1 => {
                self.add(track, 1, number >> 10, 3, 0);
                self.add(track, 3, number, 3, 8);
            }
            2 => {
                self.add(track, 2, number >> 7, 3, 0);
                self.add(track, 2, number, 3, 8);
            }
            _ => {
                self.add(track, 3, number >> 4, 3, 0);
                self.add(track, 1, number, 3, 8);
            }
        }
    }
}
