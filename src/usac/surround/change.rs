//! Makes a version of the sound that has nothing in common with it.

use super::{FINEST, FINEST_OF};
use crate::filterbank::Complex;
use crate::pieces::{subband, Sample, ALL};
use crate::tables::surround::CHANGE;
use std::f64::consts::PI;
use std::ops::Range;

/// The delays of the four filters.
const DELAYS: [usize; 4] = [11, 10, 5, 2];
const LONGEST: usize = 11;

pub(super) struct Changer {
    /// The pieces and subbands of each filter.
    ranges: [Range<usize>; 4],
    /// The last samples. The next one goes to `time`.
    delay: [Sample; LONGEST],
    time: usize,
    /// The sums for the next samples of the output.
    sums: [Sample; LONGEST],
    /// The smooth power of the sound and of the output, for each band.
    power: [[f32; 2]; FINEST],
}

/// The pieces and subbands that can have a sudden sound. The one with number 7 can't have it.
const SUDDEN: [Range<usize>; 2] = [6..7, 8..ALL];

impl Changer {
    /// The number says where the filters start, and is from 0 to 2.
    pub fn new(places: usize) -> Self {
        let ends = [[2, 14, 23], [2, 49, 64], [0, 14, 64]][places];
        let place = |end: usize| (0..ALL).filter(|&k| subband(k) < end).count();
        let [a, b, c] = ends.map(place);
        Changer {
            ranges: [0..a, a..b, b..c, c..ALL],
            delay: [Sample::ZERO; LONGEST],
            time: 0,
            sums: [Sample::ZERO; LONGEST],
            power: [[0.0; 2]; FINEST],
        }
    }

    /// Changes a sample. A sudden sound is only turned, by a number of eighths.
    pub fn run(&mut self, sound: &Sample, sudden: Option<u8>) -> Sample {
        let mut steady = *sound;
        if sudden.is_some() {
            for range in SUDDEN {
                steady.re[range.clone()].fill(0.0);
                steady.im[range].fill(0.0);
            }
        }
        let mut output = Sample::ZERO;
        for ((range, delay), factors) in self.ranges.iter().zip(DELAYS).zip(CHANGE) {
            let input = &self.delay[(self.time + LONGEST - delay) % LONGEST];
            let order = factors.len() - 1;
            for k in range.clone() {
                output.re[k] = self.sums[0].re[k] + factors[order] * input.re[k];
                output.im[k] = self.sums[0].im[k] + factors[order] * input.im[k];
            }
            for i in 1..=order {
                let (a, b) = (factors[order - i], factors[i]);
                for k in range.clone() {
                    let (re, im) = if i < order {
                        (self.sums[i].re[k], self.sums[i].im[k])
                    } else {
                        (0.0, 0.0)
                    };
                    self.sums[i - 1].re[k] = re + a * input.re[k] - b * output.re[k];
                    self.sums[i - 1].im[k] = im + a * input.im[k] - b * output.im[k];
                }
            }
        }
        self.delay[self.time] = steady;
        self.time = (self.time + 1) % LONGEST;

        let gains = self.gains(&steady, &output);
        for (k, &band) in FINEST_OF.iter().enumerate() {
            output.re[k] *= gains[band];
            output.im[k] *= gains[band];
        }
        if let Some(turn) = sudden {
            let turn = Complex::from_angle(f64::from(turn) * PI / 4.0, 1.0);
            for k in SUDDEN.into_iter().flatten() {
                output.re[k] += turn.re * sound.re[k] - turn.im * sound.im[k];
                output.im[k] += turn.re * sound.im[k] + turn.im * sound.re[k];
            }
        }
        output
    }

    /// Keeps the output about as loud as the sound.
    fn gains(&mut self, sound: &Sample, output: &Sample) -> [f32; FINEST] {
        const WIDEST: f32 = 1.5;
        // The power of the quietest sound.
        const TINY: f32 = 1e-9 * 32768.0 * 32768.0;
        let mut power = [[0.0f32; 2]; FINEST];
        for (k, &band) in FINEST_OF.iter().enumerate() {
            power[band][0] += sound.re[k] * sound.re[k] + sound.im[k] * sound.im[k];
            power[band][1] += output.re[k] * output.re[k] + output.im[k] * output.im[k];
        }
        std::array::from_fn(|band| {
            for (smooth, power) in self.power[band].iter_mut().zip(power[band]) {
                *smooth = 0.8 * *smooth + 0.2 * power;
            }
            let [sound, output] = self.power[band];
            if output > WIDEST * sound {
                (WIDEST * sound / (output + TINY)).sqrt()
            } else if sound > WIDEST * output {
                (sound / (WIDEST * output + TINY)).sqrt().min(2.0)
            } else {
                1.0
            }
        })
    }
}
