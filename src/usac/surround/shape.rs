//! Changes the loudness of the sides in time.

use crate::pieces::{Sample, ALL, DIVIDED, PIECES};

/// The power of the quietest sound.
const TINY: f32 = 1e-9 * 32768.0 * 32768.0;
/// The start for the mean power, as if there was a loud sound before.
const LOUD: f32 = 32768.0 * 32768.0;

pub(super) struct Shaper {
    follower: Follower,
    /// The loudness of the mix, and of both sides.
    meters: [Meter; 3],
}

/// What is needed to follow the mix.
struct Follower {
    /// How many samples there were since `before` was set.
    age: u32,
    /// The smooth power of the mix and the changed sound of both sides, now and at an earlier time.
    power: [f32; 3],
    before: [f32; 3],
    gains: [f32; 2],
}

/// Pieces from this one on follow the loudness.
const FOLLOWING: usize = PIECES + 2;
/// How much the subbands from there on follow it. Those after them follow it fully.
const PART: [f32; 4] = [0.7392, 0.9791, 0.9993, 1.0];
/// The first of the subbands that count for the loudness.
const FIRST: usize = PIECES + 3;
/// How much they count, before it is squared.
const WEIGHTS: [f32; 19] = [
    0.9791 * 1e-8,
    0.9993 * 81e-8,
    361e-8,
    841e-8,
    1600e-8,
    2704e-8,
    0.9999 * 3969e-8,
    0.9984 * 5625e-8,
    0.9908 * 7396e-8,
    0.9639 * 9801e-8,
    0.8952 * 12321e-8,
    0.7711 * 15625e-8,
    0.6127 * 19881e-8,
    0.4609 * 24964e-8,
    0.3391 * 32041e-8,
    0.2493 * 41209e-8,
    0.1848 * 53824e-8,
    0.1387 * 70756e-8,
    0.1053 * 94249e-8,
];

impl Shaper {
    pub fn new() -> Self {
        Shaper {
            follower: Follower { age: 0, power: [0.0; 3], before: [LOUD; 3], gains: [1.0; 2] },
            meters: [Meter::new(), Meter::new(), Meter::new()],
        }
    }

    /// Gives the changed sound of the sides the loudness of the mix in time, if they are `shaped`.
    pub fn follow_mix(
        &mut self,
        direct: &[Sample; 2],
        changed: &mut [Sample; 2],
        shaped: [bool; 2],
    ) {
        let this = &mut self.follower;
        if this.age == 32 {
            this.age = 0;
            this.before = this.power;
        }
        this.age += 1;
        let power = |value: &dyn Fn(usize) -> (f32, f32)| {
            let powers = WEIGHTS.iter().enumerate().map(|(i, weight)| {
                let (re, im) = value(FIRST + i);
                (re * re + im * im) * weight * weight
            });
            powers.sum::<f32>()
        };
        let [a, b] = direct;
        let mut powers = [
            power(&|k| (a.re[k] + b.re[k], a.im[k] + b.im[k])),
            power(&|k| (changed[0].re[k], changed[0].im[k])),
            power(&|k| (changed[1].re[k], changed[1].im[k])),
        ];
        for ((value, smooth), before) in powers.iter_mut().zip(&mut this.power).zip(this.before) {
            *smooth = 0.95 * *smooth + 0.05 * *value;
            *value /= before + TINY;
        }
        let sides = changed.iter_mut().zip(&mut this.gains).zip(&powers[1..]).zip(shaped);
        for (((changed, gain), power), shaped) in sides {
            const LIMIT: f32 = 2.82;
            let new = 0.1 + 0.9 * (powers[0] / (power + 1e-9)).sqrt();
            *gain = 0.45 * new.clamp(1.0 / LIMIT, LIMIT) + 0.55 * *gain;
            if shaped {
                for k in FOLLOWING..ALL {
                    let factor = *gain * PART.get(k - FOLLOWING).unwrap_or(&1.0);
                    changed.re[k] *= factor;
                    changed.im[k] *= factor;
                }
            }
        }
    }

    /// Gives the sides a loudness in time that is stored, as a ratio to that of the mix.
    pub fn follow_stored(
        &mut self,
        mix: &Sample,
        direct: &mut [Sample; 2],
        changed: &[Sample; 2],
        levels: [Option<f32>; 2],
    ) {
        /// Pieces and subbands that follow. The one with number 7 does too.
        const START: usize = 6;
        const LIMIT: f32 = 4.0;
        let [meter, meters @ ..] = &mut self.meters;
        let wanted = meter.run(|k| (mix.re[k], mix.im[k]));
        for (((direct, changed), level), meter) in
            direct.iter_mut().zip(changed).zip(levels).zip(meters)
        {
            let now = meter.run(|k| (direct.re[k] + changed.re[k], direct.im[k] + changed.im[k]));
            let Some(level) = level else { continue };
            let gain = level * wanted / (now + 1e-9);
            let power = |values: &Sample| {
                let squares =
                    (START..ALL).map(|k| values.re[k] * values.re[k] + values.im[k] * values.im[k]);
                squares.sum::<f32>()
            };
            // Only the direct sound changes, so it has to do it for both.
            let ratio = (power(changed) / (power(direct) + TINY)).sqrt();
            let gain = (gain + ratio * (gain - 1.0)).clamp(1.0 / LIMIT, LIMIT);
            for k in START..ALL {
                direct.re[k] *= gain;
                direct.im[k] *= gain;
            }
        }
    }
}

/// Measures how loud a sound is, in comparison to its mean loudness.
struct Meter {
    /// The smooth power of each band.
    bands: [f32; BANDS],
    all: f32,
    mean: f32,
}

/// The bands that count.
const BANDS: usize = 9;

impl Meter {
    fn new() -> Self {
        Meter { bands: [0.0; BANDS], all: 0.0, mean: LOUD }
    }

    fn run(&mut self, value: impl Fn(usize) -> (f32, f32)) -> f32 {
        /// The first subband of each band, and the end of the last one.
        const BORDERS: [usize; BANDS + 1] = [5, 6, 7, 8, 9, 11, 14, 18, 23, 35];
        const SLOW: f32 = 0.99637864;
        const FASTER: f32 = 0.9643691;
        let mut power = [0.0; BANDS];
        for (sum, borders) in power.iter_mut().zip(BORDERS.windows(2)) {
            for k in borders[0]..borders[1] {
                let (re, im) = value(PIECES + k - DIVIDED);
                *sum += re * re + im * im;
            }
        }
        for (smooth, power) in self.bands.iter_mut().zip(&power) {
            *smooth = SLOW * *smooth + (1.0 - SLOW) * power;
        }
        self.all = SLOW * self.all + (1.0 - SLOW) * power.iter().sum::<f32>() / BANDS as f32;
        // All bands count the same, however loud they usually are.
        let parts = power.iter().zip(&self.bands).map(|(power, band)| power / (band + TINY));
        let level = self.all * parts.sum::<f32>();
        self.mean = FASTER * self.mean + (1.0 - FASTER) * level;
        (level / (self.mean + TINY)).sqrt()
    }
}
