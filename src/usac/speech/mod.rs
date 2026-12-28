//! The speech part of xHE-AAC.
//!
//! A packet has four parts of 256 or 192 samples. They are coded in one of two ways:
//!
//! - Pulses (ACELP): the last sound is repeated at the pitch of the voice, and gets a few new pulses.
//!   Then a filter gives it the sound of a mouth. This is always for a single part.
//! - A spectrum (TCX) like the one of music, but with the same kind of filter for its shape. It can
//!   be for one, two or four parts.
//!
//! Next to each other, two spectra overlap and cancel the errors of each other. Pulses have nothing
//! that overlaps, so there is a correction where they meet a spectrum or music.

mod bass;
mod filter;
mod lattice;
mod pulses;
mod read;

pub(crate) use read::Correction;

use super::numbers::Sizes;
use crate::bits::BitReader;
use crate::error::Result;
use crate::filterbank::{cosine_transform, sine_window, Cosines, Overlap};
use crate::tables::speech::{BETWEEN_SAMPLES, GAINS};
use bass::Bass;
use filter::{cosines, flat, Filter, Frequencies, ORDER};
use pulses::STEP;
use read::{Data, Packet, Pitch, PitchRange, Spectrum, Step};

/// The longest time between two repetitions.
const LONGEST: usize = 411;
/// How much of the last sound is needed for repetitions, before the filter of the voice.
const DRIVE_BEFORE: usize = LONGEST + ORDER + 1;

/// How a packet is divided in four parts.
#[derive(Clone, Copy)]
pub(crate) struct Parts {
    /// The samples in a part.
    size: usize,
}

impl Parts {
    /// Samples in a packet.
    fn block(self) -> usize {
        4 * self.size
    }

    /// Steps in a part.
    fn steps(self) -> usize {
        self.size / STEP
    }

    /// The sound of a packet starts this much before its first part, as it does with music.
    fn delay(self) -> usize {
        2 * self.size
    }

    /// How much of the last sound is needed to filter it.
    fn sound_before(self) -> usize {
        LONGEST - STEP + self.delay()
    }

    /// Half of the overlap of two spectra. It is also how many numbers a correction has.
    fn half_fade(self) -> usize {
        self.size / 2
    }
}

/// Low frequencies are weaker while decoding: from each sample, this much of the last one is
/// subtracted.
const TILT: f32 = 0.68;
/// Damaged files must not get louder without end.
const LOUDEST: f32 = 1e6;

/// Transforms and fades.
pub(crate) struct Tools {
    pub parts: Parts,
    /// For a quarter of a part, and then always for twice as many values.
    transforms: [Box<dyn Cosines>; 5],
    /// For half a part and for a part.
    fades: [Vec<f32>; 2],
}

impl Tools {
    /// For packets with so many samples.
    pub fn new(block: usize) -> Self {
        let size = block / 4;
        Tools {
            parts: Parts { size },
            transforms: [0, 1, 2, 3, 4].map(|i| cosine_transform((size / 4) << i)),
            fades: [sine_window(size / 2), sine_window(size)],
        }
    }

    /// The rising window at a border. It is shorter next to music with short windows.
    pub fn fade(&self, short: bool) -> &[f32] {
        &self.fades[usize::from(!short)]
    }

    /// A cosine transform, divided by its size.
    fn cosines(&self, input: &[f32]) -> Vec<f32> {
        let mut output = vec![0.0; input.len()];
        let number = (4 * input.len() / self.parts.size).ilog2();
        self.transforms[number as usize].run(input, &mut output);
        output
    }

    /// The sound of a correction: `count` samples from its start. The filter can go on after the
    /// end.
    fn correction(&self, numbers: &[f32], scale: f32, filter: &Filter, count: usize) -> Vec<f32> {
        let mut sound = vec![0.0; ORDER];
        sound.extend(self.cosines(numbers).into_iter().map(|value| value * scale));
        sound.resize(ORDER + count, 0.0);
        filter.soften().run(&mut sound);
        sound.split_off(ORDER)
    }
}

/// What came before.
#[derive(Clone, Copy, PartialEq)]
enum Last {
    Music { short: bool },
    Pulses,
    Spectrum,
}

/// What a channel keeps from one packet to the next.
pub(crate) struct Speech {
    parts: Parts,
    pitches: PitchRange,
    last: Last,
    /// The filter at the last border
    filter: Frequencies,
    /// The last sound, and room for the next one.
    sound: Vec<f32>,
    /// The same without the filter of the voice.
    drive: Vec<f32>,
    /// The sound around the last border. The next block overlaps with it. After pulses, the second
    /// half is how the filter goes on without new input.
    border: Vec<f32>,
    /// The scale of the last spectrum. The correction next to it has the same one.
    scale: f32,
    /// How much the low frequencies of the last spectrum were changed.
    low_factors: Vec<f32>,
    /// How loud the last pulses were
    pulse_gain: f32,
    bass: Bass,
}

impl Speech {
    pub fn new(rate: u32, parts: Parts) -> Result<Self> {
        Ok(Self::with(PitchRange::new(rate)?, parts))
    }

    fn with(pitches: PitchRange, parts: Parts) -> Self {
        Speech {
            parts,
            pitches,
            last: Last::Music { short: false },
            filter: flat(),
            sound: vec![0.0; parts.sound_before() + parts.block()],
            drive: vec![0.0; DRIVE_BEFORE + parts.block() + 1],
            border: vec![0.0; parts.size],
            scale: 0.0,
            low_factors: Vec::new(),
            pulse_gain: 0.0,
            bass: Bass::new(parts.block() / STEP),
        }
    }

    /// Goes on after music. `rest` is the end of its last block, which already gets quieter.
    pub fn enter(&mut self, rest: &[f32], short: bool) {
        *self = Self::with(self.pitches, self.parts);
        let (delay, half_fade) = (self.parts.delay(), self.parts.half_fade());
        self.last = Last::Music { short };
        let end = self.sound.len();
        self.sound[end - delay..].copy_from_slice(&rest[..delay]);
        self.border.copy_from_slice(&rest[delay - half_fade..delay + half_fade]);
    }

    /// Reads a packet and gives its samples.
    pub fn decode(
        &mut self,
        bits: &mut BitReader,
        tools: &Tools,
        independent: bool,
        sizes: &mut Sizes,
        noise: &mut u32,
    ) -> Result<Vec<f32>> {
        let parts = self.parts;
        let (block_size, half_fade) = (parts.block(), parts.half_fade());
        let after_pulses = self.last == Last::Pulses;
        let packet = Packet::read(
            bits,
            independent,
            parts,
            self.pitches,
            after_pulses,
            &self.filter,
            sizes,
        )?;
        self.sound.copy_within(block_size.., 0);
        self.sound[parts.sound_before()..].fill(0.0);
        self.drive.copy_within(block_size.., 0);
        self.drive[DRIVE_BEFORE..].fill(0.0);
        self.bass.next_packet();
        if let Some(start) = packet.start {
            self.filter = start;
        }
        let starts_with_pulses = matches!(packet.blocks[0].data, Data::Pulses(..));
        if let Last::Music { .. } = self.last {
            let filter = Filter::new(&cosines(&self.filter));
            if let (true, Some(Correction { gain, numbers })) =
                (starts_with_pulses, &packet.correction)
            {
                let count = numbers.len();
                let sound = tools.correction(numbers, gain * count as f32, &filter, count);
                self.add(0, &sound);
            }
            self.undo_filter(&filter, 0, DRIVE_BEFORE);
        }

        let mut part = 0;
        for block in packet.blocks {
            let correction = block.correction.as_deref();
            let first_step = part * parts.steps();
            let at = part * parts.size;
            match block.data {
                Data::Pulses(steps, level) => {
                    if self.last == Last::Spectrum {
                        self.correct_spectrum(tools, correction, at);
                    }
                    for (i, step) in steps.iter().enumerate() {
                        let pitch = step.pitch.rounded().min(self.pitches.last);
                        self.bass.set(first_step + i, pitch, GAINS[step.gains][0]);
                    }
                    self.add_pulses(&steps, level, &block.filter, at);
                    if packet.with_bass && self.last != Last::Pulses {
                        let short = self.last == Last::Music { short: true };
                        self.bass.extend_back(first_step, if short { 1 } else { 2 });
                    }
                    self.last = Last::Pulses;
                }
                Data::Spectrum(spectrum) => {
                    if self.last == Last::Pulses && (part > 0 || self.bass.was_on()) {
                        self.bass.extend(first_step, 2);
                    }
                    self.add_spectrum(tools, &spectrum, correction, &block.filter, noise, at);
                    self.last = Last::Spectrum;
                }
            }
            self.filter = block.filter;
            part += block.parts;
        }
        self.bass.finish(packet.with_bass, starts_with_pulses);
        // The end of a spectrum is not complete yet.
        let open = if self.last == Last::Spectrum { half_fade } else { 0 };
        let complete = &self.sound[..self.sound.len() - open];
        Ok(self.bass.run(complete, block_size / STEP))
    }

    /// What the next block of music needs, when it follows. `short` is for one with short windows.
    pub fn leave(&self, tools: &Tools, short: bool, correction: Option<&Correction>) -> Overlap {
        let fade = tools.fade(short);
        let half = fade.len() / 2;
        let (delay, half_fade) = (self.parts.delay(), self.parts.half_fade());
        let mut samples = vec![0.0; self.parts.block()];
        let mut rise = vec![1.0; self.parts.block()];
        samples[..delay].copy_from_slice(&self.sound[self.sound.len() - delay..]);
        if let (Last::Pulses, Some(correction)) = (self.last, correction) {
            // The block starts at the border, without the first half of its fade.
            rise[..delay].fill(0.0);
            rise[delay..delay + half].copy_from_slice(&fade[half..]);
            let filter = Filter::new(&cosines(&self.filter));
            let scale = correction.gain * correction.numbers.len() as f32;
            let mut sound = tools.correction(&correction.numbers, scale, &filter, 2 * half);
            self.go_on(fade, &mut sound);
            samples[delay..delay + 2 * half].copy_from_slice(&sound);
        } else {
            rise[..delay - half].fill(0.0);
            rise[delay - half..delay + half].copy_from_slice(fade);
            let border = &mut samples[delay - half_fade..delay + half_fade];
            border.copy_from_slice(&self.border);
            border[half_fade + half..].fill(0.0);
            let border = &mut border[half_fade - half..half_fade + half];
            fade_out(border, fade);
        }
        Overlap::after(samples, rise)
    }

    /// Removes low noise from the first block of music after speech.
    pub fn finish(&mut self, short: bool, samples: &mut [f32]) {
        self.bass.next_packet();
        if self.last == Last::Pulses {
            self.bass.extend(0, if short { 1 } else { 2 });
        }
        let mut sound = self.sound[self.parts.block()..][..LONGEST - STEP].to_vec();
        sound.extend_from_slice(samples);
        // The filter cannot see the next block. This is enough for all steps that have a pitch.
        let steps = 2 * self.parts.steps() + 3;
        let result = self.bass.run(&sound, steps);
        samples[..result.len()].copy_from_slice(&result);
    }

    /// Adds to the samples that end at `at`.
    fn add(&mut self, at: usize, samples: &[f32]) {
        let start = self.parts.sound_before() + at - samples.len();
        self.sound[start..].iter_mut().zip(samples).for_each(|(sample, more)| *sample += more);
    }

    /// Calculates the last `count` samples before `at` without the filter.
    fn undo_filter(&mut self, filter: &Filter, at: usize, count: usize) {
        let end = self.parts.sound_before() + at;
        let start = end - count - ORDER;
        let tilted: Vec<f32> =
            (start..end).map(|i| self.sound[i] - TILT * self.sound[i - 1]).collect();
        let drive = &mut self.drive[DRIVE_BEFORE + at - count..];
        for (drive, tilted) in drive.iter_mut().zip(tilted.windows(ORDER + 1)) {
            *drive = filter.undo(tilted).clamp(-LOUDEST, LOUDEST);
        }
    }

    /// Adds how the sound goes on after pulses, with the start of a fade.
    fn go_on(&self, fade: &[f32], samples: &mut [f32]) {
        let half = fade.len() / 2;
        let half_fade = self.parts.half_fade();
        let (before, after) = self.border.split_at(half_fade);
        for i in 0..half {
            let (low, high) = (fade[half - 1 - i], fade[half + i]);
            samples[i] += after[i] * (1.0 - high * high) + before[half_fade - 1 - i] * low * high;
        }
    }

    /// Corrects the end of a spectrum before pulses at `at`.
    fn correct_spectrum(&mut self, tools: &Tools, correction: Option<&[f32]>, at: usize) {
        let half_fade = self.parts.half_fade();
        let filter = Filter::new(&cosines(&self.filter));
        if let Some(numbers) = correction {
            let numbers = self.shape_correction(numbers);
            let sound = tools.correction(&numbers, self.scale, &filter, half_fade);
            self.add(at, &sound);
        }
        self.undo_filter(&filter, at, half_fade);
    }

    /// Changes the low frequencies of a correction like the ones of the spectrum next to it.
    fn shape_correction(&self, numbers: &[f32]) -> Vec<f32> {
        let mut numbers = numbers.to_vec();
        numbers.iter_mut().zip(&self.low_factors).for_each(|(number, factor)| *number *= factor);
        numbers
    }

    /// Makes the sound of a part with pulses.
    fn add_pulses(&mut self, steps: &[Step], level: f32, filter: &Frequencies, at: usize) {
        let (before, after) = (cosines(&self.filter), cosines(filter));
        // The gains change less when the filters stay the same.
        let change: f32 = self.filter.iter().zip(filter).map(|(a, b)| (a - b).powi(2)).sum();
        let steady = (1.25 - change / 400_000.0).clamp(0.0, 1.0);

        let (size, half_fade) = (self.parts.size, self.parts.half_fade());
        let start = self.parts.sound_before() + at;
        // The sound with its tilt, with some samples from before for the filter
        let mut tilted: Vec<f32> =
            (start - ORDER..start).map(|i| self.sound[i] - TILT * self.sound[i - 1]).collect();
        for (i, step) in steps.iter().enumerate() {
            let weight = (i as f32 + 0.5) / steps.len() as f32;
            let between = std::array::from_fn(|i| before[i] * (1.0 - weight) + after[i] * weight);
            let from = tilted.len() - ORDER;
            tilted.extend(self.drive_step(step, level, steady, DRIVE_BEFORE + at + i * STEP));
            Filter::new(&between).run(&mut tilted[from..]);
        }
        // The filter goes on for a while, which can overlap with the next block.
        let from = tilted.len() - ORDER;
        tilted.resize(tilted.len() + half_fade, 0.0);
        Filter::new(&after).run(&mut tilted[from..]);

        let mut last = self.sound[start - 1];
        for sample in &mut tilted[ORDER..] {
            last = (*sample + TILT * last).clamp(-LOUDEST, LOUDEST);
            *sample = last;
        }
        self.sound[start..start + size].copy_from_slice(&tilted[ORDER..ORDER + size]);
        self.border.copy_from_slice(&tilted[ORDER + size - half_fade..]);
    }

    /// Makes the sound of a step before the filter. The next steps repeat what is stored in `drive`.
    /// The result is a bit smoother.
    fn drive_step(&mut self, step: &Step, level: f32, steady: f32, at: usize) -> [f32; STEP] {
        repeat(&mut self.drive, at, step.pitch);
        let mut repeated: [f32; STEP] = std::array::from_fn(|i| {
            if step.bright {
                self.drive[at + i]
            } else {
                let sides = self.drive[at + i - 1] + self.drive[at + i + 1];
                0.18 * sides + 0.64 * self.drive[at + i]
            }
        });

        let mut pulses = step.pulses;
        for i in (1..STEP).rev() {
            pulses[i] -= 0.3 * pulses[i - 1];
        }
        for i in step.pitch.rounded()..STEP {
            pulses[i] += 0.85 * pulses[i - step.pitch.rounded()];
        }

        let [repeated_gain, gain] = GAINS[step.gains];
        let energy =
            |samples: &[f32; STEP]| -> f32 { samples.iter().map(|sample| sample * sample).sum() };
        let pulse_energy = energy(&pulses) + 0.01;
        let expected = 10f32.powf(0.05 * level) / (pulse_energy / STEP as f32).sqrt();
        let gain = gain * expected;
        let pulse_energy = pulse_energy * gain * gain;
        repeated.iter_mut().for_each(|sample| *sample *= repeated_gain);
        let repeated_energy = energy(&repeated);
        // From -1 for only pulses to 1 for only repetition
        let voiced = (repeated_energy - pulse_energy) / (repeated_energy + pulse_energy);
        for i in 0..STEP {
            self.drive[at + i] = (repeated[i] + gain * pulses[i]).clamp(-LOUDEST, LOUDEST);
        }

        // Noise in the background must not change its level all the time.
        self.pulse_gain = if gain < self.pulse_gain {
            (gain * 1.19).min(self.pulse_gain)
        } else {
            (gain / 1.19).max(self.pulse_gain)
        };
        let smooth = steady * 0.5 * (1.0 - voiced);
        let gain = smooth * self.pulse_gain + (1.0 - smooth) * gain;
        // The clearer the pitch, the weaker are low frequencies of the pulses.
        let side = 0.125 * (1.0 + voiced);
        std::array::from_fn(|i| {
            let before = if i > 0 { pulses[i - 1] } else { 0.0 };
            let after = pulses.get(i + 1).unwrap_or(&0.0);
            repeated[i] + gain * (pulses[i] - side * (before + after))
        })
    }

    /// Makes the sound of a block with a spectrum.
    fn add_spectrum(
        &mut self,
        tools: &Tools,
        spectrum: &Spectrum,
        correction: Option<&[f32]>,
        filter: &Frequencies,
        noise: &mut u32,
        at: usize,
    ) {
        let mut values: Vec<f32> = spectrum.numbers.iter().map(|&n| f32::from(n)).collect();
        let count = values.len();
        for values in values[count / 6..].chunks_mut(8) {
            if values.iter().all(|&value| value == 0.0) {
                for value in values {
                    *noise = noise.wrapping_mul(69069).wrapping_add(5);
                    let negative = *noise & 0x10000 != 0;
                    *value = if negative { -spectrum.noise } else { spectrum.noise };
                }
            }
        }
        let half_fade = self.parts.half_fade();
        let low_factors = lift_low(&mut values[..count / 4]);
        let few = half_fade / 4;
        self.low_factors = (0..few).map(|i| low_factors[i * low_factors.len() / few]).collect();
        let energy = values.iter().map(|value| value * value).sum::<f32>() + 0.01;
        let gain = spectrum.level * count as f32 / (2.0 * energy.sqrt());
        let before = Filter::new(&cosines(&self.filter));
        let after = Filter::new(&cosines(filter));
        shape(&mut values, &before, &after, self.parts.size / 4);

        // The transform gives half of the samples. The others follow from its symmetries.
        let half = tools.cosines(&values);
        let mut sound: Vec<f32> = (0..count + 2 * half_fade)
            .map(|i| {
                let value = if i < half_fade {
                    half[count - half_fade + i]
                } else if i < count + half_fade {
                    -half[count + half_fade - 1 - i]
                } else {
                    -half[i - count - half_fade]
                };
                2.0 * gain * value
            })
            .collect();
        self.scale = gain * (half_fade as f32 / count as f32).sqrt();

        let fade = tools.fade(self.last == Last::Music { short: true });
        let overlap = fade.len() / 2;
        let start = half_fade - overlap;
        sound[..start].fill(0.0);
        sound[start..].iter_mut().zip(fade).for_each(|(sample, factor)| *sample *= factor);
        match self.last {
            Last::Pulses => {
                let numbers = match correction {
                    Some(numbers) => self.shape_correction(numbers),
                    None => vec![0.0; half_fade],
                };
                let mut more = tools.correction(&numbers, self.scale, &before, 2 * half_fade);
                self.go_on(fade, &mut more);
                let sound = &mut sound[half_fade..];
                sound.iter_mut().zip(more).for_each(|(sample, more)| *sample += more);
            }
            last => {
                let mut border = self.border.clone();
                if last == Last::Spectrum {
                    fade_out(&mut border, fade);
                }
                let border = &border[start..start + 2 * overlap];
                sound[start..].iter_mut().zip(border).for_each(|(sample, more)| *sample += more);
                let end = self.parts.sound_before() + at;
                self.sound[end - overlap..end].copy_from_slice(&sound[start..half_fade]);
                self.undo_filter(&before, at, half_fade);
            }
        }
        self.border.copy_from_slice(&sound[count..]);
        fade_out(&mut sound[count..], tools.fade(false));
        self.sound[self.parts.sound_before() + at..][..count]
            .copy_from_slice(&sound[half_fade..][..count]);
        self.undo_filter(&after, at + count, count);
    }
}

fn fade_out(samples: &mut [f32], fade: &[f32]) {
    samples.iter_mut().zip(fade.iter().rev()).for_each(|(sample, factor)| *sample *= factor);
}

/// Repeats the samples from one pitch before, and one more sample than a step has. The pitch can be
/// between two samples.
fn repeat(drive: &mut [f32], at: usize, pitch: Pitch) {
    let (from, after) = match pitch.quarters {
        0 => (at - pitch.samples, 0),
        quarters => (at - pitch.samples - 1, 4 - quarters),
    };
    for i in 0..=STEP {
        let center = from + i;
        let sum = (0..ORDER).map(|j| {
            drive[center - j] * BETWEEN_SAMPLES[after + 4 * j]
                + drive[center + 1 + j] * BETWEEN_SAMPLES[4 - after + 4 * j]
        });
        drive[at + i] = sum.sum();
    }
}

/// The lowest frequencies are stored with less energy where they are quiet. Gives the factors that
/// undo it, one for each group of eight values.
fn lift_low(values: &mut [f32]) -> Vec<f32> {
    let energy = |values: &[f32]| values.iter().map(|value| value * value).sum::<f32>() + 0.01;
    let highest = values.chunks_exact(8).map(energy).fold(0.01, f32::max);
    let mut factor = 0.1f32;
    let mut factors = Vec::with_capacity(values.len() / 8);
    for values in values.chunks_exact_mut(8) {
        factor = factor.max((energy(values) / highest).sqrt());
        values.iter_mut().for_each(|value| *value *= factor);
        factors.push(factor);
    }
    factors
}

/// Gives a spectrum the shape of the filters at both of its borders.
fn shape(values: &mut [f32], before: &Filter, after: &Filter, bands: usize) {
    let before = before.soften().response(bands);
    let after = after.soften().response(bands);
    let width = values.len() / bands;
    let mut last = 0.0;
    for (values, (a, b)) in values.chunks_exact_mut(width).zip(before.into_iter().zip(after)) {
        // The shape changes from one border to the other.
        let (factor, feedback) = (2.0 * a * b / (a + b), (b - a) / (a + b));
        for value in values {
            last = factor * *value + feedback * last;
            *value = last;
        }
    }
}
