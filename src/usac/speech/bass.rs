//! Removes noise between the harmonics of a voice, but only at low frequencies.

use super::pulses::STEP;
use super::LONGEST;
use crate::tables::speech::LOW_PASS;

/// How many samples the low pass needs on each side.
const REACH: usize = LOW_PASS.len() - 1;

pub(super) struct Bass {
    /// The filter is this many steps behind.
    late: usize,
    /// The pitch of the last steps and of the ones in this packet, with how strong it is.
    steps: Vec<(usize, f32)>,
    /// The noise that was found in the last step, and before it what the low pass needs.
    noise: [f32; REACH + STEP],
    /// Whether the last packet used the filter.
    was_on: bool,
}

/// Steps without a pitch.
const SILENT: (usize, f32) = (STEP, 0.0);

impl Bass {
    /// For packets with so many steps.
    pub fn new(steps: usize) -> Self {
        let late = steps / 2 - 1;
        Bass { late, steps: vec![SILENT; late + steps], noise: [0.0; REACH + STEP], was_on: false }
    }

    pub fn next_packet(&mut self) {
        let last = self.steps.len() - self.late;
        self.steps.copy_within(last.., 0);
        self.steps[self.late..].fill(SILENT);
    }

    pub fn was_on(&self) -> bool {
        self.was_on
    }

    /// Sets the pitch of a step in this packet.
    pub fn set(&mut self, step: usize, pitch: usize, strength: f32) {
        self.steps[self.late + step] = (pitch, strength);
    }

    /// The first steps after pulses keep their pitch.
    pub fn extend(&mut self, step: usize, count: usize) {
        let last = self.steps[self.late + step - 1];
        self.steps[self.late + step..][..count].fill(last);
    }

    /// The last steps before pulses already get their pitch.
    pub fn extend_back(&mut self, step: usize, count: usize) {
        let first = self.steps[self.late + step];
        self.steps[self.late + step - count..][..count].fill(first);
    }

    /// Ends a packet. It can turn the filter off. When it does not start with pulses, the first steps
    /// can still belong to the packet before.
    pub fn finish(&mut self, on: bool, starts_with_pulses: bool) {
        if !on {
            let keep = if self.was_on && !starts_with_pulses { 2 } else { 0 };
            self.steps[self.late + keep..].iter_mut().for_each(|step| step.1 = 0.0);
        }
        self.was_on = on;
    }

    /// Filters `count` steps. `sound` starts `LONGEST` samples before them. The result starts one
    /// step before them.
    pub fn run(&mut self, sound: &[f32], count: usize) -> Vec<f32> {
        let mut result = sound[LONGEST - STEP..][..count * STEP].to_vec();
        for (i, result) in result.chunks_exact_mut(STEP).enumerate() {
            let at = LONGEST + i * STEP;
            let step = self.steps.get(i).copied().unwrap_or(SILENT);
            let mut noise = [0.0; REACH + 2 * STEP];
            noise[..REACH + STEP].copy_from_slice(&self.noise);
            find_noise(sound, at, step, &mut noise[REACH + STEP..]);
            self.noise.copy_from_slice(&noise[STEP..]);
            for (j, sample) in result.iter_mut().enumerate() {
                let near = &noise[j..=j + 2 * REACH];
                let sides = (1..=REACH).map(|k| LOW_PASS[k] * (near[REACH - k] + near[REACH + k]));
                *sample -= LOW_PASS[0] * near[REACH] + sides.sum::<f32>();
            }
        }
        result
    }
}

/// The products of samples with others, added up. Never exactly 0.
fn product(a: &[f32], b: &[f32]) -> f32 {
    a.iter().zip(b).map(|(a, b)| a * b).sum::<f32>() + 0.01
}

/// Finds what does not repeat with the pitch in the step at `at`.
fn find_noise(sound: &[f32], at: usize, (mut pitch, strength): (usize, f32), noise: &mut [f32]) {
    if strength <= 0.0 {
        return;
    }
    let step = &sound[at..at + STEP];
    let before = &sound[at - pitch..][..STEP];
    let similar: f32 = step.iter().zip(before).map(|(a, b)| a * b).sum();
    let energy: f32 = before.iter().map(|sample| sample * sample).sum();
    let mut strength = (similar / (energy + 1e-6)).clamp(0.0, 1.0);

    // The real pitch can be twice as high.
    const LONG: usize = STEP + 96;
    let long = &sound[at - 96..][..LONG];
    let half_before = &sound[at - 96 - pitch / 2..][..LONG];
    let powers = product(long, long) * product(half_before, half_before);
    if product(long, half_before) / powers.sqrt() > 0.95 {
        pitch /= 2;
    }
    if strength <= 0.0 {
        return;
    }

    // Where the next repetition is not known yet, only the last one is used.
    let after = sound.get(at + pitch..).unwrap_or(&[]);
    let after = &after[..after.len().min(STEP)];
    if !after.is_empty() {
        let step = &step[..after.len()];
        strength = strength.min((product(step, step) / product(after, after)).sqrt());
    }
    let before = &sound[at - pitch..][..STEP];
    for i in 0..STEP {
        let other = match after.get(i) {
            Some(after) => 0.5 * (before[i] + after),
            None => before[i],
        };
        noise[i] = 0.5 * strength * (step[i] - other);
    }
}
