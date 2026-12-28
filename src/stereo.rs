//! Fills in what is not stored as coefficients: noise, and what the channels of a pair share.

use crate::bits::BitReader;
use crate::channel::{quarter_power, Arrangement, Channel, Content};
use crate::error::{DecodeError, Result};

/// Makes the noise. The numbers do not have to be the same as in other decoders.
#[derive(Clone)]
pub(crate) struct Noise {
    state: u32,
}

impl Noise {
    pub fn new() -> Self {
        Noise { state: 1 }
    }

    /// Fills `values` with noise that has the given energy, in steps of a quarter power of two of
    /// its root.
    fn fill(&mut self, values: &mut [f32], energy: i32) {
        let mut sum = 0.0;
        for value in values.iter_mut() {
            self.state = self.state.wrapping_mul(1664525).wrapping_add(1013904223);
            *value = (self.state as i32 >> 16) as f32;
            sum += *value * *value;
        }
        let scale = quarter_power(energy) / sum.max(1.0).sqrt();
        for value in values {
            *value *= scale;
        }
    }
}

/// Fills the bands of a channel that are stored as noise.
pub(crate) fn add_noise(channel: &mut Channel, noise: &mut Noise) {
    for band in channel.arrangement.group_bands() {
        if channel.contents[band.index] == Content::Noise {
            for range in band.ranges() {
                noise.fill(&mut channel.spectrum[range], channel.factors[band.index]);
            }
        }
    }
}

/// Reads for which bands the channels depend on each other.
pub(crate) fn read_mask(bits: &mut BitReader, arrangement: &Arrangement) -> Result<Vec<bool>> {
    let count = arrangement.group_count * arrangement.bands;
    match bits.bits(2)? {
        0 => Ok(vec![false; count]),
        1 => (0..count).map(|_| bits.flag()).collect(),
        2 => Ok(vec![true; count]),
        _ => Err(DecodeError::Invalid("the stereo mode does not exist")),
    }
}

/// Makes left and right from channels that are stored as their middle and their difference. `mask` is
/// from an arrangement that both share.
pub(crate) fn split_middle(left: &mut Channel, right: &mut Channel, mask: &[bool]) {
    let coded = |content| matches!(content, Content::Zero | Content::Coded(_));
    for band in right.arrangement.group_bands().filter(|band| mask[band.index]) {
        if coded(left.contents[band.index]) && coded(right.contents[band.index]) {
            for range in band.ranges() {
                let sides = left.spectrum[range.clone()].iter_mut().zip(&mut right.spectrum[range]);
                for (a, b) in sides {
                    (*a, *b) = (*a + *b, *a - *b);
                }
            }
        }
    }
}

/// Fills the bands of a pair that are noise or a copy. `mask` is there when both channels have the
/// same arrangement.
pub(crate) fn join(
    left: &mut Channel,
    right: &mut Channel,
    mask: Option<&[bool]>,
    noise: &mut Noise,
) {
    add_noise(left, noise);
    for band in right.arrangement.group_bands() {
        let index = band.index;
        let marked = mask.is_some_and(|mask| mask[index]);
        // The left channel has the same bands only if the arrangement is shared.
        let left_content = mask.map(|_| left.contents[index]);
        for range in band.ranges() {
            let source = &left.spectrum[range.clone()];
            let target = &mut right.spectrum[range];
            match right.contents[index] {
                Content::Copy { negative } => {
                    let scale = quarter_power(-right.factors[index]);
                    let scale = if negative != marked { -scale } else { scale };
                    for (target, source) in target.iter_mut().zip(source) {
                        *target = *source * scale;
                    }
                }
                Content::Noise if marked && left_content == Some(Content::Noise) => {
                    let scale = quarter_power(right.factors[index] - left.factors[index]);
                    for (target, source) in target.iter_mut().zip(source) {
                        *target = *source * scale;
                    }
                }
                Content::Noise => noise.fill(target, right.factors[index]),
                Content::Zero | Content::Coded(_) => {}
            }
        }
    }
}
