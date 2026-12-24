//! Coupling channels: sound that is stored once, and added to several other channels.

use crate::bits::BitReader;
use crate::channel::{Channel, Content};
use crate::channels::ElementKind;
use crate::error::Result;
use crate::filterbank::BLOCK;
use crate::tables::bands::Bands;
use crate::tables::huffman;

/// When the sound is added.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Stage {
    /// To the spectrum, before the shaping of the other channel.
    BeforeShaping,
    /// To the spectrum, after the shaping of the other channel.
    AfterShaping,
    /// To the samples.
    Samples,
}

pub(crate) struct Coupling {
    pub tag: u8,
    pub stage: Stage,
    pub channel: Channel,
    pub targets: Vec<Target>,
    /// Lists with a factor for each band. For samples, they only have one factor.
    gains: Vec<Vec<f32>>,
}

/// A channel that the sound is added to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Target {
    pub kind: ElementKind,
    pub tag: u8,
    /// 1 for the right channel of a pair.
    pub side: usize,
    /// Which list of gains to use.
    list: usize,
}

impl Coupling {
    pub fn read(bits: &mut BitReader, bands: &'static Bands) -> Result<Self> {
        let tag = bits.bits(4)? as u8;
        let independent = bits.flag()?;
        let mut targets = Vec::new();
        let mut lists = 0;
        for _ in 0..=bits.bits(3)? {
            let pair = bits.flag()?;
            let kind = if pair { ElementKind::Pair } else { ElementKind::Single };
            let tag = bits.bits(4)? as u8;
            let (left, right) = if pair { (bits.flag()?, bits.flag()?) } else { (true, false) };
            // Without any mark, both sides use the same list.
            let shared = !left && !right;
            if left || shared {
                targets.push(Target { kind, tag, side: 0, list: lists });
            }
            if right || shared {
                let list = lists + usize::from(left);
                targets.push(Target { kind, tag, side: 1, list });
            }
            lists += 1 + usize::from(left && right);
        }
        let after_shaping = bits.flag()?;
        let stage = match (independent, after_shaping) {
            (true, _) => Stage::Samples,
            (false, true) => Stage::AfterShaping,
            (false, false) => Stage::BeforeShaping,
        };
        let signed = bits.flag()?;
        // The size of a step, as a power of two
        let step = 0.125 * (1 << bits.bits(2)?) as f32;
        let gain = |value: i32| 2f32.powf((-step * value as f32).clamp(-60.0, 60.0));

        let channel = Channel::read(bits, bands, None)?;
        let count = if independent { 1 } else { channel.contents.len() };
        let mut gains = vec![vec![1.0; count]];
        for _ in 1..lists {
            if independent || bits.flag()? {
                let value = bits.symbol(&huffman::SCALE_FACTORS)? as i32 - 60;
                gains.push(vec![gain(value); count]);
                continue;
            }
            let mut value = 0;
            let mut list = vec![0.0; count];
            for (factor, content) in list.iter_mut().zip(&channel.contents) {
                if *content != Content::Zero {
                    value += bits.symbol(&huffman::SCALE_FACTORS)? as i32 - 60;
                    *factor = match signed {
                        // The lowest bit is the sign.
                        true if value & 1 == 1 => -gain(value >> 1),
                        true => gain(value >> 1),
                        false => gain(value),
                    };
                }
            }
            gains.push(list);
        }
        Ok(Coupling { tag, stage, channel, targets, gains })
    }

    /// Adds the sound to a spectrum.
    pub fn add_to_spectrum(&self, target: Target, spectrum: &mut [f32; BLOCK]) {
        let gains = &self.gains[target.list];
        for band in self.channel.arrangement.group_bands() {
            // The shaping can spread sound to bands that are stored as zero. It is not added.
            if self.channel.contents[band.index] == Content::Zero {
                continue;
            }
            for range in band.ranges() {
                let source = &self.channel.spectrum[range.clone()];
                for (value, source) in spectrum[range].iter_mut().zip(source) {
                    *value += gains[band.index] * source;
                }
            }
        }
    }

    /// Adds the sound to samples. `source` has the samples of the coupling channel.
    pub fn add_to_samples(&self, target: Target, source: &[f32], samples: &mut [f32]) {
        let gain = self.gains[target.list][0];
        for (sample, source) in samples.iter_mut().zip(source) {
            *sample += gain * source;
        }
    }
}
