//! Decoded sound.

use crate::channels::Speaker;

/// The sound from one packet.
#[derive(Clone, Debug, PartialEq)]
pub struct Frame {
    sample_rate: u32,
    speakers: Vec<Speaker>,
    channels: Vec<Vec<f32>>,
}

impl Frame {
    pub(crate) fn new(sample_rate: u32, speakers: Vec<Speaker>, channels: Vec<Vec<f32>>) -> Self {
        Frame { sample_rate, speakers, channels }
    }

    /// Samples per second.
    pub fn sample_rate(&self) -> u32 {
        self.sample_rate
    }

    /// The speakers the channels are for, in the same order as [`channels`](Self::channels).
    pub fn speakers(&self) -> &[Speaker] {
        &self.speakers
    }

    /// The samples of each channel. They are from -1 to 1, but loud sound can go a bit above.
    /// Damaged packets can be much louder, so limit the samples before you play them.
    pub fn channels(&self) -> &[Vec<f32>] {
        &self.channels
    }

    /// The number of samples in each channel.
    pub fn len(&self) -> usize {
        self.channels.first().map_or(0, Vec::len)
    }

    /// Whether there are no samples. Frames from the decoder always have some.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The samples as whole numbers, with one sample for each channel after the other.
    pub fn to_i16(&self) -> Vec<i16> {
        let mut samples = Vec::with_capacity(self.len() * self.channels.len());
        for i in 0..self.len() {
            // The conversion limits what is out of range.
            samples.extend(self.channels.iter().map(|c| (c[i] * 32768.0).round() as i16));
        }
        samples
    }
}
