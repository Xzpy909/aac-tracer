//! Goes through the elements of a packet.

use crate::adts::AdtsPacket;
use crate::bits::BitReader;
use crate::channel::{Arrangement, Channel};
use crate::channels::{ElementKind, Layout, Speaker};
use crate::config::AudioConfig;
use crate::coupling::{Coupling, Stage};
use crate::error::{DecodeError, Result};
use crate::filterbank::{Filterbank, Overlap, BLOCK};
use crate::frame::Frame;
use crate::stereo::{add_noise, join, read_mask, Noise};
use crate::tables::bands::bands;
use std::collections::BTreeMap;

/// Decodes the packets of a stream, one after the other.
pub struct Decoder {
    config: AudioConfig,
    /// Whether the packets describe the layout. It is not known before the first one then.
    layout_in_packets: bool,
    filterbank: Filterbank,
    noise: Noise,
    /// One for each channel, in the order of the layout.
    overlaps: Vec<Overlap>,
    /// The same for coupling channels, by their tag.
    coupling_overlaps: BTreeMap<u8, Overlap>,
}

impl Decoder {
    /// Makes a decoder for a stream with these settings. For ADTS they come from
    /// [`AdtsPacket::config`].
    pub fn new(config: AudioConfig) -> Self {
        let channels = config.layout.as_ref().map_or(0, Layout::channels);
        Decoder {
            layout_in_packets: config.layout.is_none(),
            config,
            filterbank: Filterbank::new(),
            noise: Noise::new(),
            overlaps: vec![Overlap::new(); channels],
            coupling_overlaps: BTreeMap::new(),
        }
    }

    /// Decodes a packet from a container such as MP4 or Matroska. It gives 1024 samples for each
    /// channel.
    ///
    /// The first frame only fades in, because every frame overlaps with the one before.
    pub fn decode(&mut self, packet: &[u8]) -> Result<Frame> {
        self.decode_block(&mut BitReader::new(packet))
    }

    /// Decodes a packet of an ADTS stream. Most have one frame, but there can be up to four.
    ///
    /// If the settings are not the same as before, the decoder starts again with the new ones.
    pub fn decode_adts(&mut self, packet: &AdtsPacket) -> Result<Vec<Frame>> {
        let config = packet.config()?;
        let same_layout = match &config.layout {
            None => self.layout_in_packets,
            layout => !self.layout_in_packets && *layout == self.config.layout,
        };
        if config.sample_rate != self.config.sample_rate || !same_layout {
            *self = Decoder::new(config);
        }
        let mut bits = BitReader::new(packet.data);
        let mut frames = Vec::with_capacity(usize::from(packet.blocks));
        for _ in 0..packet.blocks {
            frames.push(self.decode_block(&mut bits)?);
            if packet.checksum && packet.blocks > 1 {
                bits.skip(16)?;
            }
        }
        Ok(frames)
    }

    fn decode_block(&mut self, bits: &mut BitReader) -> Result<Frame> {
        let bands = bands(self.config.rate_index);
        let mut channels = Slots::new(self.config.layout.as_ref());
        let mut couplings = Vec::new();
        loop {
            match bits.bits(3)? {
                0 => {
                    let tag = bits.bits(4)? as u8;
                    let mut channel = Channel::read(bits, bands, None)?;
                    add_noise(&mut channel, &mut self.noise);
                    channels.add_single(ElementKind::Single, tag, channel)?;
                }
                1 => {
                    let tag = bits.bits(4)? as u8;
                    let mut shared = None;
                    if bits.flag()? {
                        let arrangement = Arrangement::read(bits, bands)?;
                        let mask = read_mask(bits, &arrangement)?;
                        shared = Some((arrangement, mask));
                    }
                    let arrangement = shared.as_ref().map(|(arrangement, _)| arrangement);
                    let mut left = Channel::read(bits, bands, arrangement)?;
                    let mut right = Channel::read(bits, bands, arrangement)?;
                    let mask = shared.as_ref().map(|(_, mask)| mask.as_slice());
                    join(&mut left, &mut right, mask, &mut self.noise);
                    channels.add_pair(tag, left, right)?;
                }
                2 => {
                    let mut coupling = Coupling::read(bits, bands)?;
                    add_noise(&mut coupling.channel, &mut self.noise);
                    couplings.push(coupling);
                }
                3 => {
                    let tag = bits.bits(4)? as u8;
                    let mut channel = Channel::read(bits, bands, None)?;
                    add_noise(&mut channel, &mut self.noise);
                    channels.add_single(ElementKind::LowFrequency, tag, channel)?;
                }
                4 => {
                    // Data that have nothing to do with the sound
                    bits.skip(4)?;
                    let align = bits.flag()?;
                    let mut size = bits.size(8)?;
                    if size == 255 {
                        size += bits.size(8)?;
                    }
                    if align {
                        bits.align();
                    }
                    bits.skip(8 * size)?;
                }
                5 => {
                    let layout = Layout::read(bits)?;
                    // Settings that came before the packets are more reliable.
                    if self.layout_in_packets && self.config.layout.as_ref() != Some(&layout) {
                        if !channels.is_empty() {
                            return Err(DecodeError::Invalid("the layout comes after the sound"));
                        }
                        self.overlaps = vec![Overlap::new(); layout.channels()];
                        channels = Slots::new(Some(&layout));
                        self.config.layout = Some(layout);
                    }
                }
                6 => {
                    let mut size = bits.size(4)?;
                    if size == 15 {
                        size = 14 + bits.size(8)?;
                    }
                    bits.skip(8 * size)?;
                }
                _ => break,
            }
        }
        bits.align();
        self.finish(channels, couplings)
    }

    /// Makes the sound from the spectra.
    fn finish(&mut self, mut slots: Slots, mut couplings: Vec<Coupling>) -> Result<Frame> {
        if slots.is_empty() {
            return Err(DecodeError::Invalid("a packet has no sound"));
        }
        slots.fill_pairs();

        let mut coupling_samples = Vec::with_capacity(couplings.len());
        for coupling in &mut couplings {
            let channel = &mut coupling.channel;
            if let Some(shaping) = &channel.shaping {
                shaping.apply(&mut channel.spectrum);
            }
            coupling_samples.push(match coupling.stage {
                Stage::Samples => {
                    let overlap =
                        self.coupling_overlaps.entry(coupling.tag).or_insert_with(Overlap::new);
                    let Arrangement { sequence, shape, .. } = channel.arrangement;
                    self.filterbank.run(&channel.spectrum, sequence, shape, overlap)
                }
                _ => Vec::new(),
            });
        }
        // The coupling channels that are added to a channel, with their samples
        let added = |stage: Stage, place: Option<(ElementKind, u8, usize)>| {
            let all = couplings.iter().zip(&coupling_samples);
            all.filter(move |(coupling, _)| coupling.stage == stage).flat_map(
                move |(coupling, samples)| {
                    let targets = coupling.targets.iter();
                    targets
                        .filter(move |t| place == Some((t.kind, t.tag, t.side)))
                        .map(move |&target| (coupling, target, samples))
                },
            )
        };

        let mut channels: Vec<(Speaker, Vec<f32>)> = Vec::with_capacity(slots.channels.len());
        let sources = slots.speakers.iter().zip(&mut slots.channels).zip(&mut self.overlaps);
        for (((&speaker, channel), overlap), &place) in sources.zip(&slots.places) {
            let mut samples = match channel {
                Some(Source::Stored(channel)) => {
                    for (coupling, target, _) in added(Stage::BeforeShaping, place) {
                        coupling.add_to_spectrum(target, &mut channel.spectrum);
                    }
                    if let Some(shaping) = &channel.shaping {
                        shaping.apply(&mut channel.spectrum);
                    }
                    for (coupling, target, _) in added(Stage::AfterShaping, place) {
                        coupling.add_to_spectrum(target, &mut channel.spectrum);
                    }
                    let Arrangement { sequence, shape, .. } = channel.arrangement;
                    let mut samples =
                        self.filterbank.run(&channel.spectrum, sequence, shape, overlap);
                    for (coupling, target, source) in added(Stage::Samples, place) {
                        coupling.add_to_samples(target, source, &mut samples);
                    }
                    samples
                }
                Some(Source::SameAsLeft) => channels.last().map(|last| last.1.clone()).unwrap(),
                None => {
                    // The channel is silent. Only the end of the last block is left.
                    let (sequence, shape) = Default::default();
                    self.filterbank.run(&[0.0; BLOCK], sequence, shape, overlap)
                }
            };
            if !matches!(channel, Some(Source::SameAsLeft)) {
                // The format has the loudest sample at 32768.
                samples.iter_mut().for_each(|sample| *sample /= 32768.0);
            }
            channels.push((speaker, samples));
        }
        channels.sort_by_key(|channel| channel.0);
        let (speakers, channels) = channels.into_iter().unzip();
        Ok(Frame::new(self.config.sample_rate, speakers, channels))
    }
}

enum Source {
    Stored(Channel),
    /// A pair for which there was only one channel.
    SameAsLeft,
}

/// The channels of a packet, in the order of the layout.
struct Slots {
    speakers: Vec<Speaker>,
    /// For each element of the layout: what it is, and the position of its first channel.
    elements: Vec<(ElementKind, Option<u8>, usize)>,
    channels: Vec<Option<Source>>,
    /// The kind and tag of the element each channel came from, and 1 for the right one of a pair.
    places: Vec<Option<(ElementKind, u8, usize)>>,
}

impl Slots {
    fn new(layout: Option<&Layout>) -> Self {
        let mut slots = Slots {
            speakers: Vec::new(),
            elements: Vec::new(),
            channels: Vec::new(),
            places: Vec::new(),
        };
        for element in layout.iter().flat_map(|layout| &layout.elements) {
            slots.elements.push((element.kind, element.tag, slots.channels.len()));
            for &speaker in &element.speakers[..element.channels()] {
                slots.speakers.push(speaker);
                slots.channels.push(None);
                slots.places.push(None);
            }
        }
        slots
    }

    fn is_empty(&self) -> bool {
        self.channels.iter().all(Option::is_none)
    }

    /// Where the first channel of an element goes.
    fn find(&self, kind: ElementKind, tag: u8) -> Option<usize> {
        let mut free = self.elements.iter().filter(|&&(other, other_tag, position)| {
            other == kind
                && other_tag.is_none_or(|other| other == tag)
                && self.channels[position].is_none()
        });
        free.next().map(|element| element.2)
    }

    fn add_single(&mut self, kind: ElementKind, tag: u8, channel: Channel) -> Result<()> {
        // Some files have single channels where there should be a pair.
        let part_of_pair = || {
            let mut pairs =
                self.elements.iter().filter(|e| e.0 == ElementKind::Pair && e.1.is_none());
            pairs.find_map(|e| (e.2..e.2 + 2).find(|&i| self.channels[i].is_none()))
        };
        let position = self
            .find(kind, tag)
            .or_else(|| if kind == ElementKind::Single { part_of_pair() } else { None })
            .ok_or(TOO_MANY)?;
        self.channels[position] = Some(Source::Stored(channel));
        self.places[position] = Some((kind, tag, 0));
        Ok(())
    }

    fn add_pair(&mut self, tag: u8, left: Channel, right: Channel) -> Result<()> {
        let position = self.find(ElementKind::Pair, tag).ok_or(TOO_MANY)?;
        self.channels[position] = Some(Source::Stored(left));
        self.channels[position + 1] = Some(Source::Stored(right));
        self.places[position] = Some((ElementKind::Pair, tag, 0));
        self.places[position + 1] = Some((ElementKind::Pair, tag, 1));
        Ok(())
    }

    /// Uses the left channel of a pair for both sides if the right one is missing.
    fn fill_pairs(&mut self) {
        for &(kind, _, position) in &self.elements {
            if kind == ElementKind::Pair
                && self.channels[position].is_some()
                && self.channels[position + 1].is_none()
            {
                self.channels[position + 1] = Some(Source::SameAsLeft);
            }
        }
    }
}

const TOO_MANY: DecodeError = DecodeError::Invalid("a channel is not in the layout");
