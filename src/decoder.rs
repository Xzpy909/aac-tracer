//! Goes through the elements of a packet.

use crate::adts::AdtsPacket;
use crate::bits::BitReader;
use crate::channel::{Arrangement, Channel};
use crate::channels::{ElementKind, Layout, Speaker};
use crate::config::{AudioConfig, HighsConfig};
use crate::coupling::{Coupling, Stage};
use crate::error::{DecodeError, Result};
use crate::filterbank::{Filterbank, Overlap, BLOCK};
use crate::frame::Frame;
use crate::highs::sound::{Form, Space, COLUMNS};
use crate::highs::Highs;
use crate::parametric::Parametric;
use crate::prediction::{add_bands, Prediction, Predictor, Profile};
use crate::stereo::{add_noise, join, read_mask, split_middle, Noise};
use crate::subbands::{JoinHistory, Subbands, BANDS, LOW_BANDS};
use crate::tables::bands::{bands, Bands};
use crate::usac::Usac;
use std::collections::BTreeMap;
use std::fmt;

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
    /// For AAC Main: one for each channel, by the number and the tag of the element, and the side.
    predictors: BTreeMap<(u32, u8, usize), Predictor>,
    /// What HE-AAC adds. It is there from the first packet that has high frequencies.
    extended: Option<Extended>,
    /// Decodes xHE-AAC. Most of the rest is not used then.
    usac: Option<Usac>,
}

impl fmt::Debug for Decoder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Decoder").field("config", &self.config).finish_non_exhaustive()
    }
}

impl Decoder {
    /// Makes a decoder for a stream with these settings. For ADTS they come from
    /// [`AdtsPacket::config`].
    pub fn new(config: AudioConfig) -> Self {
        let channels = config.layout.as_ref().map_or(0, Layout::channels);
        let bands = |doubled| if doubled { BANDS } else { LOW_BANDS };
        let extended = match config.highs {
            HighsConfig::Present { doubled, stereo } => {
                Some(Extended::new(config.sample_rate, bands(doubled), stereo, Form::DOUBLE))
            }
            HighsConfig::LowDelay { doubled, .. } => {
                let form = Form::for_low_delay(config.block);
                Some(Extended::new(config.sample_rate, bands(doubled), false, form))
            }
            _ => None,
        };
        let filterbank = match config.profile {
            Profile::LowDelay => Filterbank::low_delay(config.block, false),
            Profile::EnhancedLowDelay => Filterbank::low_delay(config.block, true),
            _ => Filterbank::new(BLOCK),
        };
        Decoder {
            extended,
            layout_in_packets: config.layout.is_none(),
            noise: Noise::new(),
            overlaps: vec![filterbank.overlap(config.profile.history()); channels],
            filterbank,
            coupling_overlaps: BTreeMap::new(),
            predictors: BTreeMap::new(),
            usac: config.usac.as_ref().map(|usac| Usac::new(usac.clone())),
            config,
        }
    }

    /// Decodes a packet from a container such as MP4 or Matroska. It gives 1024 samples for each
    /// channel, or 2048 samples with twice the sample rate for HE-AAC. In xHE-AAC it can also be 768
    /// or 4096 samples. AAC LD gives 512 or 480 samples. AAC ELD does the same, or gives twice as many
    /// if it has high frequencies.
    ///
    /// Not every stream says at the start that it is HE-AAC. The number of samples, the sample
    /// rate and the number of channels can then change with the first packets.
    ///
    /// The first frame only fades in, because every frame overlaps with the one before. The same
    /// goes for the first frame after an error.
    ///
    /// In xHE-AAC, most packets need the ones before. After an error, they give errors until there
    /// is one that does not. The settings can change between two packets, and then the frames have
    /// another sample rate or other speakers.
    pub fn decode(&mut self, packet: &[u8]) -> Result<Frame> {
        match &mut self.usac {
            Some(usac) => usac.decode(packet),
            None => self.decode_block(&mut BitReader::new(packet)),
        }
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
        let same_format =
            config.profile == self.config.profile && config.sample_rate == self.config.sample_rate;
        if !same_format || !same_layout {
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
        let result = match self.config.profile {
            Profile::LowDelay | Profile::EnhancedLowDelay => self.decode_low_delay(bits),
            _ => self.decode_elements(bits),
        };
        if result.is_err() {
            // What is left from the block before does not fit to the one after.
            self.overlaps.fill(self.filterbank.overlap(self.config.profile.history()));
            self.coupling_overlaps.clear();
            self.predictors.clear();
        }
        result
    }

    /// Adds what AAC Main predicts for a channel.
    fn predict(&mut self, element: u32, tag: u8, side: usize, channel: &mut Channel) {
        if let Profile::Main { bands } = self.config.profile {
            let predictor =
                self.predictors.entry((element, tag, side)).or_insert_with(Predictor::new);
            predictor.run(channel, bands);
        }
    }

    fn decode_elements(&mut self, bits: &mut BitReader) -> Result<Frame> {
        let bands = bands(self.config.rate_index, BLOCK);
        let profile = self.config.profile;
        let mut channels = Slots::new(self.config.layout.as_ref());
        let mut couplings = Vec::new();
        if let Some(extended) = &mut self.extended {
            extended.clear();
        }
        // The element that came last: where its first channel is, and how many it has
        let mut last = None;
        loop {
            let element = bits.bits(3)?;
            match element {
                0 => {
                    let tag = bits.bits(4)? as u8;
                    let mut channel = Channel::read(bits, bands, profile, None)?;
                    self.predict(element, tag, 0, &mut channel);
                    add_noise(&mut channel, &mut self.noise);
                    last = Some((channels.add_single(ElementKind::Single, tag, channel)?, 1));
                }
                1 => {
                    let tag = bits.bits(4)? as u8;
                    let (mut left, mut right, mask) = read_pair(bits, bands, profile)?;
                    let mask = mask.as_deref();
                    if let Some(mask) = mask {
                        split_middle(&mut left, &mut right, mask);
                    }
                    self.predict(element, tag, 0, &mut left);
                    self.predict(element, tag, 1, &mut right);
                    join(&mut left, &mut right, mask, &mut self.noise);
                    last = Some((channels.add_pair(tag, left, right)?, 2));
                }
                2 => {
                    let mut coupling = Coupling::read(bits, bands, profile)?;
                    self.predict(element, coupling.tag, 0, &mut coupling.channel);
                    add_noise(&mut coupling.channel, &mut self.noise);
                    couplings.push(coupling);
                    last = None;
                }
                3 => {
                    let tag = bits.bits(4)? as u8;
                    let mut channel = Channel::read(bits, bands, profile, None)?;
                    self.predict(element, tag, 0, &mut channel);
                    add_noise(&mut channel, &mut self.noise);
                    channels.add_single(ElementKind::LowFrequency, tag, channel)?;
                    last = None;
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
                        let overlap = self.filterbank.overlap(profile.history());
                        self.overlaps = vec![overlap; layout.channels()];
                        if let Some(extended) = &mut self.extended {
                            extended.highs.clear();
                        }
                        channels = Slots::new(Some(&layout));
                        self.config.layout = Some(layout);
                    }
                }
                6 => {
                    let mut size = bits.size(4)?;
                    if size == 15 {
                        size = 14 + bits.size(8)?;
                    }
                    let mut content = bits.clone();
                    bits.skip(8 * size)?;
                    // High frequencies belong to the element before them.
                    let kind = if size > 0 { content.bits(4)? } else { 0 };
                    if let (13 | 14, Some((position, count))) = (kind, last.take()) {
                        if self.config.highs != HighsConfig::Missing {
                            let rate = self.config.sample_rate;
                            let extended = self.extended.get_or_insert_with(|| {
                                Extended::new(rate, BANDS, false, Form::DOUBLE)
                            });
                            extended.read(position, count, content, kind == 14);
                        }
                    }
                }
                _ => break,
            }
        }
        bits.align();
        self.finish(channels, couplings)
    }

    /// Does the same for AAC LD and AAC ELD. The elements have the order of the layout.
    fn decode_low_delay(&mut self, bits: &mut BitReader) -> Result<Frame> {
        let bands = bands(self.config.rate_index, self.config.block);
        let profile = self.config.profile;
        let layout = self.config.layout.as_ref();
        let mut channels = Slots::new(layout);
        for element in layout.iter().flat_map(|layout| &layout.elements) {
            let tag = match profile {
                Profile::LowDelay => bits.bits(4)? as u8,
                _ => element.tag.unwrap_or(0),
            };
            if element.kind == ElementKind::Pair {
                let (mut left, mut right, mask) = read_pair(bits, bands, profile)?;
                if let Some(mask) = &mask {
                    split_middle(&mut left, &mut right, mask);
                }
                join(&mut left, &mut right, mask.as_deref(), &mut self.noise);
                channels.add_pair(tag, left, right)?;
            } else {
                let mut channel = Channel::read(bits, bands, profile, None)?;
                add_noise(&mut channel, &mut self.noise);
                channels.add_single(element.kind, tag, channel)?;
            }
        }
        if let Some(extended) = &mut self.extended {
            extended.read_low_delay(&channels, bits, &self.config.highs);
        }
        self.finish(channels, Vec::new())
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
            if coupling.stage == Stage::Samples {
                let new = || self.filterbank.overlap(self.config.profile.history());
                let overlap = self.coupling_overlaps.entry(coupling.tag).or_insert_with(new);
                add_earlier_sound(&self.filterbank, channel, overlap, self.config.profile);
            }
            if let Some(shaping) = &channel.shaping {
                shaping.apply(&mut channel.spectrum);
            }
            coupling_samples.push(match coupling.stage {
                Stage::Samples => {
                    let overlap = self
                        .coupling_overlaps
                        .get_mut(&coupling.tag)
                        .expect("the overlap was just made");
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
        let only_one = slots.channels.len() == 1;
        let sources = slots.speakers.iter().zip(&mut slots.channels).zip(&mut self.overlaps);
        for (position, (((&(mut speaker), channel), overlap), &place)) in
            sources.zip(&slots.places).enumerate()
        {
            let mut samples = match channel {
                Some(Source::Stored(channel)) => {
                    for (coupling, target, _) in added(Stage::BeforeShaping, place) {
                        coupling.add_to_spectrum(target, &mut channel.spectrum);
                    }
                    add_earlier_sound(&self.filterbank, channel, overlap, self.config.profile);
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
            if matches!(channel, Some(Source::SameAsLeft)) {
                channels.push((speaker, samples));
                continue;
            }
            if let Some(extended) = &mut self.extended {
                let side = place.map_or(0, |place| place.2);
                let one = only_one && speaker == Speaker::FrontCenter;
                let (left, right) = extended.run(position, side, &samples, one);
                if let Some(right) = right {
                    channels.push((Speaker::FrontRight, right));
                    speaker = Speaker::FrontLeft;
                }
                samples = left;
            } else {
                // The format has the loudest sample at 32768.
                samples.iter_mut().for_each(|sample| *sample /= 32768.0);
            }
            channels.push((speaker, samples));
        }
        channels.sort_by_key(|channel| channel.0);
        let (speakers, channels) = channels.into_iter().unzip();
        let ratio = self.extended.as_ref().map_or(1, |extended| extended.bands / LOW_BANDS);
        Ok(Frame::new(self.config.sample_rate * ratio as u32, speakers, channels))
    }
}

/// Reads the channels of a pair. If they have the same arrangement, it also gives the bands in which
/// they depend on each other.
fn read_pair(
    bits: &mut BitReader,
    bands: &'static Bands,
    profile: Profile,
) -> Result<(Channel, Channel, Option<Vec<bool>>)> {
    // The arrangement is always shared in AAC ELD.
    if profile != Profile::EnhancedLowDelay && !bits.flag()? {
        let mut read = || Channel::read(bits, bands, profile, None);
        return Ok((read()?, read()?, None));
    }
    let (mut left, predicted) = Arrangement::read_shared(bits, bands, profile)?;
    let mut right = left.clone();
    // In AAC LD, the prediction of each channel is right in front of it.
    let apart = predicted && profile == Profile::LowDelay;
    if predicted && !apart {
        left.prediction = Prediction::read(bits, profile, left.bands)?;
        right.prediction = match profile {
            Profile::LongTerm => Prediction::read(bits, profile, right.bands)?,
            _ => left.prediction,
        };
    }
    let mask = read_mask(bits, &left)?;
    let mut read = |mut arrangement: Arrangement| {
        if apart {
            arrangement.prediction = Prediction::read(bits, profile, arrangement.bands)?;
        }
        Channel::read(bits, bands, profile, Some(&arrangement))
    };
    Ok((read(left)?, read(right)?, Some(mask)))
}

/// Adds what AAC LTP predicts for a channel, before its noise shaping.
fn add_earlier_sound(
    filterbank: &Filterbank,
    channel: &mut Channel,
    overlap: &mut Overlap,
    profile: Profile,
) {
    let Prediction::Sound { lag, factor, used } = channel.arrangement.prediction else { return };
    let Arrangement { sequence, shape, .. } = channel.arrangement;
    overlap.lag = lag.unwrap_or(overlap.lag);
    // In AAC LD the lag starts at the last complete block.
    let lag = overlap.lag + if profile == Profile::LowDelay { filterbank.block() } else { 0 };
    let mut predicted = filterbank.predict(lag, factor, sequence, shape, overlap);
    // The coefficients are stored without the effect of the filters.
    if let Some(shaping) = &channel.shaping {
        shaping.undo(&mut predicted);
    }
    add_bands(&channel.arrangement, used, &predicted, &mut channel.spectrum);
}

/// The parts for HE-AAC.
struct Extended {
    core_rate: u32,
    form: Form,
    /// How many subbands the output has.
    bands: usize,
    filters: Subbands,
    space: Space,
    /// For each element, at the position of its first channel
    highs: BTreeMap<usize, Highs>,
    stereo: Option<(Parametric, JoinHistory)>,
}

impl Extended {
    fn new(core_rate: u32, bands: usize, stereo: bool, form: Form) -> Self {
        Extended {
            core_rate,
            form,
            bands,
            filters: match form.low_delay() {
                true => Subbands::low_delay(),
                false => Subbands::new(LOW_BANDS),
            },
            space: Space::new(form),
            highs: BTreeMap::new(),
            stereo: stereo.then(|| (Parametric::new(), JoinHistory::new(bands))),
        }
    }

    fn clear(&mut self) {
        self.highs.values_mut().for_each(Highs::clear);
    }

    /// The state of an element with at least so many channels.
    fn element(&mut self, position: usize, channels: usize) -> &mut Highs {
        let new = || Highs::new(channels, 2 * self.core_rate, self.bands, self.form);
        let highs = self.highs.entry(position).or_insert_with(new);
        if highs.channels() < channels {
            *highs = new();
        }
        highs
    }

    /// Reads the data for an element. If they are damaged, the low frequencies are still good, so
    /// the packet only has those.
    fn read(&mut self, position: usize, channels: usize, mut bits: BitReader, checksum: bool) {
        let highs = self.element(position, channels);
        if let Ok(Some(mut bits)) = highs.read(&mut bits, channels, checksum) {
            let bands = self.bands;
            let (stereo, _) =
                self.stereo.get_or_insert_with(|| (Parametric::new(), JoinHistory::new(bands)));
            // Without good data the stereo image stays as it is.
            let _ = stereo.read(&mut bits);
        }
    }

    /// Reads the data for all elements of a packet of AAC ELD.
    fn read_low_delay(&mut self, slots: &Slots, bits: &mut BitReader, config: &HighsConfig) {
        let HighsConfig::LowDelay { checksum, headers, .. } = config else { return };
        self.clear();
        let all = slots.elements.iter().filter(|element| element.0 != ElementKind::LowFrequency);
        for (&(kind, _, position), &header) in all.zip(headers) {
            let channels = if kind == ElementKind::Pair { 2 } else { 1 };
            let is_new = !self.highs.contains_key(&position);
            let highs = self.element(position, channels);
            // Without a good header there are only low frequencies. The packets can have another.
            let _ = if is_new { highs.change_header(header) } else { Ok(()) };
            if highs.read(bits, channels, *checksum).is_err() {
                // It is not known where the next element starts.
                break;
            }
        }
    }

    /// Adds the high frequencies to the samples of a channel. If it is the only one, it can give
    /// a second channel. The result is from -1 to 1.
    fn run(
        &mut self,
        position: usize,
        side: usize,
        samples: &[f32],
        only_one: bool,
    ) -> (Vec<f32>, Option<Vec<f32>>) {
        let bands = self.bands;
        self.element(position - side, side + 1);
        let highs = self.highs.get_mut(&(position - side)).expect("the element was just made");
        highs.split(side, &self.filters, samples, &mut self.space);
        let mut left = vec![0.0; self.form.columns() * bands];
        let columns = &self.space.columns;
        match &mut self.stereo {
            Some((stereo, history)) if only_one => {
                let mut right = vec![0.0; COLUMNS * bands];
                let mut parts = left.chunks_exact_mut(bands).zip(right.chunks_exact_mut(bands));
                stereo.split(columns, |a, b| {
                    let (left, right) = parts.next().expect("there is space for all columns");
                    highs.join(side, &self.filters, a, left);
                    self.filters.join(history, b, right);
                });
                (left, Some(right))
            }
            _ => {
                for (column, samples) in columns.iter().zip(left.chunks_exact_mut(bands)) {
                    highs.join(side, &self.filters, column, samples);
                }
                (left, None)
            }
        }
    }
}

enum Source {
    Stored(Box<Channel>),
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

    /// Gives the position of the channel.
    fn add_single(&mut self, kind: ElementKind, tag: u8, channel: Channel) -> Result<usize> {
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
        self.channels[position] = Some(Source::Stored(Box::new(channel)));
        self.places[position] = Some((kind, tag, 0));
        Ok(position)
    }

    /// Gives the position of the left channel.
    fn add_pair(&mut self, tag: u8, left: Channel, right: Channel) -> Result<usize> {
        let position = self.find(ElementKind::Pair, tag).ok_or(TOO_MANY)?;
        self.channels[position] = Some(Source::Stored(Box::new(left)));
        self.channels[position + 1] = Some(Source::Stored(Box::new(right)));
        self.places[position] = Some((ElementKind::Pair, tag, 0));
        self.places[position + 1] = Some((ElementKind::Pair, tag, 1));
        Ok(position)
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
