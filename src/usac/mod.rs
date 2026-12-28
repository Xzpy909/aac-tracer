//! xHE-AAC, which is called USAC in the standard.
//!
//! It stores music like AAC does, with better coding for the numbers. For speech it has a second
//! part that works in another way. Each channel can change between both from packet to packet.

mod channel;
mod config;
mod numbers;
mod speech;
mod stereo;
mod surround;

pub(crate) use config::{Tools, UsacConfig};

use crate::bits::BitReader;
use crate::channel::Arrangement;
use crate::channels::{ElementKind, Speaker};
use crate::config::rate_index;
use crate::error::{DecodeError, Result};
use crate::filterbank::{Filterbank, BLOCK};
use crate::frame::Frame;
use crate::highs::sound::Space;
use crate::highs::Highs;
use crate::subbands::{Subbands, BANDS};
use crate::tables::bands::{bands, Bands};
use channel::{read_shaping, Channel, ShapingData};
use config::{read_long, Part};
use speech::Tools as SpeechTools;
use std::f32::consts::FRAC_1_SQRT_2;
use stereo::Stereo;
use surround::Surround;

/// Decodes the packets of an xHE-AAC stream.
pub(crate) struct Usac {
    config: UsacConfig,
    filterbank: Filterbank,
    bands: &'static Bands,
    /// One for each element of the layout.
    elements: Vec<State>,
    /// Is there when the stream has high frequencies.
    highs: Option<(Subbands, Space)>,
    speech: SpeechTools,
    /// Whether the last packet was good. If not, the next one has to be independent.
    ready: bool,
}

/// What an element keeps from one packet to the next.
struct State {
    channels: Vec<channel::State>,
    stereo: stereo::State,
    highs: Option<Highs>,
    /// Is there when both channels are made from one.
    surround: Option<Surround>,
}

/// The packets before, which can be repeated in one from which the stream can start.
struct Earlier {
    /// The settings from here on. A stream can change them.
    config: UsacConfig,
    packets: Vec<Vec<u8>>,
}

impl Usac {
    pub fn new(config: UsacConfig) -> Self {
        // Smaller blocks have the bands of a higher rate, so that they are as wide in time and
        // frequency.
        let bands_rate = u64::from(config.core_rate) * BLOCK as u64 / config.block as u64;
        let mut usac = Usac {
            filterbank: Filterbank::new(config.block),
            bands: bands(rate_index(bands_rate as u32), config.block),
            elements: Vec::new(),
            highs: config.form().map(|form| (Subbands::new(form.low_bands), Space::new(form))),
            speech: SpeechTools::new(config.block),
            ready: false,
            config,
        };
        usac.restart();
        usac
    }

    /// Forgets everything about earlier packets.
    fn restart(&mut self) {
        let form = self.config.form();
        let new = |part: &Part| {
            let Part::Channels { kind, surround, .. } = part else { return None };
            let channels = match surround {
                Some(settings) if settings.rest.is_none() => 1,
                _ => 1 + usize::from(*kind == ElementKind::Pair),
            };
            Some(State {
                channels: (0..channels)
                    .map(|side| channel::State::new(side, self.config.block))
                    .collect(),
                stereo: stereo::State::new(),
                highs: form.map(|form| Highs::new(channels, self.config.rate, BANDS, form)),
                surround: form.zip(*surround).map(|(form, settings)| Surround::new(settings, form)),
            })
        };
        self.elements = self.config.parts.iter().filter_map(new).collect();
        self.ready = false;
    }

    pub fn decode(&mut self, packet: &[u8]) -> Result<Frame> {
        let earlier = self.read_earlier(packet);
        if earlier.is_err() {
            self.restart();
        }
        if let Some(earlier) = earlier? {
            if earlier.config != self.config {
                *self = Usac::new(earlier.config);
            }
            if !self.ready {
                // Without them the sound would only fade in.
                for packet in &earlier.packets {
                    let _ = self.decode_alone(packet);
                }
            }
        }
        self.decode_alone(packet)
    }

    /// Reads the packets that are repeated in this one, if there are any.
    fn read_earlier(&self, packet: &[u8]) -> Result<Option<Earlier>> {
        let Some(&Part::Extension { earlier: true, usual_size, divided }) =
            self.config.parts.first()
        else {
            return Ok(None);
        };
        let mut bits = BitReader::new(packet);
        let independent = bits.flag()?;
        let size = read_extension_size(&mut bits, usual_size, divided)?;
        if !independent || size == 0 {
            return Ok(None);
        }
        let size = read_long(&mut bits, [4, 4, 8])?;
        let config = UsacConfig::read(&mut BitReader::new(&bits.bytes(size)?))?;
        bits.skip(2)?; // whether to fade from the old settings to the new ones
        let count = read_long(&mut bits, [2, 4, 0])?;
        let packets = (0..count).map(|_| {
            let size = read_long(&mut bits, [16, 16, 0])?;
            bits.bytes(size)
        });
        Ok(Some(Earlier { config, packets: packets.collect::<Result<_>>()? }))
    }

    /// Decodes a packet without a look at the ones repeated in it.
    fn decode_alone(&mut self, packet: &[u8]) -> Result<Frame> {
        let result = self.decode_parts(&mut BitReader::new(packet));
        self.ready = result.is_ok();
        if !self.ready {
            self.restart();
        }
        result
    }

    fn decode_parts(&mut self, bits: &mut BitReader) -> Result<Frame> {
        let independent = bits.flag()?;
        if !independent && !self.ready {
            return Err(DecodeError::Invalid("a packet needs the one before it, which is missing"));
        }
        let mut channels: Vec<(Speaker, Vec<f32>)> =
            Vec::with_capacity(self.config.layout.channels());
        let mut elements = self.config.layout.elements.iter().zip(&mut self.elements);
        for part in &self.config.parts {
            let (kind, noise, tools) = match *part {
                Part::Channels { kind, noise, ref highs, .. } => (kind, noise, highs.as_ref()),
                Part::Extension { usual_size, divided, .. } => {
                    let size = read_extension_size(bits, usual_size, divided)?;
                    bits.skip(8 * size)?;
                    continue;
                }
            };
            let (element, state) = elements.next().expect("the layout has all elements");
            let reader = Reader {
                bands: self.bands,
                filterbank: &self.filterbank,
                speech: &self.speech,
                rate: self.config.core_rate,
                noise,
                independent,
            };
            let sound = match kind {
                ElementKind::Pair if state.channels.len() == 2 => {
                    reader.read_pair(bits, state)?.into()
                }
                _ => {
                    let low = kind == ElementKind::LowFrequency;
                    vec![reader.read_single(bits, low, state)?]
                }
            };
            let sound = match (&mut self.highs, &mut state.highs) {
                (Some((filters, space)), Some(highs)) => {
                    if let Some(surround) = &mut state.surround {
                        read_highs(bits, tools, independent, highs, surround.high_channels())?;
                        surround.read(bits, independent)?;
                        let sound = make_sides(filters, space, highs, surround, sound);
                        channels.extend(element.speakers.into_iter().zip(sound));
                        continue;
                    }
                    read_highs(bits, tools, independent, highs, highs.channels())?;
                    let add = |(side, samples): (usize, Vec<f32>)| {
                        add_highs(filters, space, highs, side, &samples)
                    };
                    sound.into_iter().enumerate().map(add).collect()
                }
                _ => {
                    // The format has the loudest sample at 32768.
                    let mut sound = sound;
                    sound.iter_mut().flatten().for_each(|sample| *sample /= 32768.0);
                    sound
                }
            };
            channels.extend(element.speakers.into_iter().zip(sound));
        }
        channels.sort_by_key(|channel| channel.0);
        let (speakers, channels) = channels.into_iter().unzip();
        Ok(Frame::new(self.config.rate, speakers, channels))
    }
}

/// Reads how many bytes an extension has in this packet, up to where they start.
fn read_extension_size(bits: &mut BitReader, usual_size: usize, divided: bool) -> Result<usize> {
    if !bits.flag()? {
        return Ok(0);
    }
    let mut size = usual_size;
    if !bits.flag()? {
        size = bits.size(8)?;
        if size == 255 {
            size = 253 + bits.size(16)?;
        }
    }
    if size > 0 && divided {
        bits.skip(2)?; // whether the data start and end here
    }
    Ok(size)
}

fn read_highs(
    bits: &mut BitReader,
    tools: Option<&Tools>,
    independent: bool,
    highs: &mut Highs,
    channels: usize,
) -> Result<()> {
    match tools {
        Some(tools) => highs.read_usac(bits, channels, tools, independent),
        None => Ok(()), // the channel for low frequencies
    }
}

/// Raises the rate of the samples and adds the high frequencies. The result is from -1 to 1.
fn add_highs(
    filters: &Subbands,
    space: &mut Space,
    highs: &mut Highs,
    side: usize,
    samples: &[f32],
) -> Vec<f32> {
    highs.split(side, filters, samples, space);
    let columns = highs.columns();
    let mut sound = vec![0.0; columns * BANDS];
    for (column, samples) in space.columns.iter().zip(sound.chunks_exact_mut(BANDS)) {
        highs.join(side, filters, column, samples);
    }
    sound
}

/// Makes two channels from one, and adds the high frequencies. The result is from -1 to 1.
fn make_sides(
    filters: &Subbands,
    space: &mut Space,
    highs: &mut Highs,
    surround: &mut Surround,
    mut sound: Vec<Vec<f32>>,
) -> Vec<Vec<f32>> {
    let rest = surround.rest();
    if let ([left, right], Some(true)) = (&mut sound[..], rest.map(|rest| rest.sides)) {
        for (left, right) in left.iter_mut().zip(right) {
            let (a, b) = (*left, *right);
            (*left, *right) = ((a + b) * FRAC_1_SQRT_2, (a - b) * FRAC_1_SQRT_2);
        }
    }
    let highs_last = rest.is_some_and(|rest| rest.highs_last);
    let mut low = |channel: usize, space: &mut Space, surround: &mut Surround| {
        highs.split_low(channel, filters, &sound[channel], space);
        surround.delay(channel, space.new_low())
    };
    let rest = rest.map(|_| low(1, space, surround));
    if highs_last {
        let mix = low(0, space, surround);
        surround.split(&mix, rest.as_deref());
        for side in 0..2 {
            surround.take_low(side, space.new_low());
            highs.add_highs(side, space);
            surround.replace(side, &space.columns);
        }
    } else {
        highs.split(0, filters, &sound[0], space);
        surround.split(&space.columns, rest.as_deref());
    }
    (0..2).map(|side| surround.sound(side, filters)).collect()
}

/// How to read the channels of an element.
struct Reader<'a> {
    bands: &'static Bands,
    filterbank: &'a Filterbank,
    speech: &'a SpeechTools,
    rate: u32,
    noise: bool,
    independent: bool,
}

impl Reader<'_> {
    fn read_channel(
        &self,
        bits: &mut BitReader,
        shared: Option<Arrangement>,
        shaping: ShapingData,
        state: &mut channel::State,
    ) -> Result<Channel> {
        Channel::read(bits, self.bands, self.noise, self.independent, shared, shaping, state)
    }

    /// Gives the samples of a single channel.
    fn read_single(&self, bits: &mut BitReader, low: bool, state: &mut State) -> Result<Vec<f32>> {
        let state = &mut state.channels[0];
        let speech = !low && bits.flag()?;
        self.read_alone(bits, speech, !low, state)
    }

    /// Gives the samples of a channel that does not depend on another one.
    fn read_alone(
        &self,
        bits: &mut BitReader,
        speech: bool,
        can_shape: bool,
        state: &mut channel::State,
    ) -> Result<Vec<f32>> {
        if speech {
            return state.read_speech(bits, self.speech, self.independent, self.rate);
        }
        let shaping = match can_shape && bits.flag()? {
            true => ShapingData::Following,
            false => ShapingData::Missing,
        };
        let mut channel = self.read_channel(bits, None, shaping, state)?;
        shape(&mut channel);
        Ok(state.sound(self.filterbank, self.speech, &channel))
    }

    /// Gives the samples of both channels of a pair.
    fn read_pair(&self, bits: &mut BitReader, state: &mut State) -> Result<[Vec<f32>; 2]> {
        let speech = [bits.flag()?, bits.flag()?];
        let [left_state, right_state] = &mut state.channels[..] else {
            unreachable!("a pair has two channels");
        };
        if speech != [false; 2] {
            state.stereo = stereo::State::new();
            return Ok([
                self.read_alone(bits, speech[0], true, left_state)?,
                self.read_alone(bits, speech[1], true, right_state)?,
            ]);
        }
        let with_shaping = bits.flag()?;
        let mut arrangements = [None, None];
        // How the channels depend on each other, with an arrangement that has the bands of both
        let mut stereo = None;
        if bits.flag()? {
            let left = Arrangement::read_usac(bits, self.bands, left_state.sequence)?;
            let mut right = left.clone();
            if !bits.flag()? {
                right.read_count(bits)?;
            }
            let both = if left.bands > right.bands { left.clone() } else { right.clone() };
            let how = Stereo::read(bits, &both, self.independent, &mut state.stereo)?;
            stereo = Some((both, how));
            arrangements = [Some(left), Some(right)];
        } else {
            state.stereo.forget_factors();
        }

        let mut shaping = [ShapingData::Missing, ShapingData::Missing];
        let mut shape_last = false;
        if with_shaping {
            let same = stereo.is_some() && bits.flag()?;
            shape_last = bits.flag()?;
            if let (true, [Some(left), Some(right)]) = (same, &arrangements) {
                // The filters are stored once, but each channel limits them to its own bands.
                let mut again = bits.clone();
                shaping[0] = ShapingData::Known(read_shaping(bits, left, self.bands)?);
                shaping[1] = ShapingData::Known(read_shaping(&mut again, right, self.bands)?);
            } else if bits.flag()? {
                shaping = [ShapingData::Following, ShapingData::Following];
            } else {
                shaping[usize::from(bits.flag()?)] = ShapingData::Following;
            }
        }
        let before = left_state.shape();
        let [left, right] = arrangements;
        let [left_shaping, right_shaping] = shaping;
        let mut left = self.read_channel(bits, left, left_shaping, left_state)?;
        let mut right = self.read_channel(bits, right, right_shaping, right_state)?;

        if !shape_last {
            shape(&mut left);
            shape(&mut right);
        }
        if let Some((arrangement, stereo)) = stereo {
            let (left, right) = (&mut left.spectrum, &mut right.spectrum);
            stereo.apply(&arrangement, before, &state.stereo, left, right);
        }
        if shape_last {
            shape(&mut left);
            shape(&mut right);
        }
        state.stereo.keep(&left, &right);
        Ok([
            left_state.sound(self.filterbank, self.speech, &left),
            right_state.sound(self.filterbank, self.speech, &right),
        ])
    }
}

fn shape(channel: &mut Channel) {
    if let Some(shaping) = &channel.shaping {
        shaping.apply(&mut channel.spectrum);
    }
}
