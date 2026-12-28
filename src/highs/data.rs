//! The part of a packet with the high frequencies of an element.

use super::bands::{Bands, Header, NOISE_BANDS};
use super::grid::Grid;
use super::predicted::Patterns;
use crate::bits::BitReader;
use crate::error::Result;
use crate::subbands::BANDS;
use crate::tables::trees::{self, Tree};

/// What a channel needs from the block before to read the next one.
#[derive(Clone)]
pub(crate) struct Previous {
    /// The last levels, for the fine bands.
    levels: [i32; BANDS],
    noise: [i32; NOISE_BANDS],
    /// How far it went on in the next block, in time steps.
    late: usize,
    /// The last pattern for predicted levels.
    pattern: usize,
}

impl Previous {
    pub fn new() -> Self {
        Previous { levels: [0; BANDS], noise: [0; NOISE_BANDS], late: 0, pattern: 0 }
    }
}

/// The high frequencies of a channel for one block.
pub(crate) struct Side {
    pub grid: Grid,
    /// The energy in each band, for each envelope.
    pub energies: Vec<Vec<f32>>,
    /// How much of the energy is noise, for each part and band. It is relative to the rest.
    pub noise: Vec<Vec<f32>>,
    /// How much the copied bands should lose their tones, from 0 to 3, for each noise band.
    pub whitening: Vec<u8>,
    /// Which fine bands get a tone.
    pub tones: Vec<bool>,
    /// How much each envelope follows the low frequencies in time, from 0 to 3.
    pub shapes: Vec<u8>,
    /// If the high frequencies are harmonics of the low ones, this is the pitch. It is 0 if the
    /// sound has none.
    pub pitch: Option<usize>,
    /// If it is there, it replaces `energies`.
    pub predicted: Option<Predicted>,
}

/// Levels that are predicted from those of the low frequencies.
pub(crate) struct Predicted {
    pub patterns: Patterns,
    /// The time step where new tones start.
    pub tone_start: Option<usize>,
}

/// The numbers of a channel in the form they have in the stream.
struct Numbers {
    /// Whether the steps are 3 dB, not 1.5 dB.
    coarse: bool,
    levels: Vec<Vec<i32>>,
    shapes: Vec<u8>,
    noise: Vec<Vec<i32>>,
}

/// Which numbers are given relative to the ones before in time, not to the next lower band.
struct Directions {
    levels: Vec<bool>,
    noise: Vec<bool>,
}

/// The balance of a pair is stored with an offset, so that it is never below 0.
const CENTER: i32 = 12;

/// How the data are stored.
#[derive(Clone, Copy)]
pub(crate) enum Flavor {
    Plain,
    /// The one of AAC ELD. The blocks have so many time steps.
    LowDelay(usize),
    Usac(UsacForm),
}

/// What is different in xHE-AAC.
#[derive(Clone, Copy)]
pub(crate) struct UsacForm {
    /// The packet does not depend on the ones before.
    pub independent: bool,
    /// There is a flag for how the high frequencies are made.
    pub stretched: bool,
    /// There is a flag for each envelope that says if it is shaped in time.
    pub shaped: bool,
    /// How the levels of a single channel are predicted. With 0 the stream has them.
    pub predicted: usize,
}

/// Reads the data of a single channel, or of a pair if `previous` has two.
pub(crate) fn read_sides(
    bits: &mut BitReader,
    header: &Header,
    bands: &Bands,
    previous: &mut [Previous],
    flavor: Flavor,
) -> Result<Vec<Side>> {
    let usac = if let Flavor::Usac(form) = flavor { Some(form) } else { None };
    let read_grid = |bits: &mut BitReader| match flavor {
        Flavor::LowDelay(steps) => Grid::read_low_delay(bits, steps),
        _ => Grid::read(bits, usac.is_some()),
    };
    let pair = previous.len() == 2;
    if usac.is_none() && bits.flag()? {
        bits.skip(4 * previous.len())?;
    }
    let shared = pair && bits.flag()?;
    let prediction = usac.map_or(0, |usac| if pair { 0 } else { usac.predicted });
    let mut pitches = vec![None; previous.len()];
    if usac.is_some_and(|usac| usac.stretched) {
        pitches[0] = read_pitch(bits)?;
        if pair {
            pitches[1] = if shared { pitches[0] } else { read_pitch(bits)? };
        }
    }
    let mut grids = vec![if prediction > 0 {
        Grid::read_predicted(bits, previous[0].late)?
    } else {
        read_grid(bits)?
    }];
    if shared {
        grids.push(grids[0].clone());
    } else if pair {
        grids.push(read_grid(bits)?);
    }
    previous.iter_mut().zip(&grids).for_each(|(previous, grid)| previous.late = grid.late());
    let mut directions = Vec::new();
    for grid in &grids {
        // Without the packets before, the first ones cannot be relative to them.
        let from_time = usac.is_none_or(|usac| !usac.independent);
        let mut read = |count| {
            (0..count).map(|i| Ok((i > 0 || from_time) && bits.flag()?)).collect::<Result<Vec<_>>>()
        };
        let levels = read(if prediction > 0 { 0 } else { grid.envelopes() })?;
        directions.push(Directions { levels, noise: read(grid.noise_borders.len() - 1)? });
    }
    let mut whitening: Vec<Vec<u8>> = Vec::new();
    for i in 0..grids.len() {
        if i == 1 && shared {
            whitening.push(whitening[0].clone());
        } else {
            let modes = (1..bands.noise.len()).map(|_| Ok(bits.bits(2)? as u8));
            whitening.push(modes.collect::<Result<Vec<_>>>()?);
        }
    }

    let mut patterns = None;
    let mut numbers: Vec<Numbers> = grids
        .iter()
        .map(|grid| Numbers {
            coarse: grid.coarse.unwrap_or(header.coarse),
            levels: Vec::new(),
            shapes: vec![0; grid.envelopes()],
            noise: Vec::new(),
        })
        .collect();
    // Levels are read before noise. When the channels share their data, that is so for each one.
    let order: &[(usize, bool)] = match (pair, shared) {
        (false, _) => &[(0, false), (0, true)],
        (true, false) => &[(0, false), (1, false), (0, true), (1, true)],
        (true, true) => &[(0, false), (0, true), (1, false), (1, true)],
    };
    for &(i, noise) in order {
        let balance = shared && i == 1;
        let (previous, directions) = (&mut previous[i], &directions[i]);
        if noise {
            numbers[i].noise =
                read_noise(bits, bands.noise.len() - 1, balance, directions, &mut previous.noise)?;
        } else if let (Some(usac), 1..) = (usac, prediction) {
            let last = &mut previous.pattern;
            patterns = Some(Patterns::read(bits, prediction, usac.independent, last)?);
        } else {
            let form = LevelForm {
                coarse: numbers[i].coarse,
                balance,
                shaped: usac.is_some_and(|usac| usac.shaped),
            };
            (numbers[i].levels, numbers[i].shapes) =
                read_levels(bits, &grids[i], bands, form, directions, &mut previous.levels)?;
        }
    }

    let (mut tones, mut tone_start) = (Vec::new(), Some(0));
    for _ in 0..grids.len() {
        let count = bands.fine.len() - 1;
        tones.push(if bits.flag()? {
            let tones = (0..count).map(|_| bits.flag()).collect::<Result<Vec<_>>>()?;
            if prediction > 0 {
                const NEVER: usize = 31;
                tone_start = if bits.flag()? { Some(bits.size(5)?) } else { None };
                tone_start = tone_start.filter(|&step| step != NEVER);
            }
            tones
        } else {
            vec![false; count]
        });
    }

    let values = if shared { split_pair(&numbers) } else { numbers.iter().map(alone).collect() };
    let shapes = numbers.into_iter().map(|numbers| numbers.shapes);
    let mut predicted = patterns.map(|patterns| Predicted { patterns, tone_start });
    let parts = grids.into_iter().zip(whitening).zip(tones).zip(values).zip(shapes).zip(pitches);
    Ok(parts
        .map(|(((((grid, whitening), tones), (energies, noise)), shapes), pitch)| Side {
            grid,
            energies,
            noise,
            whitening,
            tones,
            shapes,
            pitch,
            predicted: predicted.take(),
        })
        .collect())
}

/// Reads whether the high frequencies are harmonics of the low ones, with the pitch.
fn read_pitch(bits: &mut BitReader) -> Result<Option<usize>> {
    if bits.flag()? {
        return Ok(None);
    }
    bits.skip(1)?; // for another method, which is slower
    Ok(Some(if bits.flag()? { bits.size(7)? } else { 0 }))
}

/// How the levels of a channel are stored.
struct LevelForm {
    coarse: bool,
    /// They are the balance of a pair.
    balance: bool,
    /// There is a flag after each envelope that says if it is shaped in time.
    shaped: bool,
}

fn read_levels(
    bits: &mut BitReader,
    grid: &Grid,
    bands: &Bands,
    form: LevelForm,
    directions: &Directions,
    previous: &mut [i32; BANDS],
) -> Result<(Vec<Vec<i32>>, Vec<u8>)> {
    let LevelForm { coarse, balance, shaped } = form;
    let (in_time, in_frequency): (&Tree, &Tree) = match (balance, coarse) {
        (false, false) => (trees::LEVEL_TIME, trees::LEVEL_FREQUENCY),
        (false, true) => (trees::COARSE_LEVEL_TIME, trees::COARSE_LEVEL_FREQUENCY),
        (true, false) => (trees::BALANCE_TIME, trees::BALANCE_FREQUENCY),
        (true, true) => (trees::COARSE_BALANCE_TIME, trees::COARSE_BALANCE_FREQUENCY),
    };
    let first_bits = 7 - u32::from(coarse) - u32::from(balance);
    let step = 1 + i32::from(balance);
    let mut envelopes = Vec::with_capacity(grid.envelopes());
    let mut shapes = Vec::with_capacity(grid.envelopes());
    for (&fine, &from_time) in grid.fine.iter().zip(&directions.levels) {
        let borders = bands.levels(fine);
        let mut levels: Vec<i32> = Vec::with_capacity(borders.len() - 1);
        // The position of the band in the fine bands
        let mut position = 0;
        for band in borders.windows(2) {
            let level = if from_time {
                previous[position] + step * bits.number(in_time)?
            } else {
                match levels.last() {
                    None => step * bits.bits(first_bits)? as i32,
                    Some(below) => below + step * bits.number(in_frequency)?,
                }
            };
            // Only damaged data can have more.
            let level = level.clamp(0, if coarse { 63 } else { 127 });
            levels.push(level);
            while bands.fine[position] < band[1] {
                previous[position] = level;
                position += 1;
            }
        }
        shapes.push(if shaped && bits.flag()? { bits.bits(2)? as u8 } else { 0 });
        envelopes.push(levels);
    }
    Ok((envelopes, shapes))
}

fn read_noise(
    bits: &mut BitReader,
    bands: usize,
    balance: bool,
    directions: &Directions,
    previous: &mut [i32; NOISE_BANDS],
) -> Result<Vec<Vec<i32>>> {
    let (in_time, in_frequency) = if balance {
        (trees::NOISE_BALANCE_TIME, trees::COARSE_BALANCE_FREQUENCY)
    } else {
        (trees::NOISE_LEVEL_TIME, trees::COARSE_LEVEL_FREQUENCY)
    };
    let step = 1 + i32::from(balance);
    let mut parts = Vec::with_capacity(directions.noise.len());
    for &from_time in &directions.noise {
        for i in 0..bands {
            let level = if from_time {
                previous[i] + step * bits.number(in_time)?
            } else if i == 0 {
                step * bits.bits(5)? as i32
            } else {
                previous[i - 1] + step * bits.number(in_frequency)?
            };
            previous[i] = level.clamp(0, 63);
        }
        parts.push(previous[..bands].to_vec());
    }
    Ok(parts)
}

type Values = (Vec<Vec<f32>>, Vec<Vec<f32>>);

/// The energies and the noise of a channel that has its own data.
fn alone(numbers: &Numbers) -> Values {
    let per_step = if numbers.coarse { 1.0 } else { 0.5 };
    let convert = |lists: &[Vec<i32>], value: &dyn Fn(f32) -> f32| {
        lists.iter().map(|list| list.iter().map(|&n| value(n as f32)).collect()).collect()
    };
    (
        convert(&numbers.levels, &|level| (level * per_step + 6.0).exp2()),
        convert(&numbers.noise, &|level| (6.0 - level).exp2()),
    )
}

/// The same for two channels that have their sum and their balance.
fn split_pair(numbers: &[Numbers]) -> Vec<Values> {
    let per_step = if numbers[0].coarse { 1.0 } else { 0.5 };
    let (sums, balances) = (alone(&numbers[0]), &numbers[1]);
    let split = |sums: &[Vec<f32>], balances: &[Vec<i32>], per_step: f32, sign: f32| {
        let lists = sums.iter().zip(balances).map(|(sums, balances)| {
            let values = sums.iter().zip(balances).map(|(&sum, &balance)| {
                let offset = balance as f32 * per_step - CENTER as f32;
                2.0 * sum / (1.0 + (sign * offset).exp2())
            });
            values.collect()
        });
        lists.collect()
    };
    let side = |sign| {
        (
            split(&sums.0, &balances.levels, per_step, sign),
            split(&sums.1, &balances.noise, 1.0, sign),
        )
    };
    vec![side(-1.0), side(1.0)]
}
