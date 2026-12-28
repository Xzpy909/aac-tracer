//! Reads the values of the stereo image from a packet.

use super::{Settings, Shaping, FINEST};
use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::tables::surround::{self as codes, LongTree, PairTrees};

/// One value for each band.
pub(super) type Values = [i8; FINEST];

/// What a packet has.
#[derive(Default)]
pub(super) struct Data {
    pub sets: Vec<Set>,
    pub smooth_phases: bool,
    /// Whether the changed sound of each side follows the loudness of the mix.
    pub shaped: [bool; 2],
    /// The loudness of each side in time, if it is stored.
    pub levels: [Option<Vec<f32>>; 2],
    /// The samples with a sudden sound. The number is how far it is turned, in eighths.
    pub sudden: Vec<Option<u8>>,
}

/// Values that are reached at one moment.
#[derive(Clone)]
pub(super) struct Set {
    /// The first sample after the values are reached.
    pub end: usize,
    /// How much louder the left side is than the right one, from -15 to 15.
    pub loudness: Values,
    /// How much both sides have in common, from 0 for everything to 7.
    pub coherence: Values,
    /// The phase between both sides, in 16 steps.
    pub phase: Values,
    pub coarse_phases: bool,
    /// The bands with slow changes, and how many samples these take.
    pub smooth: [bool; FINEST],
    pub smooth_length: f32,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Loudness,
    Coherence,
    Phase,
}

/// The last values of one kind.
#[derive(Clone, Copy)]
struct Last {
    values: Values,
    /// Whether they only have half of the steps.
    coarse: bool,
    /// The same for all sets of values that were stored in one packet, in their order. Packets with
    /// fewer sets keep the rest.
    stored_coarse: [bool; 9],
}

/// Reads packets, and keeps what the next one needs.
pub(super) struct Reader {
    /// How many columns of subbands a block has.
    columns: usize,
    last: [Last; 3],
    smooth: [bool; FINEST],
    smooth_length: f32,
}

/// How many bands have the same value.
fn read_width(bits: &mut BitReader) -> Result<usize> {
    Ok([1, 2, 5, 28][bits.size(2)?])
}

/// Where the groups of `width` bands start and end. If they do not fit, the first ones have fewer
/// bands.
fn groups(bands: usize, width: usize) -> impl Iterator<Item = std::ops::Range<usize>> {
    let count = bands.div_ceil(width);
    let missing = count * width - bands;
    let start = move |i: usize| i * width - (i * (missing / count) + i.min(missing % count));
    (0..count).map(move |i| start(i)..start(i + 1))
}

impl Reader {
    pub fn new(columns: usize) -> Self {
        Reader { columns, last: [Last::ZERO; 3], smooth: [false; FINEST], smooth_length: 256.0 }
    }

    pub fn read(
        &mut self,
        bits: &mut BitReader,
        settings: &Settings,
        independent: bool,
    ) -> Result<Data> {
        let mut data = Data::default();
        let (mut free, mut count) = (false, 1);
        if settings.many_sets {
            free = bits.flag()?;
            count = bits.size(3)? + 1;
        }
        let columns = self.columns;
        let size = columns.trailing_zeros();
        let mut ends: Vec<usize> = Vec::with_capacity(count + 1);
        for i in 0..count {
            let end = if free { bits.size(size)? + 1 } else { columns * (i + 1) / count };
            if ends.last().is_some_and(|&last| last >= end) {
                return Err(DecodeError::Invalid("the stereo image goes back in time"));
            }
            ends.push(end);
        }
        let independent = independent || bits.flag()?;

        let bands = settings.bands();
        let mut values = |kind: Kind, bands: usize, bits: &mut BitReader| {
            let last = &mut self.last[kind as usize];
            read_values(bits, kind, bands, &ends, independent, last)
        };
        let loudness = values(Kind::Loudness, bands, bits)?;
        let coherence = values(Kind::Coherence, bands, bits)?;
        let mut phase = vec![([0; FINEST], false); count];
        if settings.with_phases && bits.flag()? {
            data.smooth_phases = bits.flag()?;
            phase = values(Kind::Phase, settings.phase_bands, bits)?;
        } else {
            self.last[Kind::Phase as usize].values = [0; FINEST];
        }

        for (i, &end) in ends.iter().enumerate() {
            let mode = if settings.many_sets { bits.bits(2)? } else { 0 };
            if mode >= 2 {
                self.smooth_length = [64.0, 128.0, 256.0, 512.0][bits.size(2)?];
            }
            match mode {
                0 => (self.smooth, self.smooth_length) = ([false; FINEST], 256.0),
                1 => {}
                2 => self.smooth = [true; FINEST],
                _ => {
                    let width = read_width(bits)?;
                    for group in groups(bands, width) {
                        self.smooth[group].fill(bits.flag()?);
                    }
                }
            }
            data.sets.push(Set {
                end,
                loudness: loudness[i].0,
                coherence: coherence[i].0,
                phase: phase[i].0,
                coarse_phases: phase[i].1,
                smooth: self.smooth,
                smooth_length: self.smooth_length,
            });
        }
        if let Some(last) = data.sets.last().filter(|last| last.end < columns) {
            data.sets.push(Set { end: columns, ..last.clone() });
        }

        if settings.shaping != Shaping::None && bits.flag()? {
            match settings.shaping {
                Shaping::Sudden => data.sudden = read_sudden(bits, columns)?,
                Shaping::Stored(steps) => {
                    let stored = [bits.flag()?, bits.flag()?];
                    for (levels, _) in data.levels.iter_mut().zip(stored).filter(|side| side.1) {
                        *levels = Some(read_levels(bits, columns, steps)?);
                    }
                }
                _ => data.shaped = [bits.flag()?, bits.flag()?],
            }
        }
        Ok(data)
    }
}

/// Reads the values of one kind for all sets, with whether they are coarse.
fn read_values(
    bits: &mut BitReader,
    kind: Kind,
    bands: usize,
    ends: &[usize],
    independent: bool,
    last: &mut Last,
) -> Result<Vec<(Values, bool)>> {
    let modes = ends.iter().map(|_| bits.bits(2)).collect::<Result<Vec<_>>>()?;
    let mut sets = Vec::with_capacity(ends.len());
    // The second one of two sets that are stored together.
    let mut next: Option<Last> = None;
    let mut first = true;
    let mut stored = 0;
    for &mode in &modes {
        if mode == 0 {
            *last = Last { stored_coarse: last.stored_coarse, ..Last::ZERO };
        } else if mode == 3 {
            *last = match next.take() {
                Some(set) => set,
                None => {
                    let both = bits.flag()?;
                    let coarse = bits.flag()?;
                    let groups: Vec<_> = groups(bands, read_width(bits)?).collect();
                    last.change_steps(kind, coarse);
                    let before = groups.iter().map(|group| last.values[group.start].into());
                    let before: Vec<i32> = before.collect();
                    let steps = Steps::new(kind, coarse);
                    let from_last = !independent || !std::mem::take(&mut first);
                    let lists = steps.read(bits, &before, both, from_last)?;
                    let now_stored = stored + 1 + usize::from(both);
                    last.stored_coarse[stored..now_stored].fill(coarse);
                    stored = now_stored;
                    let stored_coarse = last.stored_coarse;
                    let spread = |list: Vec<i32>| {
                        let mut values = [0; FINEST];
                        for (group, value) in groups.iter().zip(list) {
                            values[group.clone()].fill(steps.limit(value));
                        }
                        Last { values, coarse, stored_coarse }
                    };
                    let [set, second] = lists.map(spread);
                    next = both.then_some(second);
                    set
                }
            };
        }
        first = false;
        let mut fine = *last;
        fine.change_steps(kind, false);
        sets.push(fine.values);
    }

    // Values between those of the sets around them. The first set has nothing before it, so it keeps
    // the last values.
    let mut start = 0;
    for i in 0..sets.len() {
        if modes[i] != 2 {
            start = i;
            continue;
        }
        let end = (i..sets.len()).find(|&k| modes[k] != 2);
        let end = end.ok_or(DecodeError::Invalid("the stereo image has no end"))?;
        let part = (ends[i] - ends[start]) as i32;
        let whole = (ends[end] - ends[start]) as i32;
        for band in 0..bands {
            let (a, b) = (i32::from(sets[start][band]), i32::from(sets[end][band]));
            sets[i][band] = (a + part * (b - a) / whole) as i8;
        }
    }
    // The flags are those of the sets in the order they were stored, even if other sets are between
    // them. Other decoders do the same.
    Ok(sets.into_iter().zip(last.stored_coarse).collect())
}

impl Last {
    const ZERO: Last = Last { values: [0; FINEST], coarse: false, stored_coarse: [false; 9] };

    fn change_steps(&mut self, kind: Kind, coarse: bool) {
        for value in &mut self.values {
            *value = match (self.coarse, coarse) {
                (true, false) if kind == Kind::Loudness && value.abs() == 7 => 15 * value.signum(),
                (true, false) => 2 * *value,
                (false, true) => *value / 2,
                _ => *value,
            };
        }
        self.coarse = coarse;
    }
}

/// How the values of a kind are stored.
struct Steps {
    kind: Kind,
    coarse: bool,
    /// How many there are.
    count: i32,
    /// The number that stands for 0.
    middle: i32,
}

impl Steps {
    fn new(kind: Kind, coarse: bool) -> Self {
        let (count, middle) = match (kind, coarse) {
            (Kind::Loudness, false) => (31, 15),
            (Kind::Loudness, true) => (15, 7),
            (Kind::Coherence, false) => (8, 0),
            (Kind::Coherence, true) => (4, 0),
            (Kind::Phase, false) => (16, 0),
            (Kind::Phase, true) => (8, 0),
        };
        Steps { kind, coarse, count, middle }
    }

    fn limit(&self, value: i32) -> i8 {
        if self.kind == Kind::Phase {
            value.rem_euclid(self.count) as i8
        } else {
            value.clamp(-self.middle, self.count - 1 - self.middle) as i8
        }
    }

    /// Reads one or two lists of values. `before` has the last values. They can be used by the
    /// first list with `from_last`.
    fn read(
        &self,
        bits: &mut BitReader,
        before: &[i32],
        both: bool,
        from_last: bool,
    ) -> Result<[Vec<i32>; 2]> {
        let count = before.len();
        let mut lists = [vec![0; count], vec![0; count]];
        let used = 1 + usize::from(both);
        if bits.flag()? {
            // The plain values
            let size = 32 - (self.count - 1).leading_zeros();
            for i in 0..count {
                for list in &mut lists[..used] {
                    list[i] = bits.bits(size)? as i32 - self.middle;
                }
            }
            return Ok(lists);
        }

        // Whether the lists have differences to other times, or to the band below.
        let mut in_time = [false; 2];
        in_time[0] = (both || from_last) && bits.flag()?;
        in_time[1] = both && (!in_time[0] || from_last) && bits.flag()?;
        let codes = Codes::new(self.kind);
        let two_times = codes.read(bits, &mut lists[..used], in_time)?;
        let backwards = in_time[0] && both && (!from_last || !in_time[1] && bits.flag()?);

        // Fine phases have their lowest bit after the others.
        let split = self.kind == Kind::Phase && !self.coarse;
        let before: Vec<i32> =
            before.iter().map(|value| (value + self.middle) >> u32::from(split)).collect();
        let from_below = |list: &mut Vec<i32>| {
            let mut below = 0;
            for value in list {
                below += *value;
                *value = below;
            }
        };
        // With one list of each form in the same codes, the lowest band is always plain.
        let start = usize::from(two_times && in_time[0] != in_time[1]);
        let from_other = |list: &mut Vec<i32>, other: &[i32], sign: i32| {
            for (value, other) in list.iter_mut().zip(other).skip(start) {
                *value = other + sign * *value;
            }
        };
        let [first, second] = &mut lists;
        if backwards {
            from_below(second);
            from_other(first, second, -1);
        } else {
            if in_time[0] {
                from_other(first, &before, 1);
            } else {
                from_below(first);
            }
            if in_time[1] {
                from_other(second, first, 1);
            } else {
                from_below(second);
            }
        }
        for list in &mut lists[..used] {
            for value in list {
                if split {
                    *value = 2 * *value + i32::from(bits.flag()?);
                }
                *value -= self.middle;
            }
        }
        Ok(lists)
    }
}

/// The Huffman codes of a kind of values. Those with two trees have one for differences to the
/// band below, and one for differences in time.
struct Codes {
    kind: Kind,
    first: &'static LongTree,
    single: [&'static LongTree; 2],
    pairs: &'static [[PairTrees; 2]; 2],
}

impl Codes {
    fn new(kind: Kind) -> Self {
        let (first, single, pairs) = match kind {
            Kind::Loudness => (
                codes::LOUDNESS_FIRST,
                [codes::LOUDNESS_BELOW, codes::LOUDNESS_LAST],
                &codes::LOUDNESS_PAIRS,
            ),
            Kind::Coherence => {
                (codes::COHERENCE_FIRST, [codes::COHERENCE_BELOW; 2], &codes::COHERENCE_PAIRS)
            }
            Kind::Phase => {
                (codes::PHASE_FIRST, [codes::PHASE_BELOW, codes::PHASE_LAST], &codes::PHASE_PAIRS)
            }
        };
        Codes { kind, first, single, pairs }
    }

    /// Reads the differences. Gives whether the codes are for the same band at two times.
    fn read(
        &self,
        bits: &mut BitReader,
        lists: &mut [Vec<i32>],
        in_time: [bool; 2],
    ) -> Result<bool> {
        let in_pairs = bits.flag()?;
        if in_pairs && lists.len() == 2 && bits.flag()? {
            let trees = &self.pairs[usize::from(in_time[0] || in_time[1])][1];
            let highest = bits.long_code(codes::HIGHEST)?.unwrap_or(0) as usize;
            let start = usize::from(in_time != [true; 2]);
            for list in lists.iter_mut().filter(|_| start == 1) {
                list[0] = plain(bits, self.first)?;
            }
            let count = lists[0].len();
            let pairs = self.read_pairs(bits, trees, highest, count - start)?;
            for (i, pair) in pairs.into_iter().enumerate() {
                (lists[0][start + i], lists[1][start + i]) = (pair[0], pair[1]);
            }
            return Ok(true);
        }
        for (list, in_time) in lists.iter_mut().zip(in_time) {
            let single = self.single[usize::from(in_time)];
            let highest = if in_pairs { bits.long_code(codes::HIGHEST)?.unwrap_or(0) } else { 0 };
            let mut list = &mut list[..];
            if !in_time {
                list[0] = plain(bits, self.first)?;
                list = &mut list[1..];
            }
            if in_pairs {
                let trees = &self.pairs[usize::from(in_time)][0];
                let pairs = self.read_pairs(bits, trees, highest as usize, list.len() / 2)?;
                let (parts, rest) = list.split_at_mut(2 * pairs.len());
                for (part, pair) in parts.chunks_exact_mut(2).zip(pairs) {
                    part.copy_from_slice(&pair);
                }
                list = rest;
            }
            for value in list {
                *value = plain(bits, single)?;
                if self.kind != Kind::Phase && *value != 0 && bits.flag()? {
                    *value = -*value;
                }
            }
        }
        Ok(false)
    }

    fn read_pairs(
        &self,
        bits: &mut BitReader,
        trees: &PairTrees,
        highest: usize,
        count: usize,
    ) -> Result<Vec<[i32; 2]>> {
        let (tree, highest) = match self.kind {
            Kind::Loudness => (trees[highest], 2 * highest as i32 + 3),
            Kind::Coherence => (trees[highest], 2 * highest as i32 + 1),
            // The last one is so common that it has the shortest code.
            Kind::Phase => (trees[(highest + 3) % 4], 2 * ((highest as i32 + 3) % 4) + 1),
        };
        let mut pairs = vec![[0; 2]; count];
        let mut without_code = Vec::new();
        for (i, pair) in pairs.iter_mut().enumerate() {
            match bits.long_code(tree)? {
                Some(code) => *pair = self.unfold(bits, code >> 4, code & 15, highest)?,
                None => without_code.push(i),
            }
        }
        // The others are packed as digits of large numbers.
        let base = 2 * highest + 1;
        let most = [5, 6, 2, 1, 4][[3, 7, 11, 15, 19].iter().position(|&b| b == base).unwrap()];
        for i in (0..2 * without_code.len()).step_by(most) {
            let digits = most.min(2 * without_code.len() - i);
            let size = 32 - (base.pow(digits as u32) - 1).leading_zeros();
            let mut number = bits.bits(size)? as i32;
            for k in (i..i + digits).rev() {
                pairs[without_code[k / 2]][k % 2] = number % base - highest;
                number /= base;
            }
        }
        Ok(pairs)
    }

    /// The codes are only for one of the pairs with the same size. Bits after them say which it is.
    fn unfold(&self, bits: &mut BitReader, a: i32, b: i32, highest: i32) -> Result<[i32; 2]> {
        let (sum, difference) = (a + b, a - b);
        let mut pair =
            if sum > highest { [2 * highest + 1 - sum, -difference] } else { [sum, difference] };
        if self.kind != Kind::Phase && pair[0] + pair[1] != 0 && bits.flag()? {
            pair = pair.map(|value| -value);
        }
        if pair[0] != pair[1] && bits.flag()? {
            pair.swap(0, 1);
        }
        Ok(pair)
    }
}

/// Reads a code that always has a number.
fn plain(bits: &mut BitReader, tree: &LongTree) -> Result<i32> {
    Ok(bits.long_code(tree)?.unwrap_or(0))
}

/// Reads the loudness in time.
fn read_levels(bits: &mut BitReader, columns: usize, steps: u8) -> Result<Vec<f32>> {
    let mut levels = vec![0.0; columns];
    let mut start = 0;
    while start < columns {
        let code = plain(bits, codes::ENVELOPE)?;
        let end = (start + 1 + (code & 15) as usize).min(columns);
        levels[start..end].fill(2f32.powf((code >> 4) as f32 / f32::from(steps) - 1.0));
        start = end;
    }
    Ok(levels)
}

/// Reads the samples that have a sudden sound. They are stored as the number of their pattern, when
/// all patterns with so many of them are in a list.
fn read_sudden(bits: &mut BitReader, columns: usize) -> Result<Vec<Option<u8>>> {
    /// The number of ways to choose `count` samples from the first `from`.
    fn ways(from: usize, count: usize) -> u128 {
        (0..count).fold(1, |ways, i| ways * from.saturating_sub(i) as u128 / (i as u128 + 1))
    }
    let mut left = bits.size(columns.trailing_zeros() - 1)? + 1;
    let size = 128 - (ways(columns, left) - 1).leading_zeros();
    let high = bits.bits(size.saturating_sub(32))?;
    let mut number = u128::from(high) << 32 | u128::from(bits.bits(size.min(32))?);
    let mut sudden = vec![None; columns];
    for k in (0..columns).rev() {
        let without = ways(k, left);
        if left > 0 && number >= without {
            number -= without;
            left -= 1;
            sudden[k] = Some(0);
        }
    }
    for turn in sudden.iter_mut().flatten() {
        *turn = bits.bits(3)? as u8;
    }
    Ok(sudden)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups_of_bands() {
        let starts = |bands, width| groups(bands, width).map(|g| g.start).collect::<Vec<_>>();
        assert_eq!(starts(7, 1), [0, 1, 2, 3, 4, 5, 6]);
        assert_eq!(starts(5, 2), [0, 1, 3]);
        assert_eq!(starts(14, 5), [0, 4, 9]);
        assert_eq!(starts(20, 28), [0]);
        for (bands, width) in [(4, 5), (7, 2), (10, 28), (28, 5)] {
            assert_eq!(groups(bands, width).last().unwrap().end, bands);
        }
    }

    #[test]
    fn values_with_other_steps() {
        let mut last = Last { values: [7; FINEST], coarse: true, ..Last::ZERO };
        last.values[1] = -3;
        last.change_steps(Kind::Loudness, false);
        assert_eq!(last.values[..3], [15, -6, 15]);
        last.change_steps(Kind::Loudness, true);
        assert_eq!(last.values[..3], [7, -3, 7]);
    }

    #[test]
    fn patterns_of_sudden_sounds() {
        // One of 32 samples needs 5 bits, and then its turn follows.
        let found = read_sudden(&mut BitReader::new(&[0b0000_1001, 0b0110_0000]), 32).unwrap();
        let sudden: Vec<_> = (0..32).filter(|&i| found[i].is_some()).collect();
        assert_eq!(sudden, [18]);
        assert_eq!(found[18], Some(6));
        // With two samples, the first patterns have the earliest ones.
        let found = read_sudden(&mut BitReader::new(&[0b0001_0000, 0, 0b1010_0000]), 32);
        assert_eq!(found.unwrap()[..3], [Some(0), Some(5), None]);
    }
}
