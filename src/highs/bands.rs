//! The settings of the high frequencies, and the bands that follow from them.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};
use crate::subbands::{BANDS, LOW_BANDS};
use crate::tables::subbands::START_OFFSETS;

/// The most noise bands there can be.
pub(crate) const NOISE_BANDS: usize = 5;

/// Settings that stay until the stream has new ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Header {
    /// What the bands depend on.
    pub tuning: Tuning,
    /// Levels have steps of 3 dB, not 1.5 dB.
    pub coarse: bool,
    limiter_bands: u8,
    /// How much louder than on average a part of a band can be made. 3 is without a limit.
    pub limiter_gain: usize,
    /// Every subband gets its own gain.
    pub separate: bool,
    /// Changes of the gain are smooth.
    pub smooth: bool,
    /// Makes the low frequencies equally loud before they are copied. Only xHE-AAC has this.
    pub flat: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Tuning {
    start: usize,
    stop: usize,
    pub crossover: usize,
    /// How fine the bands are. With 0 they all have the same width.
    scale: u8,
    alternate: bool,
    noise_bands: u8,
}

/// A range of subbands that is copied up from the low ones.
pub(crate) struct Patch {
    pub from: usize,
    pub to: usize,
    pub count: usize,
}

/// Borders of bands, in subbands. Every list has the end of the last band too.
pub(crate) struct Bands {
    /// The bands for levels, with fine and with coarse resolution.
    pub fine: Vec<usize>,
    pub coarse: Vec<usize>,
    pub noise: Vec<usize>,
    pub limiter: Vec<usize>,
    pub patches: Vec<Patch>,
    /// Where the second, the third and the fourth harmonics start, and where the last ones end.
    pub harmonics: Vec<usize>,
    /// The highest harmonics that are repeated above. The numbers are the subband they come from,
    /// the one they go to, and how many there are.
    pub repeats: Vec<(usize, usize, usize)>,
    /// The same as `limiter`, for harmonics.
    pub harmonic_limiter: Vec<usize>,
    /// Where the low frequencies end. The high ones can start later, because there may be a gap.
    pub low_end: usize,
    /// The first of all bands, which is below `low_end` if some are not used.
    pub start: usize,
}

const WRONG: DecodeError = DecodeError::Invalid("the bands of the high frequencies are wrong");

impl Header {
    pub fn read(bits: &mut BitReader) -> Result<Self> {
        let coarse = bits.flag()?;
        let (start, stop, crossover) = (bits.size(4)?, bits.size(4)?, bits.size(3)?);
        bits.skip(2)?;
        Self::read_rest(bits, coarse, start, stop, crossover)
    }

    /// Reads a header of xHE-AAC. It stores `coarse`, `crossover` and `flat` in another place.
    pub fn read_short(bits: &mut BitReader) -> Result<Self> {
        let (start, stop) = (bits.size(4)?, bits.size(4)?);
        Self::read_rest(bits, false, start, stop, 0)
    }

    fn read_rest(
        bits: &mut BitReader,
        coarse: bool,
        start: usize,
        stop: usize,
        crossover: usize,
    ) -> Result<Self> {
        let (more_tuning, more_limits) = (bits.flag()?, bits.flag()?);
        let (mut scale, mut alternate, mut noise_bands) = (2, true, 2);
        if more_tuning {
            scale = bits.bits(2)? as u8;
            alternate = bits.flag()?;
            noise_bands = bits.bits(2)? as u8;
        }
        let mut header = Header {
            tuning: Tuning { start, stop, crossover, scale, alternate, noise_bands },
            coarse,
            limiter_bands: 2,
            limiter_gain: 2,
            separate: true,
            smooth: false,
            flat: false,
        };
        if more_limits {
            header.limiter_bands = bits.bits(2)? as u8;
            header.limiter_gain = bits.size(2)?;
            header.separate = bits.flag()?;
            header.smooth = !bits.flag()?;
        }
        Ok(header)
    }
}

impl Bands {
    /// Works out the bands for the rate that comes out, and the number of subbands of the core.
    pub fn new(header: &Header, rate: u32, low_bands: usize) -> Result<Self> {
        let tuning = &header.tuning;
        // The core can have only a quarter of the rate. The bands are then chosen for half of it.
        let quarter = low_bands == BANDS / 4;
        let start = first_band(rate, tuning.start, quarter);
        let stop = match tuning.stop {
            14 => 2 * start,
            15 => 3 * start,
            number => last_band(rate, number, quarter),
        };
        let stop = stop.min(BANDS);
        let widest = match rate {
            _ if quarter => 56,
            0..=32000 => 48,
            32001..=44100 => 35,
            _ => 32,
        };
        if start == 0 || stop <= start || stop - start > widest {
            return Err(WRONG);
        }
        let all = if tuning.scale == 0 {
            even_bands(start, stop, tuning.alternate)
        } else {
            let mut per_octave = [12.0, 10.0, 8.0][usize::from(tuning.scale) - 1];
            if quarter && (start as f64) < per_octave {
                per_octave = (start - start % 2) as f64;
            }
            octave_bands(start, stop, per_octave, tuning.alternate)
        };
        if all.windows(2).any(|pair| pair[0] >= pair[1]) || tuning.crossover + 1 >= all.len() {
            return Err(WRONG);
        }
        let too_wide = |pair: &[usize]| pair[1] - pair[0] + 2 > start;
        if quarter && all.windows(2).any(too_wide) {
            return Err(WRONG);
        }

        let fine = all[tuning.crossover..].to_vec();
        let (from, to) = (fine[0], fine[fine.len() - 1]);
        if from > if quarter { low_bands } else { LOW_BANDS } {
            return Err(WRONG);
        }
        // Two fine bands make a coarse one. If there is one left, it is the lowest.
        let odd = (fine.len() - 1) % 2;
        let mut coarse: Vec<usize> = fine.iter().skip(odd).step_by(2).copied().collect();
        if odd == 1 {
            coarse.insert(0, from);
        }
        let octaves = (to as f64 / from as f64).log2();
        let count = (f64::from(tuning.noise_bands) * octaves).round().max(1.0) as usize;
        if count > NOISE_BANDS || count >= coarse.len() {
            return Err(WRONG);
        }
        let mut noise = vec![from];
        let mut position = 0;
        for left in (1..=count).rev() {
            position += (coarse.len() - 1 - position) / left;
            noise.push(coarse[position]);
        }
        let patches = patches(&all, from, to, rate)?;
        let starts: Vec<usize> = patches.iter().map(|patch| patch.to).collect();
        let limiter = limiter_bands(&coarse, &starts, header.limiter_bands);
        let mut harmonics = harmonics(&fine, &coarse, if quarter { 6 } else { 4 });
        let starts = &harmonics[..harmonics.len() - 1];
        let harmonic_limiter = limiter_bands(&coarse, starts, header.limiter_bands);
        let repeats = repeats(&harmonics);
        harmonics.truncate(4);
        Ok(Bands {
            fine,
            coarse,
            noise,
            limiter,
            patches,
            harmonics,
            repeats,
            harmonic_limiter,
            low_end: from,
            start: all[0],
        })
    }

    /// The bands of an envelope with fine or coarse resolution.
    pub fn levels(&self, fine: bool) -> &[usize] {
        if fine {
            &self.fine
        } else {
            &self.coarse
        }
    }

    pub fn end(&self) -> usize {
        self.fine[self.fine.len() - 1]
    }
}

/// The subband that is closest to a frequency.
fn band_at(frequency: u32, rate: u32) -> usize {
    ((2 * frequency as usize * BANDS) + rate as usize / 2) / rate as usize
}

fn first_band(rate: u32, number: usize, quarter: bool) -> usize {
    let rate = if quarter { rate / 2 } else { rate };
    // Only xHE-AAC has rates in between. For them it is as with the closest one of these.
    const RATES: [(u32, u32); 9] = [
        (18783, 16000),
        (23004, 22050),
        (27713, 24000),
        (35777, 32000),
        (42000, 40000),
        (46009, 44100),
        (55426, 48000),
        (75132, 64000),
        (92017, 88200),
    ];
    let known = RATES.iter().find(|&&(limit, _)| rate < limit).map_or(rate, |&(_, known)| known);
    let (frequency, row) = match known {
        16000 => (3000, 0),
        22050 => (3000, 1),
        24000 => (3000, 2),
        32000 => (4000, 3),
        40000 => (4000, 4),
        44100 | 48000 => (4000, 5),
        64000 => (5000, 5),
        88200 | 96000 => (5000, 6),
        _ => (5000, 7),
    };
    let lowest = band_at(frequency, if quarter { 2 * known } else { known });
    lowest.saturating_add_signed(START_OFFSETS[row][number] as isize)
}

fn last_band(rate: u32, number: usize, quarter: bool) -> usize {
    let half = if quarter { rate / 2 } else { rate };
    let frequency = match half {
        0..=31999 => 6000,
        32000..=63999 => 8000,
        _ => 10000,
    };
    let lowest = band_at(frequency, rate);
    // It is higher only for very low rates, which have no high frequencies.
    let lowest = lowest.min(BANDS);
    let mut widths = widths(lowest, BANDS, 13);
    widths.sort_unstable();
    lowest + widths[..number].iter().sum::<usize>()
}

/// The widths of bands that all span the same part of an octave.
fn widths(start: usize, stop: usize, count: usize) -> Vec<usize> {
    let ratio = stop as f64 / start as f64;
    let border = |i: usize| (start as f64 * ratio.powf(i as f64 / count as f64)).round() as usize;
    (0..count).map(|i| border(i + 1) - border(i)).collect()
}

fn borders(start: usize, widths: &[usize]) -> Vec<usize> {
    let mut borders = vec![start];
    for width in widths {
        borders.push(borders[borders.len() - 1] + width);
    }
    borders
}

fn even_bands(start: usize, stop: usize, wide: bool) -> Vec<usize> {
    let all = stop - start;
    let (width, count) = if wide { (2, 2 * ((all + 2) / 4)) } else { (1, 2 * (all / 2)) };
    let mut widths = vec![width; count];
    // What is left goes to the highest band, or it is taken from the lowest ones.
    let sum = width * count;
    if let Some(last) = widths.last_mut() {
        *last += all.saturating_sub(sum);
    }
    for width in widths.iter_mut().take(sum.saturating_sub(all)) {
        *width -= 1;
    }
    borders(start, &widths)
}

fn octave_bands(start: usize, stop: usize, per_octave: f64, wide_above: bool) -> Vec<usize> {
    let count = |from: usize, to: usize, per_octave: f64| {
        2 * (per_octave * (to as f64 / from as f64).log2() / 2.0).round() as usize
    };
    // Above an octave the bands can be wider.
    let two_parts = stop as f64 / start as f64 > 2.2449;
    let middle = if two_parts { 2 * start } else { stop };
    let mut low = widths(start, middle, count(start, middle, per_octave));
    low.sort_unstable();
    if two_parts {
        let per_octave = if wide_above { per_octave / 1.3 } else { per_octave };
        let mut high = widths(middle, stop, count(middle, stop, per_octave));
        high.sort_unstable();
        // No band is smaller than the ones below it.
        if let (Some(&widest), [first, .., last]) = (low.last(), &mut high[..]) {
            if *first < widest {
                let change = (widest - *first).min((*last - *first) / 2);
                *first += change;
                *last -= change;
            }
        }
        high.sort_unstable();
        low.extend(high);
    }
    borders(start, &low)
}

/// Chooses which low subbands are copied where.
fn patches(all: &[usize], from: usize, to: usize, rate: u32) -> Result<Vec<Patch>> {
    let start = all[0];
    // The first patch should end around 16 kHz.
    let goal = band_at(16000, rate);
    let last = all.len() - 1;
    let mut target = all.iter().position(|&border| border >= goal).unwrap_or(last);
    let mut patches: Vec<Patch> = Vec::new();
    // The next subband to fill, and where the source can end
    let (mut next, mut source_end) = (from, start);
    // Real streams need 5 patches at most.
    for _ in 0..12 {
        // The highest border that can be reached. Source and target are both odd or both even.
        let reached = all[..=target].iter().rev().find_map(|&border| {
            let odd = (border + start) % 2;
            (border + odd < start + source_end).then_some((border, odd))
        });
        let (border, odd) = reached.ok_or(WRONG)?;
        if border > next {
            let count = border - next;
            let from = (start - odd).checked_sub(count).ok_or(WRONG)?;
            patches.push(Patch { from, to: next, count });
            (next, source_end) = (border, border);
        } else {
            source_end = from;
        }
        if all[target] < border + 3 {
            target = last;
        }
        if border == to {
            if patches.len() > 1 && patches[patches.len() - 1].count < 3 {
                patches.pop();
            }
            return Ok(patches);
        }
    }
    Err(WRONG)
}

/// Where the harmonics start. The first ones are the second harmonics, which start where the high
/// frequencies do. In the end, there is where the last ones end.
fn harmonics(fine: &[usize], coarse: &[usize], count: usize) -> Vec<usize> {
    let (start, end) = (coarse[0], coarse[coarse.len() - 1]);
    let mut borders = Vec::new();
    for number in 1..=count {
        let limit = number * start;
        if limit >= end {
            borders.push(end);
            break;
        }
        let highest = |list: &[usize]| list[list.partition_point(|&border| border <= limit) - 1];
        let border = highest(coarse);
        borders.push(if limit - border <= 3 { border } else { highest(fine) });
    }
    borders
}

/// How to fill the subbands above the fourth harmonics.
fn repeats(borders: &[usize]) -> Vec<(usize, usize, usize)> {
    let mut repeats = Vec::new();
    let [_, _, first, last, ..] = *borders else { return repeats };
    for range in borders[3..].windows(2) {
        let mut target = range[0];
        while target < range[1] {
            // An odd subband only fits to another odd one.
            let mut count = (last - first).min(range[1] - target);
            let mut end = last;
            if (target + count + last) % 2 == 1 {
                if count == last - first {
                    count -= 1;
                } else {
                    end -= 1;
                }
            }
            if count == 0 {
                break;
            }
            repeats.push((end - count, target, count));
            target += count;
        }
    }
    repeats
}

fn limiter_bands(coarse: &[usize], patches: &[usize], number: u8) -> Vec<usize> {
    let end = coarse[coarse.len() - 1];
    let per_octave = match number {
        0 => return vec![coarse[0], end],
        1 => 1.2,
        2 => 2.0,
        _ => 3.0,
    };
    let is_patch = |border| border == end || patches.contains(&border);
    let mut borders = coarse.to_vec();
    borders.extend(patches.iter().skip(1));
    borders.sort_unstable();
    // Bands that are too small are joined, but not over the border of a patch.
    let mut i = 1;
    while i < borders.len() {
        let (low, high) = (borders[i - 1], borders[i]);
        if (high as f64 / low as f64).log2() * per_octave >= 0.49 {
            i += 1;
        } else if low == high || !is_patch(high) {
            borders.remove(i);
        } else if !is_patch(low) {
            borders.remove(i - 1);
        } else {
            i += 1;
        }
    }
    borders
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn end_of_the_bands() {
        // Values from the format
        let row = |rate| (0..13).map(|number| last_band(rate, number, false)).collect::<Vec<_>>();
        assert_eq!(row(48000), [21, 23, 25, 27, 29, 32, 35, 38, 41, 45, 49, 54, 59]);
        assert_eq!(row(44100), [23, 25, 27, 29, 31, 34, 37, 40, 43, 47, 51, 55, 59]);
        assert_eq!(row(32000), [32, 34, 36, 38, 40, 42, 44, 46, 49, 52, 55, 58, 61]);
        assert_eq!(row(22050), [35, 36, 38, 40, 42, 44, 46, 48, 50, 52, 55, 58, 61]);
        assert_eq!(row(16000), [48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 60, 62]);
        assert_eq!(
            [(48000, 0), (44100, 15), (16000, 8)]
                .map(|(rate, number)| first_band(rate, number, false)),
            [7, 32, 24]
        );
    }

    #[test]
    fn start_at_unusual_rates() {
        for (rate, closest) in [(29400, 32000), (38400, 40000), (51200, 48000), (17000, 16000)] {
            for number in 0..16 {
                assert_eq!(first_band(rate, number, false), first_band(closest, number, false));
            }
        }
        assert_eq!(first_band(38400, 0, false), 12);
    }

    #[test]
    fn all_settings() {
        let mut good = 0;
        for rate in [16000, 22050, 24000, 32000, 44100, 48000, 64000, 88200, 96000] {
            for number in 0..1u32 << 17 {
                let part = |shift: u32, count: u32| (number >> shift & ((1 << count) - 1)) as usize;
                let header = Header {
                    tuning: Tuning {
                        start: part(0, 4),
                        stop: part(4, 4),
                        crossover: part(8, 3),
                        scale: part(11, 2) as u8,
                        alternate: part(13, 1) == 1,
                        noise_bands: part(14, 2) as u8,
                    },
                    coarse: false,
                    limiter_bands: part(16, 1) as u8 * 2,
                    limiter_gain: 0,
                    separate: true,
                    smooth: false,
                    flat: false,
                };
                let Ok(bands) = Bands::new(&header, rate, 32) else { continue };
                good += 1;
                for list in [&bands.fine, &bands.coarse, &bands.noise, &bands.limiter] {
                    assert_eq!((list[0], list[list.len() - 1]), (bands.low_end, bands.end()));
                    assert!(list.windows(2).all(|pair| pair[0] < pair[1]));
                }
                assert!(bands.end() <= BANDS);
                let mut next = bands.low_end;
                for patch in &bands.patches {
                    assert_eq!(patch.to, next);
                    assert!(patch.from + patch.count <= bands.low_end);
                    next += patch.count;
                }
                assert!(next + 3 > bands.end());
                for low_bands in [32, 16] {
                    let Ok(bands) = Bands::new(&header, rate, low_bands) else { continue };
                    let harmonics = &bands.harmonics;
                    assert!(harmonics.windows(2).all(|pair| pair[0] <= pair[1]));
                    assert_eq!(harmonics[0], bands.low_end);
                    assert!(bands.low_end <= low_bands);
                    let mut next = harmonics[harmonics.len() - 1];
                    for &(from, to, count) in &bands.repeats {
                        assert_eq!(to, next);
                        assert!(from + count <= harmonics[harmonics.len() - 1]);
                        next += count;
                    }
                    assert!(next <= bands.end());
                }
            }
        }
        assert!(good > 100_000);
    }
}
