//! Which speakers the channels are for.

use crate::bits::BitReader;
use crate::error::{DecodeError, Result};

/// The speaker a channel is for.
///
/// The order is the one that WAV files use. [`Frame`](crate::Frame) has its channels in this order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
#[allow(missing_docs)]
pub enum Speaker {
    FrontLeft,
    FrontRight,
    FrontCenter,
    /// For low frequencies only.
    LowFrequency,
    BackLeft,
    BackRight,
    /// Between the center and the left speaker.
    FrontLeftOfCenter,
    /// Between the center and the right speaker.
    FrontRightOfCenter,
    BackCenter,
    SideLeft,
    SideRight,
    TopFrontLeft,
    TopFrontRight,
    /// The stream has the channel, but does not say where it belongs.
    Unknown,
}

/// The kinds of elements that hold channels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ElementKind {
    Single,
    Pair,
    LowFrequency,
}

/// Where the channels of an element go. The second speaker is only used for pairs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Element {
    pub kind: ElementKind,
    /// Is not there when elements of the same kind are told apart by their order.
    pub tag: Option<u8>,
    pub speakers: [Speaker; 2],
}

impl Element {
    pub fn channels(&self) -> usize {
        if self.kind == ElementKind::Pair {
            2
        } else {
            1
        }
    }
}

/// The elements of every packet, in their order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Layout {
    pub elements: Vec<Element>,
}

impl Layout {
    /// The layout that a number in the header stands for.
    pub fn from_number(number: u8) -> Result<Self> {
        use ElementKind::{LowFrequency as Low, Pair, Single};
        use Speaker::*;

        const CENTER: (ElementKind, [Speaker; 2]) = (Single, [FrontCenter; 2]);
        const FRONT: (ElementKind, [Speaker; 2]) = (Pair, [FrontLeft, FrontRight]);
        const BACK: (ElementKind, [Speaker; 2]) = (Pair, [BackLeft, BackRight]);
        const SIDE: (ElementKind, [Speaker; 2]) = (Pair, [SideLeft, SideRight]);
        const BACK_CENTER: (ElementKind, [Speaker; 2]) = (Single, [BackCenter; 2]);
        const LOW: (ElementKind, [Speaker; 2]) = (Low, [LowFrequency; 2]);
        const INNER: (ElementKind, [Speaker; 2]) = (Pair, [FrontLeftOfCenter, FrontRightOfCenter]);
        const TOP: (ElementKind, [Speaker; 2]) = (Pair, [TopFrontLeft, TopFrontRight]);

        let elements: &[(ElementKind, [Speaker; 2])] = match number {
            1 => &[CENTER],
            2 => &[FRONT],
            3 => &[CENTER, FRONT],
            4 => &[CENTER, FRONT, BACK_CENTER],
            5 => &[CENTER, FRONT, BACK],
            6 => &[CENTER, FRONT, BACK, LOW],
            7 => &[CENTER, INNER, FRONT, BACK, LOW],
            11 => &[CENTER, FRONT, SIDE, BACK_CENTER, LOW],
            12 => &[CENTER, FRONT, SIDE, BACK, LOW],
            14 => &[CENTER, FRONT, BACK, LOW, TOP],
            _ => return Err(DecodeError::Invalid("the speaker layout is not known")),
        };
        let elements =
            elements.iter().map(|&(kind, speakers)| Element { kind, tag: None, speakers });
        Ok(Layout { elements: elements.collect() })
    }

    /// Reads a layout that is described in the stream, a `program_config_element`.
    pub fn read(bits: &mut BitReader) -> Result<Self> {
        bits.skip(4 + 2 + 4)?; // tag, object type, sample rate
        let front = bits.size(4)?;
        let side = bits.size(4)?;
        let back = bits.size(4)?;
        let low = bits.size(2)?;
        let data = bits.size(3)?;
        let coupling = bits.size(4)?;
        // How to mix the channels down to mono, to stereo, and with a matrix
        for size in [4, 4, 3] {
            if bits.flag()? {
                bits.skip(size)?;
            }
        }

        let mut elements = Vec::new();
        for (area, count) in [front, side, back].into_iter().enumerate() {
            let mut group = Vec::new();
            for _ in 0..count {
                let kind = if bits.flag()? { ElementKind::Pair } else { ElementKind::Single };
                group.push(Element {
                    kind,
                    tag: Some(bits.bits(4)? as u8),
                    speakers: [Speaker::Unknown; 2],
                });
            }
            place(&mut group, area);
            elements.extend(group);
        }
        for _ in 0..low {
            let tag = Some(bits.bits(4)? as u8);
            let speakers = [Speaker::LowFrequency; 2];
            elements.push(Element { kind: ElementKind::LowFrequency, tag, speakers });
        }
        bits.skip(4 * data + 5 * coupling)?;
        bits.align();
        let comment = bits.size(8)?;
        bits.skip(8 * comment)?;
        if elements.is_empty() {
            return Err(DecodeError::Invalid("there are no channels"));
        }

        // Without other speakers in the back, the ones at the side are what is called back in
        // the layouts with a number.
        let has = |elements: &[Element], speaker| {
            elements.iter().any(|element| element.speakers[0] == speaker)
        };
        if has(&elements, Speaker::SideLeft)
            && !has(&elements, Speaker::BackLeft)
            && !has(&elements, Speaker::BackCenter)
        {
            for element in &mut elements {
                if element.speakers[0] == Speaker::SideLeft {
                    element.speakers = [Speaker::BackLeft, Speaker::BackRight];
                }
            }
        }
        Ok(Layout { elements })
    }

    pub fn channels(&self) -> usize {
        self.elements.iter().map(Element::channels).sum()
    }
}

/// Finds the speakers for the elements in the front (0), at the side (1) or in the back (2).
///
/// In the front they go from the center to the outside, and in the back from the outside to the
/// center.
fn place(group: &mut [Element], area: usize) {
    use Speaker::*;
    let pairs = group.iter().filter(|element| element.kind == ElementKind::Pair).count();
    let singles = group.len() - pairs;
    let speakers: &[[Speaker; 2]] = match (area, pairs) {
        (0, 1) => &[[FrontLeft, FrontRight]],
        (0, 2) => &[[FrontLeftOfCenter, FrontRightOfCenter], [FrontLeft, FrontRight]],
        (1, 1) => &[[SideLeft, SideRight]],
        (2, 1) => &[[BackLeft, BackRight]],
        (2, 2) => &[[SideLeft, SideRight], [BackLeft, BackRight]],
        _ => &[],
    };
    let mut speakers = speakers.iter();
    let mut first = true;
    for element in group {
        element.speakers = match element.kind {
            ElementKind::Pair => speakers.next().copied().unwrap_or([Unknown; 2]),
            _ if singles == 1 && area == 0 => [FrontCenter; 2],
            _ if area == 0 && singles == 2 && pairs == 0 => {
                let speaker = if first { FrontLeft } else { FrontRight };
                first = false;
                [speaker; 2]
            }
            _ if singles == 1 && area == 2 => [BackCenter; 2],
            _ => [Unknown; 2],
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_of_channels() {
        let channels = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (7, 8), (11, 7), (12, 8)];
        for (number, count) in channels {
            assert_eq!(Layout::from_number(number).unwrap().channels(), count);
        }
        assert!(Layout::from_number(0).is_err());
        assert!(Layout::from_number(8).is_err());
    }
}
