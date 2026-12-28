//! The bands of the spectrum. All coefficients in a band have the same scale factor.
//!
//! The tables are taken from the AAC decoder by PacketVideo, and those for blocks of 512 and 480
//! samples from libxaac:
//!
//! Copyright (C) 1998-2009 PacketVideo
//!
//! Copyright (C) 2018 The Android Open Source Project
//!
//! Originally developed and contributed by Ittiam Systems Pvt. Ltd, Bangalore
//!
//! Licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except
//! in compliance with the License. You may obtain a copy of the License at
//!
//! <http://www.apache.org/licenses/LICENSE-2.0>
//!
//! Unless required by applicable law or agreed to in writing, software distributed under the
//! License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either
//! express or implied. See the License for the specific language governing permissions and
//! limitations under the License.

/// The bands for one sample rate.
pub(crate) struct Bands {
    /// Where each band ends, in blocks with one long window.
    pub long: &'static [u16],
    /// Where each band ends, in each of eight short windows.
    pub short: &'static [u16],
    /// Noise shaping filters do not reach above this band, with long and with short windows.
    pub filter_limits: [usize; 2],
}

/// The bands for a sample rate, given by its number in the stream, and for blocks with so many
/// samples.
pub(crate) fn bands(rate_index: usize, block: usize) -> &'static Bands {
    let list = match block {
        768 => &SMALL_BANDS,
        512 => &BANDS_512,
        480 => &BANDS_480,
        _ => &BANDS,
    };
    &list[rate_index.min(list.len() - 1)]
}

const fn entry(long: &'static [u16], short: &'static [u16], filter_limits: [usize; 2]) -> Bands {
    Bands { long, short, filter_limits }
}

static BANDS: [Bands; 12] = [
    entry(&LONG_96, &SHORT_64, [31, 9]),
    entry(&LONG_96, &SHORT_64, [31, 9]),
    entry(&LONG_64, &SHORT_64, [34, 10]),
    entry(&LONG_48, &SHORT_48, [40, 14]),
    entry(&LONG_48, &SHORT_48, [42, 14]),
    entry(&LONG_32, &SHORT_48, [51, 14]),
    entry(&LONG_24, &SHORT_24, [46, 14]),
    entry(&LONG_24, &SHORT_24, [46, 14]),
    entry(&LONG_16, &SHORT_16, [42, 14]),
    entry(&LONG_16, &SHORT_16, [42, 14]),
    entry(&LONG_16, &SHORT_16, [42, 14]),
    entry(&LONG_8, &SHORT_8, [39, 14]),
];

/// The same for blocks with 768 samples.
static SMALL_BANDS: [Bands; 12] = [
    entry(&SMALL_LONG_96, &SMALL_SHORT_64, [31, 9]),
    entry(&SMALL_LONG_96, &SMALL_SHORT_64, [31, 9]),
    entry(&SMALL_LONG_64, &SMALL_SHORT_64, [34, 10]),
    entry(&SMALL_LONG_48, &SMALL_SHORT_48, [40, 12]),
    entry(&SMALL_LONG_48, &SMALL_SHORT_48, [42, 12]),
    entry(&SMALL_LONG_32, &SMALL_SHORT_48, [43, 12]),
    entry(&SMALL_LONG_24, &SMALL_SHORT_24, [43, 14]),
    entry(&SMALL_LONG_24, &SMALL_SHORT_24, [43, 14]),
    entry(&SMALL_LONG_16, &SMALL_SHORT_16, [39, 14]),
    entry(&SMALL_LONG_16, &SMALL_SHORT_16, [39, 14]),
    entry(&SMALL_LONG_16, &SMALL_SHORT_16, [39, 14]),
    entry(&SMALL_LONG_8, &SMALL_SHORT_8, [37, 14]),
];

/// The same for AAC LD and AAC ELD, with blocks of 512 samples. They have no short windows.
static BANDS_512: [Bands; 12] = [
    entry(&LONG_512_48, &[], [31, 0]),
    entry(&LONG_512_48, &[], [31, 0]),
    entry(&LONG_512_48, &[], [31, 0]),
    entry(&LONG_512_48, &[], [31, 0]),
    entry(&LONG_512_48, &[], [32, 0]),
    entry(&LONG_512_32, &[], [37, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
    entry(&LONG_512_24, &[], [31, 0]),
];

/// The same with blocks of 480 samples.
static BANDS_480: [Bands; 12] = [
    entry(&LONG_480_48, &[], [31, 0]),
    entry(&LONG_480_48, &[], [31, 0]),
    entry(&LONG_480_48, &[], [31, 0]),
    entry(&LONG_480_48, &[], [31, 0]),
    entry(&LONG_480_48, &[], [32, 0]),
    entry(&LONG_480_32, &[], [37, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
    entry(&LONG_480_24, &[], [30, 0]),
];

/// The first bands of a list, up to `end`.
const fn cut<const COUNT: usize>(all: &[u16], end: u16) -> [u16; COUNT] {
    let mut ends = [end; COUNT];
    let mut i = 0;
    while i + 1 < COUNT {
        ends[i] = all[i];
        i += 1;
    }
    ends
}

static SMALL_LONG_96: [u16; 37] = cut(&LONG_96, 768);
static SMALL_SHORT_64: [u16; 12] = cut(&SHORT_64, 96);
static SMALL_LONG_64: [u16; 41] = cut(&LONG_64, 768);
static SMALL_LONG_48: [u16; 43] = cut(&LONG_48, 768);
static SMALL_SHORT_48: [u16; 12] = cut(&SHORT_48, 96);
static SMALL_LONG_32: [u16; 43] = cut(&LONG_32, 768);
static SMALL_LONG_24: [u16; 43] = cut(&LONG_24, 768);
static SMALL_SHORT_24: [u16; 14] = cut(&SHORT_24, 96);
static SMALL_LONG_16: [u16; 39] = cut(&LONG_16, 768);
static SMALL_SHORT_16: [u16; 14] = cut(&SHORT_16, 96);
static SMALL_LONG_8: [u16; 37] = cut(&LONG_8, 768);
static SMALL_SHORT_8: [u16; 14] = cut(&SHORT_8, 96);

const LONG_96: [u16; 41] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 64, 72, 80, 88, 96, 108, 120, 132, 144,
    156, 172, 188, 212, 240, 276, 320, 384, 448, 512, 576, 640, 704, 768, 832, 896, 960, 1024,
];

const LONG_64: [u16; 47] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 64, 72, 80, 88, 100, 112, 124, 140, 156,
    172, 192, 216, 240, 268, 304, 344, 384, 424, 464, 504, 544, 584, 624, 664, 704, 744, 784, 824,
    864, 904, 944, 984, 1024,
];

const SHORT_64: [u16; 12] = [4, 8, 12, 16, 20, 24, 32, 40, 48, 64, 92, 128];

const LONG_48: [u16; 49] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 48, 56, 64, 72, 80, 88, 96, 108, 120, 132, 144, 160, 176,
    196, 216, 240, 264, 292, 320, 352, 384, 416, 448, 480, 512, 544, 576, 608, 640, 672, 704, 736,
    768, 800, 832, 864, 896, 928, 1024,
];

const SHORT_48: [u16; 14] = [4, 8, 12, 16, 20, 28, 36, 44, 56, 68, 80, 96, 112, 128];

const LONG_32: [u16; 51] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 48, 56, 64, 72, 80, 88, 96, 108, 120, 132, 144, 160, 176,
    196, 216, 240, 264, 292, 320, 352, 384, 416, 448, 480, 512, 544, 576, 608, 640, 672, 704, 736,
    768, 800, 832, 864, 896, 928, 960, 992, 1024,
];

const LONG_24: [u16; 47] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 52, 60, 68, 76, 84, 92, 100, 108, 116, 124, 136, 148,
    160, 172, 188, 204, 220, 240, 260, 284, 308, 336, 364, 396, 432, 468, 508, 552, 600, 652, 704,
    768, 832, 896, 960, 1024,
];

const SHORT_24: [u16; 15] = [4, 8, 12, 16, 20, 24, 28, 36, 44, 52, 64, 76, 92, 108, 128];

const LONG_16: [u16; 43] = [
    8, 16, 24, 32, 40, 48, 56, 64, 72, 80, 88, 100, 112, 124, 136, 148, 160, 172, 184, 196, 212,
    228, 244, 260, 280, 300, 320, 344, 368, 396, 424, 456, 492, 532, 572, 616, 664, 716, 772, 832,
    896, 960, 1024,
];

const SHORT_16: [u16; 15] = [4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 60, 72, 88, 108, 128];

const LONG_8: [u16; 40] = [
    12, 24, 36, 48, 60, 72, 84, 96, 108, 120, 132, 144, 156, 172, 188, 204, 220, 236, 252, 268,
    288, 308, 328, 348, 372, 396, 420, 448, 476, 508, 544, 580, 620, 664, 712, 764, 820, 880, 944,
    1024,
];

const SHORT_8: [u16; 15] = [4, 8, 12, 16, 20, 24, 28, 36, 44, 52, 60, 72, 88, 108, 128];

const LONG_512_48: [u16; 36] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 68, 76, 84, 92, 100, 112, 124, 136,
    148, 164, 184, 208, 236, 268, 300, 332, 364, 396, 428, 460, 512,
];
const LONG_512_32: [u16; 37] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 64, 72, 80, 88, 96, 108, 120, 132, 144,
    160, 176, 192, 212, 236, 260, 288, 320, 352, 384, 416, 448, 480, 512,
];
const LONG_512_24: [u16; 31] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 52, 60, 68, 80, 92, 104, 120, 140, 164, 192, 224,
    256, 288, 320, 352, 384, 416, 448, 480, 512,
];
const LONG_480_48: [u16; 35] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 64, 72, 80, 88, 96, 108, 120, 132, 144,
    156, 172, 188, 212, 240, 272, 304, 336, 368, 400, 432, 480,
];
const LONG_480_32: [u16; 37] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 64, 72, 80, 88, 96, 104, 112, 124,
    136, 148, 164, 180, 200, 224, 256, 288, 320, 352, 384, 416, 448, 480,
];
const LONG_480_24: [u16; 30] = [
    4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 52, 60, 68, 80, 92, 104, 120, 140, 164, 192, 224,
    256, 288, 320, 352, 384, 416, 448, 480,
];
