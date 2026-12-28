# Changelog

The versions follow [Semantic Versioning](https://semver.org).

## Unreleased

- A `NOTICE` file has the copyright and credits the sources of the tables. The license is the same.

## 1.0.0

The first release. It decodes:

- AAC-LC, AAC Main and AAC LTP
- HE-AAC version 1 and 2
- xHE-AAC (USAC), with music, speech, stereo from one channel and all kinds of high frequencies
- AAC LD and AAC ELD
- `.aac` files (ADTS), and packets from containers such as MP4 and Matroska

It has no dependencies and no unsafe code, and needs Rust 1.82 or newer.

Known limits:

- AAC SSR is not supported. `.aac` files that say they are SSR are decoded as AAC-LC.
- Blocks with 960 samples are not supported.
- Streams with the extra protection against errors are not supported.
- If AAC ELD stores more channels as MPEG Surround, only the channels below that are decoded.
- In xHE-AAC, the stored loudness is not used, and time warping is not supported.
- Parametric stereo is the baseline version of the format.
- LATM and LOAS streams cannot be read.
