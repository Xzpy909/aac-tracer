<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/aac-tracer-logo-dark.svg">
    <img src="assets/aac-tracer-logo-light.svg" alt="aac-tracer" width="480">
  </picture>
</p>

# aac-tracer

An AAC audio decoder in pure Rust, with no dependencies and no unsafe code.

## Status

In development. What works:

- AAC-LC, the usual kind of AAC, with 8000 to 96000 Hz and up to 8 channels
- HE-AAC version 1 and 2, with high frequencies (SBR) and stereo from one channel (parametric
  stereo)
- AAC Main and AAC LTP, which predict from earlier blocks
- The music part of xHE-AAC (USAC), with one or two times the sample rate of the core
- Reading `.aac` files (ADTS), and packets from containers such as MP4 and Matroska

The sound is the same as with FFmpeg in the AAC-LC and HE-AAC version 1 files of its test suite. The
samples differ by 1 at most when both are rounded to 16 bits. Only noise that the format leaves to
the decoder is different, as it is random. Damaged files give errors, and never a panic.

Parametric stereo is the baseline version of the format. It leaves out the differences in phase, and
uses 20 bands when a file has 34. The samples of files that have these differ more from FFmpeg.

On one core of a desktop computer, a second of stereo sound takes about 0.4 milliseconds in AAC-LC
and 0.8 milliseconds in HE-AAC. xHE-AAC takes about 2.5 times as long as AAC-LC. A stereo decoder
keeps 25 KB for AAC-LC and 90 KB for HE-AAC.

xHE-AAC is not complete. Packets that need one of these give an error that says so:

- the speech part of the format, which is mainly for low bit rates
- stereo from one channel (MPEG Surround)
- the new kinds of high frequencies: harmonic, shaped in time, predicted, or with four times the
  sample rate
- blocks with 768 samples

The loudness that an xHE-AAC file can store is not used.

AAC SSR, LD and ELD, and blocks with 960 samples, are not supported. `.aac` files that say they
are SSR are decoded as AAC-LC, because they usually are. Real SSR would sound wrong.

After a damaged packet, the next one only fades in, like the first one of a file. xHE-AAC goes on at
the next packet that does not depend on the ones before.

In a few cases AAC Main and LTP differ from FFmpeg on purpose. FFmpeg uses old prediction flags for
bands that a packet of AAC Main does not store. In AAC LTP, it leaves out the prediction of a right
channel if the left one has none.

xHE-AAC was compared with FFmpeg 9.1 on random streams. Without high frequencies, the samples differ
by 1 at most in sound of normal loudness. High frequencies can differ a little more. These are the
main exceptions, where FFmpeg does not do what the format says:

- The noise of the first channel does not start from the number that the format gives.
- The part of the stereo prediction that is turned by a quarter of a wave is not right. FFmpeg mixes
  up the bands with and without prediction, and does not clear the values of the block before.
- Pairs of channels that share their high frequencies cannot be read.
- High frequencies are not made flatter when the file asks for it, and with eight envelopes they can
  keep tones from earlier blocks.
- When a stream starts, the packets that are repeated in the first one are not decoded. The sound
  only fades in then.
- Channels for low frequencies (LFE) are read with two bits too many.

## Use

```rust
use aac_tracer::{AdtsReader, Decoder};

let mut decoder = None;
for packet in AdtsReader::new(&file) {
    let packet = packet?;
    if decoder.is_none() {
        decoder = Some(Decoder::new(packet.config()?));
    }
    for frame in decoder.as_mut().unwrap().decode_adts(&packet)? {
        for (speaker, samples) in frame.speakers().iter().zip(frame.channels()) {
            // The samples of a channel, as `f32` from -1 to 1
        }
    }
}
```

For MP4 and Matroska, a demuxer gives the packets, and the settings for `AudioConfig::new`.

The example `aacdec` turns `.aac` and `.m4a` files into WAV files:

```
cargo run --release --example aacdec -- input.m4a output.wav
```

## Origin

The decoder is new code. How the format works was learned from the AAC decoder that PacketVideo
made for Android. The tables in `src/tables` are taken from it. For xHE-AAC, the source was libxaac,
which Ittiam Systems made for Android. The tables in `src/tables/usac.rs` are from there.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT), at your option.

The files in `src/tables` are an exception. They are licensed under the Apache License, Version 2.0
only. `usac.rs` is Copyright (C) 2018 The Android Open Source Project, and was originally developed
by Ittiam Systems. The others are Copyright (C) 1998-2009 PacketVideo.
