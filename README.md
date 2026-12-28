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
- Reading `.aac` files (ADTS), and packets from containers such as MP4 and Matroska

The sound is the same as with FFmpeg in the AAC-LC and HE-AAC version 1 files of its test suite. The
samples differ by 1 at most when both are rounded to 16 bits. Only noise that the format leaves to
the decoder is different, as it is random. Damaged files give errors, and never a panic.

Parametric stereo is the baseline version of the format. It leaves out the differences in phase, and
uses 20 bands when a file has 34. The samples of files that have these differ more from FFmpeg.

On one core of a desktop computer, a second of stereo sound takes about 0.4 milliseconds in AAC-LC
and 0.8 milliseconds in HE-AAC. A stereo decoder keeps 25 KB for AAC-LC and 90 KB for HE-AAC.

xHE-AAC (USAC) may follow later.

AAC SSR, LD, ELD and USAC, and blocks with 960 samples, are not supported. `.aac` files that say they
are SSR are decoded as AAC-LC, because they usually are. Real SSR would sound wrong.

After a damaged packet, the next one only fades in, like the first one of a file.

In a few cases AAC Main and LTP differ from FFmpeg on purpose. FFmpeg uses old prediction flags for
bands that a packet of AAC Main does not store. In AAC LTP, it leaves out the prediction of a right
channel if the left one has none.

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
made for Android. The tables in `src/tables` are taken from it.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT), at your option.

The files in `src/tables` are an exception. They are Copyright (C) 1998-2009 PacketVideo, and
licensed under the Apache License, Version 2.0 only.
