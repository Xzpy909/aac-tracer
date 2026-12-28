<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/aac-tracer-logo-dark.svg">
    <img src="assets/aac-tracer-logo-light.svg" alt="aac-tracer" width="480">
  </picture>
</p>

# aac-tracer

An AAC audio decoder in pure Rust, with no dependencies and no unsafe code.

## Status

What works:

- AAC-LC, the usual kind of AAC, with 8000 to 96000 Hz and up to 8 channels
- HE-AAC version 1 and 2, with high frequencies (SBR) and stereo from one channel (parametric
  stereo)
- AAC Main and AAC LTP, which predict from earlier blocks
- xHE-AAC (USAC) for music and speech, with all kinds of high frequencies: also harmonic, shaped in
  time, predicted, and with 8/3 or four times the sample rate of the core
- Stereo from one channel in xHE-AAC (MPEG Surround)
- AAC LD and AAC ELD, which have a low delay for calls, with 512 or 480 samples in a block. AAC ELD
  can have high frequencies
- Reading `.aac` files (ADTS), and packets from containers such as MP4 and Matroska

The sound is the same as with FFmpeg in the AAC-LC and HE-AAC version 1 files of its test suite. The
samples differ by 1 at most when both are rounded to 16 bits. Only noise that the format leaves to
the decoder is different, as it is random. Damaged files give errors, and never a panic.

Parametric stereo is the baseline version of the format. It leaves out the differences in phase, and
uses 20 bands when a file has 34. The samples of files that have these differ more from FFmpeg.

On one core of a desktop computer, a second of stereo sound takes about 0.4 milliseconds in AAC-LC
and 0.8 milliseconds in HE-AAC. xHE-AAC takes about 2.5 times as long as AAC-LC, and speech in it up
to 3 times as long as music. Stereo from one channel takes 1.4 to 1.8 times as long as two channels
with high frequencies, and files that can have harmonic ones take up to twice as long, even in
packets that do not use them. A stereo decoder keeps 25 KB for AAC-LC and 90 KB for HE-AAC.

In xHE-AAC, the loudness that a file can store is not used, and time warping is not supported. The
latter is not allowed in the profile that files usually have.

AAC SSR and blocks with 960 samples are not supported. AAC LD and ELD cannot have the extra
protection against errors that the format allows. AAC ELD can store more channels as MPEG Surround,
and then only the channels below that are decoded. LATM and LOAS streams cannot be read.

`.aac` files that say they are SSR are decoded as AAC-LC, because they usually are. Real SSR would
sound wrong.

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

FFmpeg does not have the speech part and stereo from one channel, so they were compared with FDK AAC
2.0.2 on random streams. In about 99 percent of the short pieces that were compared, the difference
is below 2 percent of the sound.

They were also compared on 37 files of music and speech from two encoders, exhale and libxaac, with 12
to 190 kbit/s. All of them decode without errors. FDK AAC refuses two of them, with predicted levels
and with high frequencies shaped in time. Here they use all bits of every packet, as they should. In
the other files without speech packets, the samples differ by 4 at most when both are rounded to 16
bits. With speech packets, the difference is about 30 to 47 dB below the sound. It comes from
rounding, because FDK AAC calculates with integers: speech repeats the sound before, and small
differences can grow with it.

These are the known exceptions for music and speech:

- FDK AAC keeps the window shape of the last music block in blocks of speech with a spectrum. Here
  it is always a sine, as in libxaac. This only matters if that music block has the other shape.
- In music blocks with mid and side channels, FDK AAC shapes the noise after it has made left and
  right, even when the file asks for the other order.
- After speech with pulses, a music block should have a correction. Without one, FDK AAC makes
  another transition.

And these are the ones for stereo from one channel:

- With a second channel for low frequencies, FDK AAC turns the phase of the second band in the wrong
  direction, unless the stream has 20 or 28 bands. If the sides also have a shape in time, all of
  its sound is 8 times too quiet.
- Phases can be calculated from those before and after them. FDK AAC gets other ones if these are
  stored as differences.
- The loudness of the sides in time can be stored in two precisions. FDK AAC always takes the first.
- With 7 bands in groups of 5, FDK AAC mixes up where the groups start.
- In about 1 of 13 streams with stored loudness in time, the sound differs for a short time where
  that starts. The reason is not known. Here it works as in libxaac.

Blocks with 768 samples were compared with FDK AAC in the same way, with the same result.

The new kinds of high frequencies were compared with FDK AAC too. In steady sounds, the difference is
about 0.1 percent. In sounds that are sometimes very quiet, FDK AAC adds rounding noise to harmonic
ones. These are the other exceptions:

- Harmonics can be made from two subbands that are one pitch apart. If that is just at the border of
  two subbands, rounding decides in FDK AAC which one is used. Here it is exact.
- If the high frequencies end at twice the frequency where they start, FDK AAC leaves the last
  subbands without harmonics.
- If only one channel of a pair has harmonics, FDK AAC can limit the other one in the wrong bands.
- Predicted levels are different for each time step, and FDK AAC makes them smooth in another way.
- There are two ways to predict levels. After a change from one to the other, up to 4 milliseconds
  differ. The reason is not known. Here it works as in libxaac.
- Predicted levels can go on into the next packet. If that one has none, the sound has a short gap,
  as in FDK AAC.

AAC LD and ELD were compared with FDK AAC, and the predictions of AAC LD, which FDK AAC does not
have, with FAAD2. The difference is 1 at most when the samples are rounded to 16 bits, except for
random noise. With random high frequencies it can be a little more, mostly where they come from very
quiet low ones. These are the exceptions:

- FDK AAC usually makes the high frequencies in a faster way, which is less exact. The comparison is
  with its other way (`AAC_QMF_LOWPOWER` set to 0).
- When a packet changes the bands of the high frequencies, FDK AAC forgets a part of the sound
  before. This can change that packet a little.
- If the channels of a pair have the same arrangement, FAAD2 leaves out the prediction of the right
  one.
- FAAD2 is not exact for predictions with 480 samples, so only the transform for them was tested.

## Use

```
cargo add aac-tracer
```

It needs Rust 1.82 or newer.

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
made for Android. The tables in `src/tables` are taken from it. For xHE-AAC, AAC LD and AAC ELD, the
source was libxaac, which Ittiam Systems made for Android. The tables in `src/tables/usac.rs`,
`src/tables/speech.rs`, `src/tables/surround.rs`, `src/tables/levels.rs` and
`src/tables/low_delay.rs` are from there, and so are the bands for AAC LD and ELD in
`src/tables/bands.rs`.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT), at your option.

The files in `src/tables` are an exception. They are licensed under the Apache License, Version 2.0
only. `usac.rs`, `speech.rs`, `surround.rs`, `levels.rs`, `low_delay.rs` and a part of `bands.rs`
are Copyright (C) 2018 The Android Open Source Project, and were originally developed by Ittiam
Systems. The others are Copyright (C) 1998-2009 PacketVideo.

The copyright and the credits are also in [NOTICE](NOTICE). Please keep that file when you pass the
decoder on.
