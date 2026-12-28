//! Decodes small files and compares the sound.

use aac_tracer::{AdtsReader, AudioConfig, DecodeError, Decoder, Frame, Speaker};

#[path = "support/mp4.rs"]
mod mp4;

const STEREO: &[u8] = include_bytes!("data/stereo.aac");
const MONO: &[u8] = include_bytes!("data/mono.aac");
const NOISE: &[u8] = include_bytes!("data/noise.aac");
/// HE-AAC version 1 and 2. The low frequencies are from an encoder, and the rest is random.
const EXTENDED: &[u8] = include_bytes!("data/extended.aac");
const PARAMETRIC: &[u8] = include_bytes!("data/parametric.aac");
/// AAC Main and AAC LTP. The predictions are random, so they do not make the files smaller.
const MAIN: &[u8] = include_bytes!("data/main.aac");
const LONG_TERM: &[u8] = include_bytes!("data/ltp.aac");
/// xHE-AAC with random content. `USAC_CHANGE` has other settings from its fifth packet on.
const USAC: &[u8] = include_bytes!("data/usac.m4a");
const USAC_HIGH: &[u8] = include_bytes!("data/usac-high.m4a");
const USAC_CHANGE: &[u8] = include_bytes!("data/usac-change.m4a");
const USAC_NOISE: &[u8] = include_bytes!("data/usac-noise.m4a");
/// Both channels change between music and speech, each one at its own time.
const USAC_SPEECH: &[u8] = include_bytes!("data/usac-speech.m4a");
/// xHE-AAC with both sides made from one channel, in different forms. The last one has a second
/// channel for the low frequencies.
const USAC_SIDES: &[u8] = include_bytes!("data/usac-sides.m4a");
const USAC_SIDES_SHAPE: &[u8] = include_bytes!("data/usac-sides-shape.m4a");
const USAC_SIDES_REST: &[u8] = include_bytes!("data/usac-sides-rest.m4a");
/// The new kinds of high frequencies in xHE-AAC: harmonics, levels that are predicted from the low
/// frequencies, and four times the sample rate of the core.
const USAC_HARMONIC: &[u8] = include_bytes!("data/usac-harmonic.m4a");
const USAC_PREDICTED: &[u8] = include_bytes!("data/usac-predicted.m4a");
const USAC_FOUR_TIMES: &[u8] = include_bytes!("data/usac-four-times.m4a");
const USAC_SMALL: &[u8] = include_bytes!("data/usac-small.m4a");
const USAC_SMALL_HIGH: &[u8] = include_bytes!("data/usac-small-high.m4a");
/// AAC LD and AAC ELD. The predictions of the first one and the high frequencies are random. The last
/// one has the same sample rate as its core.
const LOW_DELAY: &[u8] = include_bytes!("data/low-delay.m4a");
const ENHANCED: &[u8] = include_bytes!("data/enhanced.m4a");
const ENHANCED_HIGH: &[u8] = include_bytes!("data/enhanced-high.m4a");
const ENHANCED_HIGH_SAME: &[u8] = include_bytes!("data/enhanced-high-same.m4a");
const SURROUND: &[u8] = include_bytes!("data/surround.m4a");

fn decode_adts(file: &[u8]) -> Vec<Result<Vec<Frame>, DecodeError>> {
    let mut decoder: Option<Decoder> = None;
    AdtsReader::new(file)
        .map(|packet| {
            let packet = packet?;
            if decoder.is_none() {
                decoder = Some(Decoder::new(packet.config()?));
            }
            decoder.as_mut().unwrap().decode_adts(&packet)
        })
        .collect()
}

/// The frames of an MP4 file without damage.
fn decode_mp4(file: &[u8]) -> Vec<Frame> {
    let (config, packets) = mp4::read(file).unwrap();
    let mut decoder = Decoder::new(AudioConfig::new(&config).unwrap());
    packets.iter().map(|packet| decoder.decode(packet).unwrap()).collect()
}

/// All samples of a file without damage.
fn samples(file: &[u8]) -> Vec<i16> {
    let frames = match file.get(4..8) {
        Some(b"ftyp") => decode_mp4(file),
        _ => decode_adts(file).into_iter().flat_map(Result::unwrap).collect(),
    };
    frames.iter().flat_map(Frame::to_i16).collect()
}

/// Most of the expected files were made with FFmpeg.
fn check(file: &[u8], expected: &[u8]) {
    check_after(0, file, expected);
}

/// Like `check`, but leaves out the first samples.
fn check_after(start: usize, file: &[u8], expected: &[u8]) {
    let samples = samples(file);
    let expected: Vec<i16> =
        expected.chunks_exact(2).map(|b| i16::from_le_bytes([b[0], b[1]])).collect();
    assert_eq!(samples.len(), expected.len());
    for (i, (a, b)) in samples.iter().zip(&expected).enumerate().skip(start) {
        assert!(a.abs_diff(*b) <= 1, "sample {i} is {a} and not {b}");
    }
}

#[test]
fn decoders_can_move_to_other_threads() {
    fn check<T: Send + Sync>() {}
    check::<Decoder>();
}

#[test]
fn stereo() {
    check(STEREO, include_bytes!("data/stereo.s16"));
}

#[test]
fn mono() {
    check(MONO, include_bytes!("data/mono.s16"));
}

#[test]
fn prediction_of_coefficients() {
    check(MAIN, include_bytes!("data/main.s16"));
}

#[test]
fn prediction_from_earlier_sound() {
    check(LONG_TERM, include_bytes!("data/ltp.s16"));
}

#[test]
fn repeated_predictions_stay_finite() {
    for file in [MAIN, LONG_TERM] {
        let packets: Vec<_> = AdtsReader::new(file).map(Result::unwrap).collect();
        let mut decoder = Decoder::new(packets[0].config().unwrap());
        for packet in packets.iter().flat_map(|packet| std::iter::repeat_n(packet, 200)) {
            for frame in decoder.decode_adts(packet).unwrap() {
                assert!(frame.channels().iter().flatten().all(|sample| sample.is_finite()));
            }
        }
    }
}

#[test]
fn high_frequencies() {
    check(EXTENDED, include_bytes!("data/extended.s16"));
    let frame = &decode_adts(EXTENDED).remove(0).unwrap()[0];
    assert_eq!((frame.sample_rate(), frame.channels()[0].len()), (22050, 2048));
}

#[test]
fn stereo_from_one_channel() {
    // FFmpeg starts the stereo image from silence, so the first block is not the same.
    check_after(2 * 2048, PARAMETRIC, include_bytes!("data/parametric.s16"));
    let frame = &decode_adts(PARAMETRIC).remove(0).unwrap()[0];
    assert_eq!(frame.speakers(), [Speaker::FrontLeft, Speaker::FrontRight]);
    assert_eq!((frame.sample_rate(), frame.channels()[1].len()), (48000, 2048));
}

#[test]
fn low_delay() {
    let format = |file| {
        let frame = &decode_mp4(file)[0];
        (frame.sample_rate(), frame.channels().len(), frame.len())
    };
    check(LOW_DELAY, include_bytes!("data/low-delay.s16"));
    assert_eq!(format(LOW_DELAY), (32000, 2, 512));
    check(ENHANCED, include_bytes!("data/enhanced.s16"));
    assert_eq!(format(ENHANCED), (44100, 2, 480));
    check(ENHANCED_HIGH, include_bytes!("data/enhanced-high.s16"));
    assert_eq!(format(ENHANCED_HIGH), (32000, 2, 1024));
    check(ENHANCED_HIGH_SAME, include_bytes!("data/enhanced-high-same.s16"));
    assert_eq!(format(ENHANCED_HIGH_SAME), (32000, 1, 480));
}

#[test]
fn usac() {
    check(USAC, include_bytes!("data/usac.s16"));
}

#[test]
fn usac_with_high_frequencies() {
    check(USAC_HIGH, include_bytes!("data/usac-high.s16"));
    let frame = &decode_mp4(USAC_HIGH)[0];
    assert_eq!((frame.sample_rate(), frame.channels()[0].len()), (48000, 2048));
}

/// The new settings come with a copy of the packet before, so the sound does not have to fade in.
#[test]
fn usac_with_new_settings() {
    check(USAC_CHANGE, include_bytes!("data/usac-change.s16"));
    let forms = decode_mp4(USAC_CHANGE)
        .iter()
        .map(|frame| (frame.sample_rate(), frame.channels().len()))
        .collect::<Vec<_>>();
    assert_eq!(forms[..4], [(44100, 2); 4]);
    assert_eq!(forms[4..], [(48000, 1); 7]);
}

/// FFmpeg makes other noise and another stereo image, so the expected file was made with FDK AAC.
/// It begins with another window shape, so the first block is not the same.
#[test]
fn usac_with_noise_and_turned_prediction() {
    check_after(2 * 1024, USAC_NOISE, include_bytes!("data/usac-noise.s16"));
}

/// FFmpeg has no speech part, and the samples of FDK AAC are less exact. So this file was made with
/// this decoder. The difference to FDK AAC was at most 3 percent of the sound.
#[test]
fn usac_with_speech() {
    check(USAC_SPEECH, include_bytes!("data/usac-speech.s16"));
}

/// FFmpeg does not have this either, so these files were made with this decoder too. The difference
/// to FDK AAC was at most 1 percent of the sound, from the third packet on.
#[test]
fn usac_with_stereo_from_one_channel() {
    check(USAC_SIDES, include_bytes!("data/usac-sides.s16"));
    check(USAC_SIDES_SHAPE, include_bytes!("data/usac-sides-shape.s16"));
    check(USAC_SIDES_REST, include_bytes!("data/usac-sides-rest.s16"));
    let frame = &decode_mp4(USAC_SIDES)[0];
    assert_eq!(frame.speakers(), [Speaker::FrontLeft, Speaker::FrontRight]);
    assert_eq!((frame.sample_rate(), frame.channels()[1].len()), (44100, 2048));
}

/// These files were made with this decoder. The difference to FDK AAC was at most 0.2 percent of the
/// sound, from the fourth packet on.
#[test]
fn usac_with_new_high_frequencies() {
    check(USAC_HARMONIC, include_bytes!("data/usac-harmonic.s16"));
    check(USAC_PREDICTED, include_bytes!("data/usac-predicted.s16"));
    // This one has stereo from one channel too.
    check(USAC_FOUR_TIMES, include_bytes!("data/usac-four-times.s16"));
    let frame = &decode_mp4(USAC_FOUR_TIMES)[0];
    assert_eq!((frame.sample_rate(), frame.channels()[1].len()), (44100, 4096));
}

#[test]
fn usac_with_small_blocks() {
    // Both have music and speech.
    check(USAC_SMALL, include_bytes!("data/usac-small.s16"));
    let frame = &decode_mp4(USAC_SMALL)[0];
    assert_eq!((frame.sample_rate(), frame.channels()[0].len()), (16000, 768));
    check(USAC_SMALL_HIGH, include_bytes!("data/usac-small-high.s16"));
    let frame = &decode_mp4(USAC_SMALL_HIGH)[0];
    assert_eq!((frame.sample_rate(), frame.channels()[0].len()), (44100, 2048));
}

#[test]
fn usac_goes_on_at_an_independent_packet() {
    let (config, packets) = mp4::read(USAC_CHANGE).unwrap();
    let whole = decode_mp4(USAC_CHANGE);
    let mut decoder = Decoder::new(AudioConfig::new(&config).unwrap());
    // This packet needs the one before it.
    assert!(matches!(decoder.decode(packets[3]), Err(DecodeError::Invalid(_))));
    for (packet, frame) in packets.iter().zip(&whole).skip(4) {
        assert_eq!(decoder.decode(packet).as_ref(), Ok(frame));
    }
}

#[test]
fn noise_is_as_loud_as_the_original() {
    // Noise is different in every decoder, so only the energy can be compared.
    let energy = |samples: &[i16]| samples.iter().map(|&s| f64::from(s).powi(2)).sum::<f64>();
    let ratio = energy(&samples(NOISE)) / energy(&samples(STEREO));
    assert!((0.8..1.25).contains(&ratio), "{ratio}");
}

#[test]
fn channels_go_to_their_speakers() {
    let frames = decode_mp4(SURROUND);
    let tones = [
        (Speaker::FrontLeft, 300.0),
        (Speaker::FrontRight, 500.0),
        (Speaker::FrontCenter, 700.0),
        (Speaker::LowFrequency, 60.0),
        (Speaker::BackLeft, 1100.0),
        (Speaker::BackRight, 1300.0),
    ];
    let frame = &frames[4];
    assert_eq!(frame.speakers(), tones.map(|tone| tone.0));
    for (samples, (speaker, tone)) in frame.channels().iter().zip(tones) {
        let strength = |frequency: f32| {
            let step = 2.0 * std::f32::consts::PI * frequency / 44100.0;
            let part = |f: fn(f32) -> f32| -> f32 {
                samples.iter().enumerate().map(|(i, s)| s * f(step * i as f32)).sum()
            };
            part(f32::cos).hypot(part(f32::sin))
        };
        let strongest = tones.iter().max_by(|a, b| strength(a.1).total_cmp(&strength(b.1)));
        assert_eq!(strongest.unwrap().1, tone, "{speaker:?}");
    }
}

/// Numbers without a pattern.
struct Random(u64);

impl Random {
    fn below(&mut self, limit: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as usize % limit
    }
}

/// How often to damage each file. It takes more with `AAC_TRACER_ROUNDS`.
fn rounds() -> usize {
    std::env::var("AAC_TRACER_ROUNDS").map_or(200, |rounds| rounds.parse().unwrap())
}

#[test]
fn damaged_files_do_not_panic() {
    let mut random = Random(1);
    for file in [STEREO, MONO, NOISE, EXTENDED, PARAMETRIC, MAIN, LONG_TERM] {
        for _ in 0..rounds() {
            let mut damaged = file.to_vec();
            for _ in 0..=random.below(30) {
                let position = random.below(damaged.len());
                damaged[position] ^= 1 << random.below(8);
            }
            damaged.truncate(damaged.len() - random.below(100));
            for frame in decode_adts(&damaged).into_iter().flatten().flatten() {
                assert!(frame.channels().iter().flatten().all(|sample| sample.is_finite()));
            }
        }
    }
}

#[test]
fn random_packets_do_not_panic() {
    let mut random = Random(2);
    let files = [
        SURROUND,
        USAC,
        USAC_HIGH,
        USAC_CHANGE,
        USAC_NOISE,
        USAC_SPEECH,
        USAC_SIDES,
        USAC_SIDES_SHAPE,
        USAC_SIDES_REST,
        USAC_HARMONIC,
        USAC_PREDICTED,
        USAC_FOUR_TIMES,
        USAC_SMALL,
        USAC_SMALL_HIGH,
        LOW_DELAY,
        ENHANCED,
        ENHANCED_HIGH,
        ENHANCED_HIGH_SAME,
    ];
    let files = files.map(|file| mp4::read(file).unwrap());
    for i in 0..files.len() * rounds() {
        let (config, packets) = &files[i % files.len()];
        let mut config = config.clone();
        // Most changed settings of xHE-AAC are not supported, so they are changed less often.
        if i % 2 == 0 {
            let position = random.below(config.len());
            config[position] ^= 1 << random.below(8);
        }
        let Ok(config) = AudioConfig::new(&config) else { continue };
        let mut decoder = Decoder::new(config);
        for packet in packets {
            let mut packet = packet.to_vec();
            for _ in 0..=random.below(4) {
                let position = random.below(packet.len());
                packet[position] = random.below(256) as u8;
            }
            if let Ok(frame) = decoder.decode(&packet) {
                assert!(frame.channels().iter().flatten().all(|sample| sample.is_finite()));
            }
        }
        for size in [10, 100, 1000] {
            let packet: Vec<u8> = (0..size).map(|_| random.below(256) as u8).collect();
            let _ = decoder.decode(&packet);
        }
    }
}

#[test]
fn goes_on_after_a_damaged_packet() {
    let whole = decode_adts(STEREO);
    let mut damaged = STEREO.to_vec();
    let packets: Vec<_> = AdtsReader::new(STEREO).map(Result::unwrap).collect();
    // The content of the sixth packet
    let start = packets[5].data.as_ptr() as usize - STEREO.as_ptr() as usize;
    damaged[start..start + 40].fill(0xff);
    let result = decode_adts(&damaged);
    assert_eq!(result.len(), whole.len());
    assert!(result[5].is_err());
    assert_eq!(result[8..], whole[8..]);

    // The packet after the damaged one is decoded like the first one of a file.
    let mut decoder = Decoder::new(packets[6].config().unwrap());
    assert_eq!(result[6], decoder.decode_adts(&packets[6]));
}
