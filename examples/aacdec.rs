//! Decodes an AAC file and writes a WAV file.
//!
//! Usage: `aacdec INPUT [OUTPUT]`. The input is an `.aac` file with ADTS packets, or an MP4 file
//! such as `.m4a`. Without an output, it only shows what is in the file.

use aac_tracer::{AdtsReader, AudioConfig, DecodeError, Decoder, Frame};
use std::error::Error;

#[path = "../tests/support/mp4.rs"]
mod mp4;

fn main() -> Result<(), Box<dyn Error>> {
    let mut arguments = std::env::args().skip(1);
    let input = arguments.next().ok_or("usage: aacdec INPUT [OUTPUT]")?;
    let file = std::fs::read(input)?;

    let mut output = Output::default();
    let start = std::time::Instant::now();
    if let Some((config, packets)) = mp4::read(&file) {
        let mut decoder = Decoder::new(AudioConfig::new(&config)?);
        for packet in packets {
            output.add(decoder.decode(packet).map(|frame| vec![frame]));
        }
    } else {
        let mut decoder = None;
        for packet in AdtsReader::new(&file) {
            output.add(packet.and_then(|packet| {
                if decoder.is_none() {
                    decoder = Some(Decoder::new(packet.config()?));
                }
                decoder.as_mut().unwrap().decode_adts(&packet)
            }));
        }
    }
    let seconds = start.elapsed().as_secs_f64();

    let last = output.frames.last().ok_or("there is no sound")?;
    println!("{} Hz, {:?}", last.sample_rate(), last.speakers());
    println!("{} frames and {} errors in {seconds:.3} seconds", output.frames.len(), output.errors);
    if let Some(path) = arguments.next() {
        std::fs::write(path, output.wav())?;
    }
    Ok(())
}

#[derive(Default)]
struct Output {
    frames: Vec<Frame>,
    errors: usize,
}

impl Output {
    fn add(&mut self, result: Result<Vec<Frame>, DecodeError>) {
        match result {
            Ok(frames) => self.frames.extend(frames),
            Err(error) => {
                if self.errors == 0 {
                    eprintln!("after {} frames: {error}", self.frames.len());
                }
                self.errors += 1;
            }
        }
    }

    fn wav(&self) -> Vec<u8> {
        let last = self.frames.last().expect("there is a frame");
        let (rate, channels) = (last.sample_rate(), last.channels().len());
        let samples: Vec<u8> = self
            .frames
            .iter()
            .flat_map(|frame| adapt(frame, rate, channels))
            .flat_map(i16::to_le_bytes)
            .collect();
        let size = samples.len() as u32;
        let mut wav = Vec::with_capacity(44 + samples.len());
        wav.extend(b"RIFF");
        wav.extend((size + 36).to_le_bytes());
        wav.extend(b"WAVEfmt \x10\0\0\0\x01\0");
        wav.extend((channels as u16).to_le_bytes());
        wav.extend(rate.to_le_bytes());
        wav.extend((rate * channels as u32 * 2).to_le_bytes());
        wav.extend((channels as u16 * 2).to_le_bytes());
        wav.extend(b"\x10\0data");
        wav.extend(size.to_le_bytes());
        wav.extend(&samples);
        wav
    }
}

/// HE-AAC can start as plain AAC. This gives the first frames the form of the others, by repeating
/// samples and channels.
fn adapt(frame: &Frame, rate: u32, channels: usize) -> Vec<i16> {
    if (frame.sample_rate(), frame.channels().len()) == (rate, channels) {
        return frame.to_i16();
    }
    let samples = frame.to_i16();
    let repeat = (rate / frame.sample_rate()).max(1) as usize;
    let columns = samples.chunks_exact(frame.channels().len());
    columns
        .flat_map(|column| std::iter::repeat_n(column, repeat))
        .flat_map(|column| column.iter().cycle().take(channels).copied())
        .collect()
}
