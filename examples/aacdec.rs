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

    let first = output.first.as_ref().ok_or("there is no sound")?;
    println!("{} Hz, {:?}", first.sample_rate(), first.speakers());
    println!("{} frames and {} errors in {seconds:.3} seconds", output.frames, output.errors);
    if let Some(path) = arguments.next() {
        std::fs::write(path, output.wav())?;
    }
    Ok(())
}

#[derive(Default)]
struct Output {
    first: Option<Frame>,
    frames: usize,
    errors: usize,
    samples: Vec<u8>,
}

impl Output {
    fn add(&mut self, result: Result<Vec<Frame>, DecodeError>) {
        match result {
            Ok(frames) => {
                for frame in frames {
                    self.frames += 1;
                    self.samples.extend(frame.to_i16().iter().flat_map(|s| s.to_le_bytes()));
                    self.first.get_or_insert(frame);
                }
            }
            Err(error) => {
                if self.errors == 0 {
                    eprintln!("after {} frames: {error}", self.frames);
                }
                self.errors += 1;
            }
        }
    }

    fn wav(&self) -> Vec<u8> {
        let first = self.first.as_ref().expect("there is a frame");
        let channels = first.channels().len() as u16;
        let size = self.samples.len() as u32;
        let mut wav = Vec::with_capacity(44 + self.samples.len());
        wav.extend(b"RIFF");
        wav.extend((size + 36).to_le_bytes());
        wav.extend(b"WAVEfmt \x10\0\0\0\x01\0");
        wav.extend(channels.to_le_bytes());
        wav.extend(first.sample_rate().to_le_bytes());
        wav.extend((first.sample_rate() * u32::from(channels) * 2).to_le_bytes());
        wav.extend((channels * 2).to_le_bytes());
        wav.extend(b"\x10\0data");
        wav.extend(size.to_le_bytes());
        wav.extend(&self.samples);
        wav
    }
}
