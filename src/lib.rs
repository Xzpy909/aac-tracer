//! An AAC audio decoder in pure Rust, with no dependencies and no unsafe code.
//!
//! [`Decoder`] takes the packets of a stream and gives sound. For `.aac` files, [`AdtsReader`]
//! finds the packets. For MP4 and Matroska they come from a demuxer, together with the settings
//! for [`AudioConfig::new`].
//!
//! ```
//! use aac_tracer::{AdtsReader, DecodeError, Decoder};
//!
//! fn play(file: &[u8]) -> Result<(), DecodeError> {
//!     let mut decoder = None;
//!     for packet in AdtsReader::new(file) {
//!         let packet = packet?;
//!         if decoder.is_none() {
//!             decoder = Some(Decoder::new(packet.config()?));
//!         }
//!         for frame in decoder.as_mut().unwrap().decode_adts(&packet)? {
//!             for (speaker, samples) in frame.speakers().iter().zip(frame.channels()) {
//!                 println!("{speaker:?}: {} samples", samples.len());
//!             }
//!         }
//!     }
//!     Ok(())
//! }
//! ```
//!
//! Damaged files give errors, never a panic. After an error, decoding can go on with the next
//! packet.

mod adts;
mod bits;
mod channel;
mod channels;
mod config;
mod coupling;
mod decoder;
mod error;
mod filterbank;
mod frame;
mod highs;
mod parametric;
mod pieces;
mod prediction;
mod shaping;
mod stereo;
mod subbands;
mod tables;
mod usac;

pub use adts::{AdtsPacket, AdtsReader};
pub use channels::Speaker;
pub use config::AudioConfig;
pub use decoder::Decoder;
pub use error::DecodeError;
pub use frame::Frame;
