//! An AAC audio decoder in pure Rust, with no dependencies and no unsafe code.
//!
//! The decoder itself is not here yet. [`AdtsReader`] splits `.aac` files into packets.

mod adts;
mod bits;
mod error;

pub use adts::{AdtsPacket, AdtsReader};
pub use error::DecodeError;
