//! Tables that the format defines.

pub(crate) mod bands;
pub(crate) mod huffman;
#[allow(clippy::excessive_precision)]
pub(crate) mod levels;
#[allow(clippy::approx_constant, clippy::excessive_precision)]
pub(crate) mod low_delay;
#[allow(clippy::excessive_precision)]
pub(crate) mod speech;
#[allow(clippy::excessive_precision)]
pub(crate) mod subbands;
pub(crate) mod surround;
pub(crate) mod trees;
pub(crate) mod usac;
