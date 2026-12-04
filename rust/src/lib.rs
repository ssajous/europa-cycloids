//! Numerical core for fitting tidal stress models to Europa's cycloids.
//!
//! The modules here are plain Rust. The Python bindings live in `bindings` and are compiled only with the `python`
//! feature (on by default), so the math can be tested with `cargo test --no-default-features`.

// `!(stress > 0.0)` is used on purpose where a NaN stress must be treated like a non-positive one, as in the Python
// code this crate ports.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod bezier;
pub mod fieldfile;
pub mod matching;
pub mod metrics;
pub mod optimizer;
pub mod rng;
pub mod stress;

#[cfg(feature = "python")]
mod bindings;
