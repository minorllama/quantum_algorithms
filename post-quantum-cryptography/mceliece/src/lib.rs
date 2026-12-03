//! Generalized binary Goppa codes and a Rust-backed Classic McEliece KEM.
mod algebra;
pub mod kem;
pub mod lg;

#[cfg(feature = "python")]
mod python;
