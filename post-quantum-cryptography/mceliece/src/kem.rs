//! Classic McEliece mceliece348864 backed by classic-mceliece-rust.
pub use classic_mceliece_rust::{
    Ciphertext, PublicKey, SecretKey, SharedSecret, CRYPTO_BYTES as SHARED_SECRET_BYTES,
    CRYPTO_CIPHERTEXTBYTES as CIPHERTEXT_BYTES, CRYPTO_PUBLICKEYBYTES as PUBLIC_KEY_BYTES,
    CRYPTO_SECRETKEYBYTES as SECRET_KEY_BYTES,
};
use rand::{
    rngs::{OsRng, StdRng},
    SeedableRng,
};
use std::{error::Error, fmt, thread};

pub const PARAMETER_SET: &str = classic_mceliece_rust::CRYPTO_PRIMITIVE;

#[derive(Debug)]
pub enum KemError {
    Length {
        object: &'static str,
        expected: usize,
        actual: usize,
    },
    Randomness(rand::Error),
    Worker(std::io::Error),
    WorkerPanicked,
}

impl fmt::Display for KemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length {
                object,
                expected,
                actual,
            } => {
                write!(f, "{object} must have {expected} bytes, got {actual}")
            }
            Self::Randomness(error) => write!(f, "could not seed KEM randomness: {error}"),
            Self::Worker(error) => write!(f, "could not start key-generation worker: {error}"),
            Self::WorkerPanicked => f.write_str("key-generation worker panicked"),
        }
    }
}

impl Error for KemError {}

pub fn keypair() -> Result<(PublicKey<'static>, SecretKey<'static>), KemError> {
    // Keep the large key-generation scratch space off the caller's stack.
    thread::Builder::new()
        .stack_size(4 * 1024 * 1024)
        .spawn(|| {
            let mut rng = StdRng::from_rng(OsRng).map_err(KemError::Randomness)?;
            Ok(classic_mceliece_rust::keypair_boxed(&mut rng))
        })
        .map_err(KemError::Worker)?
        .join()
        .map_err(|_| KemError::WorkerPanicked)?
}

pub fn encapsulate(pk: &PublicKey<'_>) -> Result<(Ciphertext, SharedSecret<'static>), KemError> {
    let mut rng = StdRng::from_rng(OsRng).map_err(KemError::Randomness)?;
    Ok(classic_mceliece_rust::encapsulate_boxed(pk, &mut rng))
}

/// Same-length invalid ciphertexts use the backend's implicit rejection.
pub fn decapsulate(ct: &Ciphertext, sk: &SecretKey<'_>) -> SharedSecret<'static> {
    classic_mceliece_rust::decapsulate_boxed(ct, sk)
}

pub fn public_key_from_bytes(bytes: &[u8]) -> Result<PublicKey<'static>, KemError> {
    boxed_array(bytes, "public key").map(PublicKey::from)
}

pub fn secret_key_from_bytes(bytes: &[u8]) -> Result<SecretKey<'static>, KemError> {
    boxed_array(bytes, "secret key").map(SecretKey::from)
}

pub fn ciphertext_from_bytes(bytes: &[u8]) -> Result<Ciphertext, KemError> {
    let array: [u8; CIPHERTEXT_BYTES] = bytes.try_into().map_err(|_| KemError::Length {
        object: "ciphertext",
        expected: CIPHERTEXT_BYTES,
        actual: bytes.len(),
    })?;
    Ok(Ciphertext::from(array))
}

fn boxed_array<const N: usize>(
    bytes: &[u8],
    object: &'static str,
) -> Result<Box<[u8; N]>, KemError> {
    if bytes.len() != N {
        return Err(KemError::Length {
            object,
            expected: N,
            actual: bytes.len(),
        });
    }
    Ok(bytes
        .to_vec()
        .into_boxed_slice()
        .try_into()
        .expect("length checked"))
}
