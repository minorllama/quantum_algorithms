use mceliece_lab::kem::*;

#[test]
fn exported_bytes_round_trip_and_zero_ciphertext_uses_implicit_rejection() {
    let (pk, sk) = keypair().unwrap();
    let pk = public_key_from_bytes(pk.as_ref()).unwrap();
    let sk = secret_key_from_bytes(sk.as_ref()).unwrap();
    let (ct, sent) = encapsulate(&pk).unwrap();
    let ct = ciphertext_from_bytes(ct.as_ref()).unwrap();
    assert_eq!(sent.as_ref(), decapsulate(&ct, &sk).as_ref());

    let invalid = ciphertext_from_bytes(&[0; CIPHERTEXT_BYTES]).unwrap();
    let first = decapsulate(&invalid, &sk);
    let second = decapsulate(&invalid, &sk);
    assert_eq!(first.as_ref(), second.as_ref());
    assert_ne!(first.as_ref(), sent.as_ref());
}

#[test]
fn rejects_wrong_lengths() {
    assert!(matches!(
        public_key_from_bytes(&[]),
        Err(KemError::Length { .. })
    ));
    assert!(matches!(
        secret_key_from_bytes(&[]),
        Err(KemError::Length { .. })
    ));
    assert!(matches!(
        ciphertext_from_bytes(&[]),
        Err(KemError::Length { .. })
    ));
}
