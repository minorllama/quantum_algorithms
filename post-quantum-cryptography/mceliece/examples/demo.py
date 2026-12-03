from hashlib import shake_256


# copy .so, cp ./target/debug/libmceliece.so  ./mceliece.so
# and add path 
import sys
sys.path.append(".") 


import mceliece as mceliece 



code = mceliece.LgCode(
    0b111,
    [2, 1, 1],
    [[0, 1], [1, 1], [2, 1], [3, 1], [3, 1, 1], [1, 2, 1]],
)
word = code.encode([1, 0])
received = word.copy()
received[4] ^= 1
assert code.syndrome(received) == [1, 0]
assert code.decode(received) == (word, [4])
print(f"LG code [{code.length}, {code.dimension}] corrected position 4")

pk, sk = mceliece.keypair()
assert isinstance(pk, bytes) and isinstance(sk, bytes)
assert (len(pk), len(sk)) == (mceliece.PUBLIC_KEY_BYTES, mceliece.SECRET_KEY_BYTES)
ct, sender = mceliece.encapsulate(pk)
assert isinstance(ct, bytes) and isinstance(sender, bytes)
assert (len(ct), len(sender)) == (mceliece.CIPHERTEXT_BYTES, mceliece.SHARED_SECRET_BYTES)
assert mceliece.decapsulate(ct, sk) == sender

# A zero syndrome cannot come from a weight-64 error. Independently check
# the specified fallback formula, using the last 3488 / 8 bytes of sk.
invalid = bytes(mceliece.CIPHERTEXT_BYTES)
fallback = shake_256(b"\x00" + sk[-(3488 // 8):] + invalid).digest(mceliece.SHARED_SECRET_BYTES)
assert mceliece.decapsulate(invalid, sk) == fallback
try:
    mceliece.decapsulate(ct[:-1], sk)
except ValueError:
    pass
else:
    raise AssertionError("expected malformed ciphertext length to fail")
print(f"{mceliece.PARAMETER_SET} established a {len(sender)}-byte shared secret")
