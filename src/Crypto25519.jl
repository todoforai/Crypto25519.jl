"""
    Crypto25519

Pure Julia implementation of the modern Bernstein crypto suite:

- **X25519**: Diffie-Hellman key exchange (RFC 7748)
- **Ed25519**: Digital signatures (RFC 8032)
- **ChaCha20**: Stream cipher (RFC 8439)
- **Poly1305**: Message authentication code (RFC 8439)
- **ChaCha20-Poly1305**: AEAD construction (RFC 8439)

Only dependency: SHA.jl (stdlib) for SHA-512 used by Ed25519.
StaticArrays.jl for stack-allocated fixed-size buffers (static-compilation friendly).

# Examples
```julia
# X25519 key exchange
sk, pk = x25519_keypair()
shared = x25519(my_sk, their_pk)

# Ed25519 signatures
sk, pk = ed25519_keypair()
sig = ed25519_sign(message, sk)
ed25519_verify(sig, message, pk) || error("bad signature")

# AEAD encryption
ct = chacha20_poly1305_encrypt(key, nonce, plaintext, aad)
pt = chacha20_poly1305_decrypt(key, nonce, ct, aad)
```
"""
module Crypto25519

using SHA: sha2_512
using Random: RandomDevice
using StaticArrays: MVector

export x25519, x25519_public_key, x25519_keypair
export ed25519_keypair, ed25519_sign, ed25519_verify
export chacha20_encrypt, chacha20_decrypt
export chacha20_block!, chacha20_xor!
export poly1305_mac, poly1305_mac!
export chacha20_poly1305_encrypt, chacha20_poly1305_decrypt
export chacha20_poly1305_encrypt!, chacha20_poly1305_decrypt!
export x25519_scalar_mult!
export Poly1305State, poly1305_update!, poly1305_pad16!, poly1305_update_len!, poly1305_finish!

include("field25519.jl")
include("curve25519.jl")
include("x25519.jl")
include("ed25519.jl")
include("chacha20.jl")
include("poly1305.jl")
include("chacha20poly1305.jl")

end # module
