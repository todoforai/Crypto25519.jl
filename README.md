# Crypto25519.jl

Pure Julia implementation of the modern Bernstein crypto suite.

Started by contributors from [TODOforAI](https://todofor.ai).


- **X25519** — Diffie-Hellman key exchange ([RFC 7748](https://www.rfc-editor.org/rfc/rfc7748))
- **Ed25519** — Digital signatures ([RFC 8032](https://www.rfc-editor.org/rfc/rfc8032))
- **ChaCha20** — Stream cipher ([RFC 8439](https://www.rfc-editor.org/rfc/rfc8439))
- **Poly1305** — Message authentication code ([RFC 8439](https://www.rfc-editor.org/rfc/rfc8439))
- **ChaCha20-Poly1305** — AEAD construction ([RFC 8439](https://www.rfc-editor.org/rfc/rfc8439))

Only dependency: SHA.jl (stdlib) for SHA-512 used by Ed25519.

Field arithmetic based on [Zig stdlib](https://github.com/ziglang/zig/tree/master/lib/std/crypto/25519) — 5×51-bit UInt64 limbs with proper carry propagation.

## Usage

```julia
using Crypto25519

# X25519 key exchange
sk1, pk1 = x25519_keypair()
sk2, pk2 = x25519_keypair()
shared1 = x25519(sk1, pk2)  # == x25519(sk2, pk1)

# Ed25519 signatures
sk, pk = ed25519_keypair()
sig = ed25519_sign(b"hello", sk)
ed25519_verify(sig, b"hello", pk)  # true

# ChaCha20-Poly1305 AEAD
key = rand(UInt8, 32); nonce = rand(UInt8, 12)
ct = chacha20_poly1305_encrypt(key, nonce, b"plaintext", b"aad")
pt = chacha20_poly1305_decrypt(key, nonce, ct, b"aad")
```

## Performance

On a typical machine (Julia 1.12):

| Operation | Time |
|-----------|------|
| X25519 DH | ~0.1 ms |
| Ed25519 sign | ~2 ms |
| Ed25519 verify | ~2.5 ms |
| AEAD encrypt 1KB | ~0.4 ms |

## Test Vectors

All primitives tested against official RFC test vectors:
- ChaCha20: RFC 8439 §2.3.2, §2.4.2
- Poly1305: RFC 8439 §2.5.2
- ChaCha20-Poly1305: RFC 8439 §2.8.2
- X25519: RFC 7748 §6.1
- Ed25519: RFC 8032 §7.1

## Static compilation

Parts of this package are intended to be friendly to `StaticCompiler.jl`, and the repo includes a small static-compilation experiment under `static_test/`.

## Status

This is a reference implementation. For production use, consider:
- Subgroup/canonical encoding checks for Ed25519 verification
- Rejecting all-zero X25519 shared secrets
- Replacing BigInt-based Poly1305/scalar arithmetic with fixed-width limbs
