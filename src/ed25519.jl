# Ed25519 signatures — RFC 8032
# Pure Julia, uses Ed25519 group operations from curve25519.jl
# Static-compilation friendly (except keypair which needs RandomDevice)

"""
    ed25519_keypair() -> (secret_key, public_key)

Generate Ed25519 keypair. Secret key is 32 random bytes, public key is 32 bytes.
"""
function ed25519_keypair()
    sk = rand(RandomDevice(), UInt8, 32)
    h = sha2_512(sk)
    a = h[1:32]
    a[1] &= 248; a[32] &= 127; a[32] |= 64
    pk = ge_tobytes(ge_scalarmult_base(a))
    (sk, pk)
end

"""
    ed25519_sign(message, secret_key) -> Vector{UInt8}

Sign a message with Ed25519. Returns 64-byte signature.
"""
function ed25519_sign(message::AbstractVector{UInt8}, sk::AbstractVector{UInt8})::Vector{UInt8}
    length(sk) == 32 || throw(ArgumentError("secret key must be 32 bytes"))

    h = sha2_512(sk)
    a = h[1:32]
    a[1] &= 248; a[32] &= 127; a[32] |= 64
    pk = ge_tobytes(ge_scalarmult_base(a))

    # r = SHA-512(h[32:64] || message) mod L
    r_input = Vector{UInt8}(undef, 32 + length(message))
    copyto!(r_input, 1, h, 33, 32)
    copyto!(r_input, 33, message, 1, length(message))
    r = sc_reduce(sha2_512(r_input))
    R = ge_tobytes(ge_scalarmult_base(r))

    # k = SHA-512(R || pk || message) mod L
    k_input = Vector{UInt8}(undef, 64 + length(message))
    copyto!(k_input, 1, R, 1, 32)
    copyto!(k_input, 33, pk, 1, 32)
    copyto!(k_input, 65, message, 1, length(message))
    k = sc_reduce(sha2_512(k_input))
    S = sc_muladd(k, a, r)

    sig = Vector{UInt8}(undef, 64)
    copyto!(sig, 1, R, 1, 32)
    copyto!(sig, 33, S, 1, 32)
    sig
end

"""
    ed25519_verify(signature, message, public_key) -> Bool

Verify an Ed25519 signature.
"""
function ed25519_verify(sig::AbstractVector{UInt8}, message::AbstractVector{UInt8},
                        pk::AbstractVector{UInt8})::Bool
    length(sig) == 64 || return false
    length(pk) == 32 || return false

    # Check S < L (scalar must be reduced)
    _sc_check(sig, 33) || return false

    try
        A = ge_frombytes(pk)
        R_bytes = @view sig[1:32]
        S = @view sig[33:64]

        # k = SHA-512(R || pk || message) mod L
        k_input = Vector{UInt8}(undef, 64 + length(message))
        copyto!(k_input, 1, R_bytes, 1, 32)
        copyto!(k_input, 33, pk, 1, 32)
        copyto!(k_input, 65, message, 1, length(message))
        k = sc_reduce(sha2_512(k_input))

        # Verify: [S]B = R + [k]A
        sb = ge_scalarmult_base(S)
        ka = ge_scalarmult(k, A)
        R_expected = ge_frombytes(R_bytes)
        rhs = ge_add(R_expected, ka)

        ge_tobytes(sb) == ge_tobytes(rhs)
    catch
        false
    end
end

"""Check that a 32-byte scalar at offset `off` in `s` is < L (no BigInt)."""
function _sc_check(s::AbstractVector{UInt8}, off::Int)::Bool
    # L in little-endian bytes
    L_bytes = (0xed,0xd3,0xf5,0x5c,0x1a,0x63,0x12,0x58,0xd6,0x9c,0xf7,0xa2,
               0xde,0xf9,0xde,0x14,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
               0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x10)
    # Compare from MSB to LSB
    @inbounds for i in 32:-1:1
        si = s[off + i - 1]
        li = UInt8(L_bytes[i])
        si < li && return true
        si > li && return false
    end
    false  # equal to L is not valid
end
