# ChaCha20 stream cipher — RFC 8439
# Pure Julia, zero dependencies
# Static-compilation friendly: MVector state, no heap allocation in hot paths

# ─── Static-friendly core ────────────────────────────────────────────────────

"""
    chacha20_block!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                    counter::UInt32, nonce::AbstractVector{UInt8}) -> Nothing

Generate one 64-byte ChaCha20 keystream block into `out`.
"""
function chacha20_block!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                         counter::UInt32, nonce::AbstractVector{UInt8})
    # Initialize state
    state = MVector{16, UInt32}(undef)
    # Constants "expand 32-byte k"
    state[1]  = 0x61707865
    state[2]  = 0x3320646e
    state[3]  = 0x79622d32
    state[4]  = 0x6b206574
    # Key (8 words, little-endian)
    @inbounds for i in 0:7
        off = i * 4
        state[5+i] = UInt32(key[off+1]) | (UInt32(key[off+2]) << 8) |
                     (UInt32(key[off+3]) << 16) | (UInt32(key[off+4]) << 24)
    end
    # Counter
    state[13] = counter
    # Nonce (3 words, little-endian)
    @inbounds for i in 0:2
        off = i * 4
        state[14+i] = UInt32(nonce[off+1]) | (UInt32(nonce[off+2]) << 8) |
                      (UInt32(nonce[off+3]) << 16) | (UInt32(nonce[off+4]) << 24)
    end

    working = MVector{16, UInt32}(state)
    # 20 rounds (10 double-rounds)
    for _ in 1:10
        # Column rounds
        _qr!(working, 1, 5,  9, 13)
        _qr!(working, 2, 6, 10, 14)
        _qr!(working, 3, 7, 11, 15)
        _qr!(working, 4, 8, 12, 16)
        # Diagonal rounds
        _qr!(working, 1, 6, 11, 16)
        _qr!(working, 2, 7, 12, 13)
        _qr!(working, 3, 8,  9, 14)
        _qr!(working, 4, 5, 10, 15)
    end

    # Add original state and serialize to bytes (little-endian)
    @inbounds for i in 1:16
        w = working[i] + state[i]
        off = (i - 1) * 4
        out[off+1] = UInt8(w & 0xFF)
        out[off+2] = UInt8((w >> 8) & 0xFF)
        out[off+3] = UInt8((w >> 16) & 0xFF)
        out[off+4] = UInt8((w >> 24) & 0xFF)
    end
    nothing
end

@inline function _qr!(s, a, b, c, d)
    @inbounds begin
        s[a] += s[b]; s[d] ⊻= s[a]; s[d] = (s[d] << 16) | (s[d] >> 16)
        s[c] += s[d]; s[b] ⊻= s[c]; s[b] = (s[b] << 12) | (s[b] >> 20)
        s[a] += s[b]; s[d] ⊻= s[a]; s[d] = (s[d] << 8) | (s[d] >> 24)
        s[c] += s[d]; s[b] ⊻= s[c]; s[b] = (s[b] << 7) | (s[b] >> 25)
    end
    nothing
end

"""
    chacha20_xor!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                  nonce::AbstractVector{UInt8}, input::AbstractVector{UInt8};
                  counter::UInt32=UInt32(0)) -> Nothing

XOR `input` with ChaCha20 keystream, writing result to `out`.
`out` must have at least `length(input)` bytes.
"""
function chacha20_xor!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                       nonce::AbstractVector{UInt8}, input::AbstractVector{UInt8};
                       counter::UInt32=UInt32(0))
    block = MVector{64, UInt8}(undef)
    off = 1
    remaining = length(input)
    j = counter
    while remaining > 0
        chacha20_block!(block, key, j, nonce)
        n = min(remaining, 64)
        @inbounds for i in 1:n
            out[off+i-1] = input[off+i-1] ⊻ block[i]
        end
        off += n
        remaining -= n
        j += UInt32(1)
    end
    nothing
end

# ─── Convenience wrappers (allocating) ───────────────────────────────────────

"""
    chacha20_block(key::AbstractVector{UInt8}, counter::UInt32, nonce::AbstractVector{UInt8}) -> Vector{UInt8}

Generate one 64-byte ChaCha20 keystream block.
"""
function chacha20_block(key::AbstractVector{UInt8}, counter::UInt32,
                        nonce::AbstractVector{UInt8})::Vector{UInt8}
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    length(nonce) == 12 || throw(ArgumentError("nonce must be 12 bytes"))
    out = Vector{UInt8}(undef, 64)
    chacha20_block!(out, key, counter, nonce)
    out
end

"""
    chacha20_encrypt(key, nonce, plaintext; counter=UInt32(0)) -> Vector{UInt8}

Encrypt/decrypt with ChaCha20 (RFC 8439). XOR-based, so encrypt == decrypt.
- `key`: 32 bytes
- `nonce`: 12 bytes
- `counter`: initial block counter (default 0)
"""
function chacha20_encrypt(key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                          plaintext::AbstractVector{UInt8}; counter::UInt32=UInt32(0))::Vector{UInt8}
    out = Vector{UInt8}(undef, length(plaintext))
    chacha20_xor!(out, key, nonce, plaintext; counter)
    out
end

const chacha20_decrypt = chacha20_encrypt
