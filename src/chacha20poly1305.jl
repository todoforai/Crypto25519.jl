# ChaCha20-Poly1305 AEAD — RFC 8439
# Pure Julia, combines ChaCha20 + Poly1305

"""
    chacha20_poly1305_encrypt(key, nonce, plaintext, aad) -> Vector{UInt8}

AEAD encryption per RFC 8439. Returns ciphertext || 16-byte tag.
- `key`: 32 bytes
- `nonce`: 12 bytes
- `aad`: additional authenticated data (can be empty)
"""
function chacha20_poly1305_encrypt(key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                                   plaintext::AbstractVector{UInt8},
                                   aad::AbstractVector{UInt8}=UInt8[])::Vector{UInt8}
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    length(nonce) == 12 || throw(ArgumentError("nonce must be 12 bytes"))

    # Generate Poly1305 one-time key from ChaCha20 block 0
    otk_block = chacha20_block(key, UInt32(0), nonce)
    otk = @view otk_block[1:32]

    # Encrypt with ChaCha20 starting at counter 1
    ciphertext = chacha20_encrypt(key, nonce, plaintext; counter=UInt32(1))

    # Construct Poly1305 input and compute tag
    mac_data = _construct_mac_data(aad, ciphertext)
    tag = poly1305_mac(otk, mac_data)

    # Output: ciphertext || tag
    out = Vector{UInt8}(undef, length(ciphertext) + 16)
    copyto!(out, 1, ciphertext, 1, length(ciphertext))
    copyto!(out, length(ciphertext) + 1, tag, 1, 16)
    out
end

"""
    chacha20_poly1305_decrypt(key, nonce, ciphertext_with_tag, aad) -> Vector{UInt8}

AEAD decryption per RFC 8439. `ciphertext_with_tag` includes the 16-byte tag at the end.
Throws an error if authentication fails.
"""
function chacha20_poly1305_decrypt(key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                                   ciphertext_with_tag::AbstractVector{UInt8},
                                   aad::AbstractVector{UInt8}=UInt8[])::Vector{UInt8}
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    length(nonce) == 12 || throw(ArgumentError("nonce must be 12 bytes"))
    length(ciphertext_with_tag) < 16 && error("ciphertext too short")

    ct_len = length(ciphertext_with_tag) - 16
    ciphertext = @view ciphertext_with_tag[1:ct_len]
    tag = @view ciphertext_with_tag[ct_len+1:end]

    # Generate Poly1305 one-time key
    otk_block = chacha20_block(key, UInt32(0), nonce)
    otk = @view otk_block[1:32]

    # Verify tag
    mac_data = _construct_mac_data(aad, ciphertext)
    expected_tag = poly1305_mac(otk, mac_data)

    # Constant-time comparison
    diff = UInt8(0)
    for i in 1:16
        diff |= tag[i] ⊻ expected_tag[i]
    end
    diff != 0 && error("MAC verification failed")

    # Decrypt
    chacha20_decrypt(key, nonce, collect(ciphertext); counter=UInt32(1))
end

# ─── Static-friendly core: writes into caller's buffers ──────────────────────

"""
    chacha20_poly1305_encrypt!(out::AbstractVector{UInt8}, tag::AbstractVector{UInt8},
                               key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                               plaintext::AbstractVector{UInt8},
                               aad::AbstractVector{UInt8}) -> Nothing

AEAD encryption into caller-provided buffers. `out` ≥ length(plaintext), `tag` ≥ 16 bytes.
"""
function chacha20_poly1305_encrypt!(out::AbstractVector{UInt8}, tag::AbstractVector{UInt8},
                                    key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                                    plaintext::AbstractVector{UInt8},
                                    aad::AbstractVector{UInt8}=UInt8[])
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    length(nonce) == 12 || throw(ArgumentError("nonce must be 12 bytes"))

    # Generate Poly1305 one-time key from ChaCha20 block 0
    otk = MVector{64, UInt8}(undef)
    chacha20_block!(otk, key, UInt32(0), nonce)

    # Encrypt with ChaCha20 starting at counter 1
    chacha20_xor!(out, key, nonce, plaintext; counter=UInt32(1))

    # Streaming Poly1305: aad || pad || ct || pad || len(aad) || len(ct)
    st = Poly1305State(@view otk[1:32])
    poly1305_update!(st, aad)
    poly1305_pad16!(st, length(aad))
    poly1305_update!(st, @view out[1:length(plaintext)])
    poly1305_pad16!(st, length(plaintext))
    poly1305_update_len!(st, length(aad))
    poly1305_update_len!(st, length(plaintext))
    poly1305_finish!(tag, st)
    nothing
end

"""
    chacha20_poly1305_decrypt!(out::AbstractVector{UInt8},
                               key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                               ciphertext_with_tag::AbstractVector{UInt8},
                               aad::AbstractVector{UInt8}) -> Nothing

AEAD decryption into caller-provided `out` (≥ ct_len). Throws on MAC failure.
"""
function chacha20_poly1305_decrypt!(out::AbstractVector{UInt8},
                                    key::AbstractVector{UInt8}, nonce::AbstractVector{UInt8},
                                    ciphertext_with_tag::AbstractVector{UInt8},
                                    aad::AbstractVector{UInt8}=UInt8[])
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    length(nonce) == 12 || throw(ArgumentError("nonce must be 12 bytes"))
    length(ciphertext_with_tag) < 16 && error("ciphertext too short")

    ct_len = length(ciphertext_with_tag) - 16
    ciphertext = @view ciphertext_with_tag[1:ct_len]
    tag = @view ciphertext_with_tag[ct_len+1:end]

    # Generate Poly1305 one-time key
    otk = MVector{64, UInt8}(undef)
    chacha20_block!(otk, key, UInt32(0), nonce)

    # Streaming Poly1305 verification
    st = Poly1305State(@view otk[1:32])
    poly1305_update!(st, aad)
    poly1305_pad16!(st, length(aad))
    poly1305_update!(st, ciphertext)
    poly1305_pad16!(st, ct_len)
    poly1305_update_len!(st, length(aad))
    poly1305_update_len!(st, ct_len)
    expected_tag = MVector{16, UInt8}(undef)
    poly1305_finish!(expected_tag, st)

    # Constant-time comparison
    diff = UInt8(0)
    for i in 1:16
        diff |= tag[i] ⊻ expected_tag[i]
    end
    diff != 0 && error("MAC verification failed")

    # Decrypt
    chacha20_xor!(out, key, nonce, ciphertext; counter=UInt32(1))
    nothing
end

# ─── Convenience wrappers (allocating) ───────────────────────────────────────

function _construct_mac_data(aad::AbstractVector{UInt8}, ciphertext::AbstractVector{UInt8})::Vector{UInt8}
    # aad || pad(aad) || ciphertext || pad(ct) || len(aad) as 8-byte LE || len(ct) as 8-byte LE
    aad_pad = _pad16_len(length(aad))
    ct_pad = _pad16_len(length(ciphertext))
    total = length(aad) + aad_pad + length(ciphertext) + ct_pad + 16
    out = Vector{UInt8}(undef, total)
    pos = 1

    # aad
    copyto!(out, pos, aad, 1, length(aad)); pos += length(aad)
    # aad padding
    @inbounds for i in 1:aad_pad; out[pos] = 0x00; pos += 1; end
    # ciphertext
    copyto!(out, pos, ciphertext, 1, length(ciphertext)); pos += length(ciphertext)
    # ct padding
    @inbounds for i in 1:ct_pad; out[pos] = 0x00; pos += 1; end
    # len(aad) as 8-byte LE
    _write_le64!(out, pos, UInt64(length(aad))); pos += 8
    # len(ct) as 8-byte LE
    _write_le64!(out, pos, UInt64(length(ciphertext)))
    out
end

@inline function _pad16_len(len::Int)::Int
    rem = len % 16
    rem == 0 ? 0 : 16 - rem
end

@inline function _write_le64!(out::AbstractVector{UInt8}, pos::Int, v::UInt64)
    @inbounds for i in 0:7
        out[pos + i] = UInt8((v >> (8*i)) & 0xFF)
    end
end
