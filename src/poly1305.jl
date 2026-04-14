# Poly1305 MAC — RFC 8439
# Pure Julia, 3×UInt64 limb arithmetic with UInt128 intermediates (no BigInt)
# Static-compilation friendly: no heap allocation in hot path
#
# Uses radix 2^44 representation: h = h0 + h1*2^44 + h2*2^88
# r is clamped per RFC 8439 §2.5

@inline function _poly_le64(s::AbstractVector{UInt8}, off::Int)::UInt64
    @inbounds UInt64(s[off]) | (UInt64(s[off+1]) << 8) | (UInt64(s[off+2]) << 16) |
              (UInt64(s[off+3]) << 24) | (UInt64(s[off+4]) << 32) | (UInt64(s[off+5]) << 40) |
              (UInt64(s[off+6]) << 48) | (UInt64(s[off+7]) << 56)
end

# ─── Static-friendly core: writes into caller's buffer ───────────────────────

"""
    poly1305_mac!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                  message::AbstractVector{UInt8}) -> Nothing

Compute Poly1305 MAC into caller-provided `out` (≥16 bytes). Zero-allocation.
`key` is 32 bytes (r || s).
"""
function poly1305_mac!(out::AbstractVector{UInt8}, key::AbstractVector{UInt8},
                       message::AbstractVector{UInt8})
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))

    # Load and clamp r
    r_lo = _poly_le64(key, 1) & 0x0ffffffc0fffffff
    r_hi = _poly_le64(key, 9) & 0x0ffffffc0ffffffc

    # Split r into 44+44+42 bit limbs
    r0 = r_lo & 0x0fffffffffff
    r1 = ((r_lo >> 44) | (r_hi << 20)) & 0x0fffffffffff
    r2 = (r_hi >> 24) & 0x03ffffffffff

    # Precompute 20*r1 and 20*r2 for modular reduction
    s1 = r1 * UInt64(20)
    s2 = r2 * UInt64(20)

    # Load pad (s = key[17:32])
    pad_lo = _poly_le64(key, 17)
    pad_hi = _poly_le64(key, 25)

    # Accumulator: 3 limbs
    h0 = UInt64(0)
    h1 = UInt64(0)
    h2 = UInt64(0)

    off = 1
    remaining = length(message)

    while remaining > 0
        n = min(remaining, 16)

        # Load block as two UInt64s (little-endian)
        lo = UInt64(0)
        hi = UInt64(0)
        if n >= 8
            lo = _poly_le64(message, off)
            if n >= 16
                hi = _poly_le64(message, off + 8)
            else
                @inbounds for i in 0:(n-9)
                    hi |= UInt64(message[off + 8 + i]) << (8*i)
                end
            end
        else
            @inbounds for i in 0:(n-1)
                lo |= UInt64(message[off + i]) << (8*i)
            end
        end

        # Compute hibit position: set bit at position 8*n
        hibit_lo = UInt64(0); hibit_mid = UInt64(0); hibit_hi = UInt64(0)
        bitpos = 8 * n
        if bitpos < 44
            hibit_lo = UInt64(1) << bitpos
        elseif bitpos < 88
            hibit_mid = UInt64(1) << (bitpos - 44)
        else
            hibit_hi = UInt64(1) << (bitpos - 88)
        end

        # Split block into 44+44+42 bit limbs and add hibit
        t0 = (lo & 0x0fffffffffff) + hibit_lo
        t1 = (((lo >> 44) | (hi << 20)) & 0x0fffffffffff) + hibit_mid
        t2 = ((hi >> 24) & 0x03ffffffffff) + hibit_hi

        # Add block to accumulator
        h0 += t0
        h1 += t1
        h2 += t2

        # Multiply h by r mod 2^130-5 using UInt128 intermediates
        d0 = UInt128(h0)*UInt128(r0) + UInt128(h1)*UInt128(s2) + UInt128(h2)*UInt128(s1)
        d1 = UInt128(h0)*UInt128(r1) + UInt128(h1)*UInt128(r0) + UInt128(h2)*UInt128(s2)
        d2 = UInt128(h0)*UInt128(r2) + UInt128(h1)*UInt128(r1) + UInt128(h2)*UInt128(r0)

        # Carry propagation
        h0 = UInt64(d0 & 0x0fffffffffff)
        d1 += d0 >> 44
        h1 = UInt64(d1 & 0x0fffffffffff)
        d2 += d1 >> 44
        h2 = UInt64(d2 & 0x03ffffffffff)
        h0 += UInt64(d2 >> 42) * 5
        h1 += h0 >> 44; h0 &= 0x0fffffffffff

        off += n
        remaining -= n
    end

    # Final reduction
    h1 += h0 >> 44; h0 &= 0x0fffffffffff
    h2 += h1 >> 44; h1 &= 0x0fffffffffff
    h0 += (h2 >> 42) * 5; h2 &= 0x03ffffffffff
    h1 += h0 >> 44; h0 &= 0x0fffffffffff

    # Conditional subtraction of p = 2^130-5
    g0 = h0 + 5
    g1 = h1 + (g0 >> 44); g0 &= 0x0fffffffffff
    g2 = h2 + (g1 >> 44) - (UInt64(1) << 42); g1 &= 0x0fffffffffff

    mask = (g2 >> 63) - 1
    h0 = (h0 & ~mask) | (g0 & mask)
    h1 = (h1 & ~mask) | (g1 & mask)
    h2 = (h2 & ~mask) | (g2 & mask)

    # Reassemble h as 128-bit value and add pad
    h_lo = h0 | (h1 << 44)
    h_hi = (h1 >> 20) | (h2 << 24)

    f_lo = UInt128(h_lo) + UInt128(pad_lo)
    f_hi = UInt128(h_hi) + UInt128(pad_hi) + (f_lo >> 64)
    tag_lo = UInt64(f_lo & 0xFFFFFFFFFFFFFFFF)
    tag_hi = UInt64(f_hi & 0xFFFFFFFFFFFFFFFF)

    # Output 16 bytes little-endian
    @inbounds for i in 0:7; out[i+1] = UInt8((tag_lo >> (8*i)) & 0xFF); end
    @inbounds for i in 0:7; out[i+9] = UInt8((tag_hi >> (8*i)) & 0xFF); end
    nothing
end

# ─── Incremental Poly1305 for streaming AEAD ─────────────────────────────────

"""Internal state for incremental Poly1305 computation. Zero-allocation after init."""
mutable struct Poly1305State
    r0::UInt64; r1::UInt64; r2::UInt64
    s1::UInt64; s2::UInt64
    pad_lo::UInt64; pad_hi::UInt64
    h0::UInt64; h1::UInt64; h2::UInt64
    buf::MVector{16, UInt8}
    buflen::Int
end

function Poly1305State(key::AbstractVector{UInt8})
    length(key) == 32 || throw(ArgumentError("key must be 32 bytes"))
    r_lo = _poly_le64(key, 1) & 0x0ffffffc0fffffff
    r_hi = _poly_le64(key, 9) & 0x0ffffffc0ffffffc
    r0 = r_lo & 0x0fffffffffff
    r1 = ((r_lo >> 44) | (r_hi << 20)) & 0x0fffffffffff
    r2 = (r_hi >> 24) & 0x03ffffffffff
    Poly1305State(r0, r1, r2, r1*UInt64(20), r2*UInt64(20),
                  _poly_le64(key, 17), _poly_le64(key, 25),
                  UInt64(0), UInt64(0), UInt64(0),
                  zero(MVector{16, UInt8}), 0)
end

function _poly1305_process_block!(st::Poly1305State, lo::UInt64, hi::UInt64, n::Int)
    hibit_lo = UInt64(0); hibit_mid = UInt64(0); hibit_hi = UInt64(0)
    bitpos = 8 * n
    if bitpos < 44
        hibit_lo = UInt64(1) << bitpos
    elseif bitpos < 88
        hibit_mid = UInt64(1) << (bitpos - 44)
    else
        hibit_hi = UInt64(1) << (bitpos - 88)
    end

    t0 = (lo & 0x0fffffffffff) + hibit_lo
    t1 = (((lo >> 44) | (hi << 20)) & 0x0fffffffffff) + hibit_mid
    t2 = ((hi >> 24) & 0x03ffffffffff) + hibit_hi

    st.h0 += t0; st.h1 += t1; st.h2 += t2

    d0 = UInt128(st.h0)*UInt128(st.r0) + UInt128(st.h1)*UInt128(st.s2) + UInt128(st.h2)*UInt128(st.s1)
    d1 = UInt128(st.h0)*UInt128(st.r1) + UInt128(st.h1)*UInt128(st.r0) + UInt128(st.h2)*UInt128(st.s2)
    d2 = UInt128(st.h0)*UInt128(st.r2) + UInt128(st.h1)*UInt128(st.r1) + UInt128(st.h2)*UInt128(st.r0)

    st.h0 = UInt64(d0 & 0x0fffffffffff)
    d1 += d0 >> 44
    st.h1 = UInt64(d1 & 0x0fffffffffff)
    d2 += d1 >> 44
    st.h2 = UInt64(d2 & 0x03ffffffffff)
    st.h0 += UInt64(d2 >> 42) * 5
    st.h1 += st.h0 >> 44; st.h0 &= 0x0fffffffffff
end

"""Feed data into incremental Poly1305 state."""
function poly1305_update!(st::Poly1305State, data::AbstractVector{UInt8})
    off = 1
    remaining = length(data)
    while remaining > 0
        # Fill buffer
        space = 16 - st.buflen
        n = min(remaining, space)
        @inbounds for i in 1:n; st.buf[st.buflen + i] = data[off + i - 1]; end
        st.buflen += n
        off += n
        remaining -= n

        if st.buflen == 16
            lo = _poly_le64(st.buf, 1)
            hi = _poly_le64(st.buf, 9)
            _poly1305_process_block!(st, lo, hi, 16)
            st.buflen = 0
        end
    end
end

"""Feed zero padding bytes to align to 16-byte boundary."""
function poly1305_pad16!(st::Poly1305State, data_len::Int)
    rem = data_len % 16
    if rem != 0
        pad = 16 - rem
        z = zero(MVector{16, UInt8})
        poly1305_update!(st, @view z[1:pad])
    end
end

"""Feed an 8-byte little-endian length value."""
function poly1305_update_len!(st::Poly1305State, len::Int)
    buf = MVector{8, UInt8}(undef)
    v = UInt64(len)
    @inbounds for i in 1:8; buf[i] = UInt8(v & 0xFF); v >>= 8; end
    poly1305_update!(st, buf)
end

"""Finalize and write 16-byte tag into `out`."""
function poly1305_finish!(out::AbstractVector{UInt8}, st::Poly1305State)
    # Process remaining buffered data
    if st.buflen > 0
        lo = UInt64(0); hi = UInt64(0)
        n = st.buflen
        if n >= 8
            lo = _poly_le64(st.buf, 1)
            @inbounds for i in 0:(n-9); hi |= UInt64(st.buf[9+i]) << (8*i); end
        else
            @inbounds for i in 0:(n-1); lo |= UInt64(st.buf[1+i]) << (8*i); end
        end
        _poly1305_process_block!(st, lo, hi, n)
    end

    # Final reduction
    h0 = st.h0; h1 = st.h1; h2 = st.h2
    h1 += h0 >> 44; h0 &= 0x0fffffffffff
    h2 += h1 >> 44; h1 &= 0x0fffffffffff
    h0 += (h2 >> 42) * 5; h2 &= 0x03ffffffffff
    h1 += h0 >> 44; h0 &= 0x0fffffffffff

    g0 = h0 + 5
    g1 = h1 + (g0 >> 44); g0 &= 0x0fffffffffff
    g2 = h2 + (g1 >> 44) - (UInt64(1) << 42); g1 &= 0x0fffffffffff

    mask = (g2 >> 63) - 1
    h0 = (h0 & ~mask) | (g0 & mask)
    h1 = (h1 & ~mask) | (g1 & mask)
    h2 = (h2 & ~mask) | (g2 & mask)

    h_lo = h0 | (h1 << 44)
    h_hi = (h1 >> 20) | (h2 << 24)

    f_lo = UInt128(h_lo) + UInt128(st.pad_lo)
    f_hi = UInt128(h_hi) + UInt128(st.pad_hi) + (f_lo >> 64)
    tag_lo = UInt64(f_lo & 0xFFFFFFFFFFFFFFFF)
    tag_hi = UInt64(f_hi & 0xFFFFFFFFFFFFFFFF)

    @inbounds for i in 0:7; out[i+1] = UInt8((tag_lo >> (8*i)) & 0xFF); end
    @inbounds for i in 0:7; out[i+9] = UInt8((tag_hi >> (8*i)) & 0xFF); end
    nothing
end

# ─── Convenience wrapper (allocating) ────────────────────────────────────────

"""
    poly1305_mac(key::AbstractVector{UInt8}, message::AbstractVector{UInt8}) -> Vector{UInt8}

Compute Poly1305 MAC. `key` is 32 bytes (r || s). Returns 16-byte tag.
"""
function poly1305_mac(key::AbstractVector{UInt8}, message::AbstractVector{UInt8})::Vector{UInt8}
    out = Vector{UInt8}(undef, 16)
    poly1305_mac!(out, key, message)
    out
end
