# GF(2^255 - 19) field arithmetic
# 5-limb representation: each limb ≤ 51 bits, stored in UInt64
# Based on Zig stdlib crypto/25519/field.zig

const MASK51 = UInt64(0x7ffffffffffff)

"""Field element in GF(2^255-19), stored as 5 × UInt64 limbs (51 bits each)."""
struct Fe
    limbs::NTuple{5, UInt64}
end

const FE_ZERO = Fe((UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0)))
const FE_ONE  = Fe((UInt64(1), UInt64(0), UInt64(0), UInt64(0), UInt64(0)))

# sqrt(-1) mod p — precomputed
const SQRTM1 = Fe((1718705420411056, 234908883556509, 2233514472574048, 2117202627021982, 765476049583133))

# Ed25519 d = -121665/121666 mod p
const ED25519_D = Fe((929955233495203, 466365720129213, 1662059464998953, 2033849074728123, 1442794654840575))

# Ed25519 2d
const ED25519_2D = Fe((1859910466990425, 932731440258426, 1072319116312658, 1815898335770999, 633789495995903))

# ─── Serialization ───────────────────────────────────────────────────────────

function fe_frombytes(s::AbstractVector{UInt8})::Fe
    @assert length(s) >= 32
    # Overlapping 64-bit little-endian reads, then mask to 51 bits
    @inline _load64(s, off) = UInt64(s[off+1]) | (UInt64(s[off+2]) << 8) |
        (UInt64(s[off+3]) << 16) | (UInt64(s[off+4]) << 24) |
        (UInt64(s[off+5]) << 32) | (UInt64(s[off+6]) << 40) |
        (UInt64(s[off+7]) << 48) | (UInt64(s[off+8]) << 56)

    l0 = _load64(s, 0) & MASK51
    l1 = (_load64(s, 6) >> 3) & MASK51
    l2 = (_load64(s, 12) >> 6) & MASK51
    l3 = (_load64(s, 19) >> 1) & MASK51
    l4 = (_load64(s, 24) >> 12) & MASK51
    Fe((l0, l1, l2, l3, l4))
end

"""
    fe_tobytes!(s::AbstractVector{UInt8}, fe::Fe) -> Nothing

Serialize field element to 32 bytes (little-endian). `s` must have ≥ 32 bytes.
"""
function fe_tobytes!(s::AbstractVector{UInt8}, fe::Fe)
    r = fe_reduce(fe)
    l = r.limbs
    @inline _store64!(s, off, v) = @inbounds for i in 0:7; s[off+i+1] = UInt8((v >> (8*i)) & 0xFF); end

    v0 = l[1] | (l[2] << 51)
    v1 = (l[2] >> 13) | (l[3] << 38)
    v2 = (l[3] >> 26) | (l[4] << 25)
    v3 = (l[4] >> 39) | (l[5] << 12)

    _store64!(s, 0, v0)
    _store64!(s, 8, v1)
    _store64!(s, 16, v2)
    _store64!(s, 24, v3)
    nothing
end

function fe_tobytes(fe::Fe)::Vector{UInt8}
    s = Vector{UInt8}(undef, 32)
    fe_tobytes!(s, fe)
    s
end

# ─── Reduction ───────────────────────────────────────────────────────────────

function fe_reduce(fe::Fe)::Fe
    l1, l2, l3, l4, l5 = fe.limbs
    # Two passes of carry propagation
    @inline function _carry(a, b, c, d, e)
        b += a >> 51; a &= MASK51
        c += b >> 51; b &= MASK51
        d += c >> 51; c &= MASK51
        e += d >> 51; d &= MASK51
        a += 19 * (e >> 51); e &= MASK51
        (a, b, c, d, e)
    end
    l1, l2, l3, l4, l5 = _carry(l1, l2, l3, l4, l5)
    l1, l2, l3, l4, l5 = _carry(l1, l2, l3, l4, l5)
    # Conditional subtraction of p
    l1 += 19
    l2 += l1 >> 51; l1 &= MASK51
    l3 += l2 >> 51; l2 &= MASK51
    l4 += l3 >> 51; l3 &= MASK51
    l5 += l4 >> 51; l4 &= MASK51
    l1 += 19 * (l5 >> 51); l5 &= MASK51

    l1 += 0x8000000000000 - 19
    l2 += 0x8000000000000 - 1
    l3 += 0x8000000000000 - 1
    l4 += 0x8000000000000 - 1
    l5 += 0x8000000000000 - 1

    l2 += l1 >> 51; l1 &= MASK51
    l3 += l2 >> 51; l2 &= MASK51
    l4 += l3 >> 51; l3 &= MASK51
    l5 += l4 >> 51; l4 &= MASK51
    l5 &= MASK51

    Fe((l1, l2, l3, l4, l5))
end

# ─── Arithmetic ──────────────────────────────────────────────────────────────

@inline function fe_add(a::Fe, b::Fe)::Fe
    Fe((a.limbs[1]+b.limbs[1], a.limbs[2]+b.limbs[2], a.limbs[3]+b.limbs[3],
        a.limbs[4]+b.limbs[4], a.limbs[5]+b.limbs[5]))
end

function fe_sub(a::Fe, b::Fe)::Fe
    # First reduce b, then compute a + 2p - b
    b1, b2, b3, b4, b5 = b.limbs
    b2 += b1 >> 51; b1 &= MASK51
    b3 += b2 >> 51; b2 &= MASK51
    b4 += b3 >> 51; b3 &= MASK51
    b5 += b4 >> 51; b4 &= MASK51
    b1 += 19 * (b5 >> 51); b5 &= MASK51
    Fe((a.limbs[1] + 0xfffffffffffda - b1,
        a.limbs[2] + 0xffffffffffffe - b2,
        a.limbs[3] + 0xffffffffffffe - b3,
        a.limbs[4] + 0xffffffffffffe - b4,
        a.limbs[5] + 0xffffffffffffe - b5))
end

@inline fe_neg(a::Fe) = fe_sub(FE_ZERO, a)

function fe_mul(a::Fe, b::Fe)::Fe
    a1, a2, a3, a4, a5 = UInt128(a.limbs[1]), UInt128(a.limbs[2]), UInt128(a.limbs[3]), UInt128(a.limbs[4]), UInt128(a.limbs[5])
    b1, b2, b3, b4, b5 = UInt128(b.limbs[1]), UInt128(b.limbs[2]), UInt128(b.limbs[3]), UInt128(b.limbs[4]), UInt128(b.limbs[5])
    a19_2 = UInt128(19) * a2; a19_3 = UInt128(19) * a3
    a19_4 = UInt128(19) * a4; a19_5 = UInt128(19) * a5

    _carry128(a1*b1 + a19_2*b5 + a19_3*b4 + a19_4*b3 + a19_5*b2,
              a1*b2 + a2*b1 + a19_3*b5 + a19_4*b4 + a19_5*b3,
              a1*b3 + a2*b2 + a3*b1 + a19_4*b5 + a19_5*b4,
              a1*b4 + a2*b3 + a3*b2 + a4*b1 + a19_5*b5,
              a1*b5 + a2*b4 + a3*b3 + a4*b2 + a5*b1)
end

function _fe_sq_inner(a::Fe, double::Bool)::Fe
    a1, a2, a3, a4, a5 = UInt128(a.limbs[1]), UInt128(a.limbs[2]), UInt128(a.limbs[3]), UInt128(a.limbs[4]), UInt128(a.limbs[5])
    a0_2 = 2*a1; a1_2 = 2*a2
    a1_38 = 38*a2; a2_38 = 38*a3; a3_38 = 38*a4
    a3_19 = 19*a4; a4_19 = 19*a5
    r1 = a1*a1 + a1_38*a5 + a2_38*a4
    r2 = a0_2*a2 + a2_38*a5 + a3_19*a4
    r3 = a0_2*a3 + a2*a2 + a3_38*a5
    r4 = a0_2*a4 + a1_2*a3 + a4_19*a5
    r5 = a0_2*a5 + a1_2*a4 + a3*a3
    if double; r1 *= 2; r2 *= 2; r3 *= 2; r4 *= 2; r5 *= 2; end
    _carry128(r1, r2, r3, r4, r5)
end

fe_sq(a::Fe) = _fe_sq_inner(a, false)
fe_sq2(a::Fe) = _fe_sq_inner(a, true)

function fe_mul32(a::Fe, n::UInt32)::Fe
    sn = UInt128(n)
    x = UInt128(0)
    x = UInt128(a.limbs[1]) * sn; l1 = UInt64(x & MASK51)
    x = UInt128(a.limbs[2]) * sn + (x >> 51); l2 = UInt64(x & MASK51)
    x = UInt128(a.limbs[3]) * sn + (x >> 51); l3 = UInt64(x & MASK51)
    x = UInt128(a.limbs[4]) * sn + (x >> 51); l4 = UInt64(x & MASK51)
    x = UInt128(a.limbs[5]) * sn + (x >> 51); l5 = UInt64(x & MASK51)
    l1 += UInt64(x >> 51) * 19
    Fe((l1, l2, l3, l4, l5))
end

function _carry128(r1::UInt128, r2::UInt128, r3::UInt128, r4::UInt128, r5::UInt128)::Fe
    s1 = UInt64(r1 & MASK51); r2 += UInt64(r1 >> 51)
    s2 = UInt64(r2 & MASK51); r3 += UInt64(r2 >> 51)
    s3 = UInt64(r3 & MASK51); r4 += UInt64(r3 >> 51)
    s4 = UInt64(r4 & MASK51); r5 += UInt64(r4 >> 51)
    s5 = UInt64(r5 & MASK51)
    s1 += 19 * UInt64(r5 >> 51)
    c = s1 >> 51; s1 &= MASK51
    s2 += c; c = s2 >> 51; s2 &= MASK51
    s3 += c
    Fe((s1, s2, s3, s4, s5))
end

# ─── Exponentiation chains ──────────────────────────────────────────────────

function fe_sqn(a::Fe, n::Int)::Fe
    r = a
    for _ in 1:n; r = fe_sq(r); end
    r
end

function fe_inv(a::Fe)::Fe
    # a^(p-2) — matches Zig stdlib crypto/25519/field.zig invert
    t0 = fe_sq(a)                                       # a^2
    t1 = fe_mul(fe_sqn(t0, 2), a)                       # a^(2^3-1) = a^7... let me trace:
    # t0 = a^2
    # t1 = (a^2)^(2^2) * a = a^8 * a = a^9? No...
    # Zig: t1 = t0.sqn(2).mul(a) => (a^2)^4 * a = a^9
    # t0 = t0.mul(t1) => a^2 * a^9 = a^11
    t0 = fe_mul(t0, t1)                                 # a^11
    # t1 = t1.mul(t0.sq()) => a^9 * a^22 = a^31
    t1 = fe_mul(t1, fe_sq(t0))                          # a^(2^5-1)
    # t1 = t1.mul(t1.sqn(5)) => a^31 * a^(31*2^5) = a^(2^10-1)
    t1 = fe_mul(t1, fe_sqn(t1, 5))                      # a^(2^10-1)
    # t2 = t1.sqn(10).mul(t1) => a^((2^10-1)*2^10) * a^(2^10-1) = a^(2^20-1)
    t2 = fe_mul(fe_sqn(t1, 10), t1)                     # a^(2^20-1)
    # t2 = t2.mul(t2.sqn(20)).sqn(10) => a^(2^40-1) then ^(2^10) = a^((2^40-1)*2^10)
    t2 = fe_sqn(fe_mul(t2, fe_sqn(t2, 20)), 10)         # a^((2^40-1)*2^10)
    # t1 = t1.mul(t2) => a^(2^10-1) * a^((2^40-1)*2^10) = a^(2^50-1)
    t1 = fe_mul(t1, t2)                                 # a^(2^50-1)
    # t2 = t1.sqn(50).mul(t1) => a^(2^100-1)
    t2 = fe_mul(fe_sqn(t1, 50), t1)                     # a^(2^100-1)
    # t2.mul(t2.sqn(100)).sqn(50) => a^(2^200-1) then ^(2^50) = a^((2^200-1)*2^50)
    t2 = fe_sqn(fe_mul(t2, fe_sqn(t2, 100)), 50)        # a^((2^200-1)*2^50)
    # t1.mul(t2) => a^(2^50-1) * a^((2^200-1)*2^50) = a^(2^250-1)
    t1 = fe_mul(t1, t2)                                 # a^(2^250-1)
    # .sqn(5).mul(t0) => a^((2^250-1)*2^5) * a^11 = a^(2^255-32+11) = a^(2^255-21)
    fe_mul(fe_sqn(t1, 5), t0)                            # a^(2^255-21) = a^(p-2)
end

function fe_pow2523(a::Fe)::Fe
    # a^(2^252-3) — matches Zig stdlib crypto/25519/field.zig pow2523
    t0 = fe_mul(a, fe_sq(a))                                        # a^3
    t1 = fe_mul(fe_sq(fe_mul(t0, fe_sqn(t0, 2))), a)               # a^31
    t0 = fe_mul(fe_sqn(t1, 5), t1)                                  # a^(2^10-1)
    t2 = fe_mul(fe_sqn(t0, 5), t1)                                  # a^(2^15-1)
    t1 = fe_mul(fe_sqn(t2, 15), t2)                                 # a^(2^30-1)
    t2 = fe_mul(fe_sqn(t1, 30), t1)                                 # a^(2^60-1)
    t1 = fe_mul(fe_sqn(t2, 60), t2)                                 # a^(2^120-1)
    fe_mul(fe_sqn(fe_mul(fe_sqn(fe_mul(fe_sqn(t1, 120), t1), 10), t0), 2), a)  # a^(2^252-3)
end

# ─── Conditional operations ──────────────────────────────────────────────────

function fe_cswap(a::Fe, b::Fe, swap::Int)::Tuple{Fe,Fe}
    mask = UInt64(0) - UInt64(swap)
    a1,a2,a3,a4,a5 = a.limbs; b1,b2,b3,b4,b5 = b.limbs
    t1 = mask & (a1⊻b1); t2 = mask & (a2⊻b2); t3 = mask & (a3⊻b3)
    t4 = mask & (a4⊻b4); t5 = mask & (a5⊻b5)
    (Fe((a1⊻t1, a2⊻t2, a3⊻t3, a4⊻t4, a5⊻t5)),
     Fe((b1⊻t1, b2⊻t2, b3⊻t3, b4⊻t4, b5⊻t5)))
end

function fe_cmov(a::Fe, b::Fe, c::Int)::Fe
    mask = UInt64(0) - UInt64(c)
    a1,a2,a3,a4,a5 = a.limbs; b1,b2,b3,b4,b5 = b.limbs
    Fe((a1 ⊻ (mask & (a1⊻b1)), a2 ⊻ (mask & (a2⊻b2)), a3 ⊻ (mask & (a3⊻b3)),
        a4 ⊻ (mask & (a4⊻b4)), a5 ⊻ (mask & (a5⊻b5))))
end

# ─── Predicates ──────────────────────────────────────────────────────────────

function fe_isnegative(a::Fe)::Bool
    b = MVector{32, UInt8}(undef)
    fe_tobytes!(b, a)
    (b[1] & 0x01) != 0
end

function fe_iszero(a::Fe)::Bool
    b = MVector{32, UInt8}(undef)
    fe_tobytes!(b, a)
    d = UInt8(0)
    @inbounds for i in 1:32; d |= b[i]; end
    d == 0x00
end
