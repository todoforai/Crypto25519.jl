# Curve25519 group operations
# Montgomery ladder for X25519, Extended coordinates for Ed25519
# Based on Zig stdlib crypto/25519/
# Static-compilation friendly: MVector scratch, no heap allocation in hot paths

# ─── Montgomery ladder (X25519) ─────────────────────────────────────────────

"""
    x25519_scalar_mult!(out::AbstractVector{UInt8}, k::AbstractVector{UInt8},
                        u::AbstractVector{UInt8}) -> Nothing

X25519 scalar multiplication. Writes 32-byte result into `out`.
"""
function x25519_scalar_mult!(out::AbstractVector{UInt8}, k::AbstractVector{UInt8},
                             u::AbstractVector{UInt8})
    scalar = MVector{32, UInt8}(undef)
    @inbounds for i in 1:32; scalar[i] = k[i]; end
    scalar[1] &= 248
    scalar[32] &= 127
    scalar[32] |= 64

    x_1 = fe_frombytes(u)
    x_2 = FE_ONE
    z_2 = FE_ZERO
    x_3 = x_1
    z_3 = FE_ONE
    swap = 0

    for t in 254:-1:0
        k_t = Int((scalar[(t >> 3) + 1] >> (t & 7)) & 1)
        swap ⊻= k_t
        x_2, x_3 = fe_cswap(x_2, x_3, swap)
        z_2, z_3 = fe_cswap(z_2, z_3, swap)
        swap = k_t

        A  = fe_add(x_2, z_2)
        AA = fe_sq(A)
        B  = fe_sub(x_2, z_2)
        BB = fe_sq(B)
        E  = fe_sub(AA, BB)
        C  = fe_add(x_3, z_3)
        D  = fe_sub(x_3, z_3)
        DA = fe_mul(D, A)
        CB = fe_mul(C, B)
        x_3 = fe_sq(fe_add(DA, CB))
        z_3 = fe_mul(x_1, fe_sq(fe_sub(DA, CB)))
        x_2 = fe_mul(AA, BB)
        z_2 = fe_mul(E, fe_add(AA, fe_mul32(E, UInt32(121665))))  # a24 = 121665
    end

    x_2, x_3 = fe_cswap(x_2, x_3, swap)
    z_2, z_3 = fe_cswap(z_2, z_3, swap)

    fe_tobytes!(out, fe_mul(x_2, fe_inv(z_2)))
    nothing
end

function x25519_scalar_mult(k::AbstractVector{UInt8}, u::AbstractVector{UInt8})::Vector{UInt8}
    out = Vector{UInt8}(undef, 32)
    x25519_scalar_mult!(out, k, u)
    out
end

# ─── Ed25519 Extended Coordinates ───────────────────────────────────────────

struct GeP3
    x::Fe; y::Fe; z::Fe; t::Fe
end

const GE_IDENTITY = GeP3(FE_ZERO, FE_ONE, FE_ONE, FE_ZERO)

# Ed25519 base point (precomputed limb values from Zig stdlib)
const GE_BASE = GeP3(
    Fe((1738742601995546, 1146398526822698, 2070867633025821, 562264141797630, 587772402128613)),
    Fe((1801439850948184, 1351079888211148, 450359962737049, 900719925474099, 1801439850948198)),
    FE_ONE,
    Fe((1841354044333475, 16398895984059, 755974180946558, 900171276175154, 1821297809914039)),
)

function ge_dbl(p::GeP3)::GeP3
    t0 = fe_sq(fe_add(p.x, p.y))
    x2 = fe_sq(p.x)
    z2 = fe_sq(p.y)
    y = fe_add(z2, x2)
    z = fe_sub(z2, x2)
    x = fe_sub(t0, y)
    t = fe_sub(fe_sq2(p.z), z)
    GeP3(fe_mul(x, t), fe_mul(y, z), fe_mul(z, t), fe_mul(x, y))
end

function ge_add(p::GeP3, q::GeP3)::GeP3
    a = fe_mul(fe_sub(p.y, p.x), fe_sub(q.y, q.x))
    b = fe_mul(fe_add(p.x, p.y), fe_add(q.x, q.y))
    c = fe_mul(fe_mul(p.t, q.t), ED25519_2D)
    d = fe_mul(p.z, q.z)
    d = fe_add(d, d)
    x = fe_sub(b, a)
    y = fe_add(b, a)
    z = fe_add(d, c)
    t = fe_sub(d, c)
    GeP3(fe_mul(x, t), fe_mul(y, z), fe_mul(z, t), fe_mul(x, y))
end

ge_neg(p::GeP3) = GeP3(fe_neg(p.x), p.y, p.z, fe_neg(p.t))
ge_sub(p::GeP3, q::GeP3) = ge_add(p, ge_neg(q))

# ─── Scalar multiplication (4-bit window) ───────────────────────────────────

function _precompute(p::GeP3, count::Int)::Vector{GeP3}
    pc = Vector{GeP3}(undef, count + 1)
    pc[1] = GE_IDENTITY  # pc[0] in 0-indexed = identity
    pc[2] = p             # pc[1] = p
    for i in 3:(count+1)
        pc[i] = iseven(i-1) ? ge_dbl(pc[(i-1)÷2+1]) : ge_add(pc[i-1], p)
    end
    pc
end

# Precomputed table for base point (16 multiples: 0B, 1B, 2B, ..., 15B)
const _BASE_PC = _precompute(GE_BASE, 15)

function ge_scalarmult(s::AbstractVector{UInt8}, p::GeP3)::GeP3
    pc = _precompute(p, 15)
    _pcmul16(pc, s)
end

function ge_scalarmult_base(s::AbstractVector{UInt8})::GeP3
    _pcmul16(_BASE_PC, s)
end

function _pcmul16(pc::AbstractVector{GeP3}, s::AbstractVector{UInt8})::GeP3
    # 4-bit window scalar multiplication
    q = GE_IDENTITY
    pos = 252
    while true
        slot = (s[(pos >> 3) + 1] >> (pos & 7)) & 0x0F
        if slot != 0
            q = ge_add(q, pc[slot + 1])  # +1 for 1-indexed
        end
        pos == 0 && break
        q = ge_dbl(ge_dbl(ge_dbl(ge_dbl(q))))
        pos -= 4
    end
    q
end

# ─── Point encoding/decoding ────────────────────────────────────────────────

"""
    ge_tobytes!(out::AbstractVector{UInt8}, p::GeP3) -> Nothing

Encode Edwards point to 32 bytes. `out` must have ≥ 32 bytes.
"""
function ge_tobytes!(out::AbstractVector{UInt8}, p::GeP3)
    zi = fe_inv(p.z)
    x = fe_mul(p.x, zi)
    y = fe_mul(p.y, zi)
    fe_tobytes!(out, y)
    out[32] ⊻= fe_isnegative(x) ? 0x80 : 0x00
    nothing
end

function ge_tobytes(p::GeP3)::Vector{UInt8}
    out = Vector{UInt8}(undef, 32)
    ge_tobytes!(out, p)
    out
end

function ge_frombytes(s::AbstractVector{UInt8})::GeP3
    # Decode compressed Edwards point (RFC 8032)
    ybytes = MVector{32, UInt8}(undef)
    @inbounds for i in 1:32; ybytes[i] = s[i]; end
    x_sign = (ybytes[32] >> 7) & 1
    ybytes[32] &= 0x7F

    y = fe_frombytes(ybytes)
    z = FE_ONE
    u = fe_sq(y)                          # u = y²
    v = fe_mul(u, ED25519_D)              # v = d*y²
    u = fe_sub(u, z)                      # u = y² - 1
    v = fe_add(v, z)                      # v = d*y² + 1

    # x = (u*v)^((p-5)/8) * u  (Zig approach)
    uv = fe_mul(u, v)
    x = fe_mul(fe_pow2523(uv), u)

    vxx = fe_mul(fe_sq(x), v)
    has_m_root = fe_iszero(fe_sub(vxx, u))
    has_p_root = fe_iszero(fe_add(vxx, u))

    (!has_m_root && !has_p_root) && error("invalid point encoding")

    if !has_m_root
        x = fe_mul(x, SQRTM1)
    end

    if fe_isnegative(x) != (x_sign == 1)
        x = fe_neg(x)
    end

    t = fe_mul(x, y)
    GeP3(x, y, z, t)
end

# ─── Scalar arithmetic mod L (ref10, no BigInt) ─────────────────────────────
# L = 2^252 + 27742317777372353535851937790883648493
# Uses 21-bit limb representation, ported from libsodium/ref10

@inline function _load3(s::AbstractVector{UInt8}, off::Int)::Int64
    @inbounds Int64(s[off]) | (Int64(s[off+1]) << 8) | (Int64(s[off+2]) << 16)
end

@inline function _load4(s::AbstractVector{UInt8}, off::Int)::Int64
    @inbounds Int64(s[off]) | (Int64(s[off+1]) << 8) | (Int64(s[off+2]) << 16) | (Int64(s[off+3]) << 24)
end

"""
    sc_reduce(s::AbstractVector{UInt8}) -> MVector{32, UInt8}

Reduce a 64-byte little-endian scalar mod L. Returns 32-byte result.
Port of libsodium sc25519_reduce (ref10, 21-bit limbs, no BigInt).
"""
function sc_reduce(s::AbstractVector{UInt8})::MVector{32, UInt8}
    # Load 64 bytes into 24 × 21-bit limbs
    @inbounds begin
    s0  = Int64(2097151) & _load3(s, 1)
    s1  = Int64(2097151) & (_load4(s, 3) >> 5)
    s2  = Int64(2097151) & (_load3(s, 6) >> 2)
    s3  = Int64(2097151) & (_load4(s, 8) >> 7)
    s4  = Int64(2097151) & (_load4(s, 11) >> 4)
    s5  = Int64(2097151) & (_load3(s, 14) >> 1)
    s6  = Int64(2097151) & (_load4(s, 16) >> 6)
    s7  = Int64(2097151) & (_load3(s, 19) >> 3)
    s8  = Int64(2097151) & _load3(s, 22)
    s9  = Int64(2097151) & (_load4(s, 24) >> 5)
    s10 = Int64(2097151) & (_load3(s, 27) >> 2)
    s11 = Int64(2097151) & (_load4(s, 29) >> 7)
    s12 = Int64(2097151) & (_load4(s, 32) >> 4)
    s13 = Int64(2097151) & (_load3(s, 35) >> 1)
    s14 = Int64(2097151) & (_load4(s, 37) >> 6)
    s15 = Int64(2097151) & (_load3(s, 40) >> 3)
    s16 = Int64(2097151) & _load3(s, 43)
    s17 = Int64(2097151) & (_load4(s, 45) >> 5)
    s18 = Int64(2097151) & (_load3(s, 48) >> 2)
    s19 = Int64(2097151) & (_load4(s, 50) >> 7)
    s20 = Int64(2097151) & (_load4(s, 53) >> 4)
    s21 = Int64(2097151) & (_load3(s, 56) >> 1)
    s22 = Int64(2097151) & (_load4(s, 58) >> 6)
    s23 = _load4(s, 61) >> 3
    end

    # First reduction pass: fold s18..s23 into s6..s16
    s11 += s23 * 666643; s12 += s23 * 470296; s13 += s23 * 654183
    s14 -= s23 * 997805; s15 += s23 * 136657; s16 -= s23 * 683901
    s10 += s22 * 666643; s11 += s22 * 470296; s12 += s22 * 654183
    s13 -= s22 * 997805; s14 += s22 * 136657; s15 -= s22 * 683901
    s9  += s21 * 666643; s10 += s21 * 470296; s11 += s21 * 654183
    s12 -= s21 * 997805; s13 += s21 * 136657; s14 -= s21 * 683901
    s8  += s20 * 666643; s9  += s20 * 470296; s10 += s20 * 654183
    s11 -= s20 * 997805; s12 += s20 * 136657; s13 -= s20 * 683901
    s7  += s19 * 666643; s8  += s19 * 470296; s9  += s19 * 654183
    s10 -= s19 * 997805; s11 += s19 * 136657; s12 -= s19 * 683901
    s6  += s18 * 666643; s7  += s18 * 470296; s8  += s18 * 654183
    s9  -= s18 * 997805; s10 += s18 * 136657; s11 -= s18 * 683901

    # Carry propagation (even then odd)
    carry6  = (s6  + (Int64(1) << 20)) >> 21; s7  += carry6;  s6  -= carry6  * (Int64(1) << 21)
    carry8  = (s8  + (Int64(1) << 20)) >> 21; s9  += carry8;  s8  -= carry8  * (Int64(1) << 21)
    carry10 = (s10 + (Int64(1) << 20)) >> 21; s11 += carry10; s10 -= carry10 * (Int64(1) << 21)
    carry12 = (s12 + (Int64(1) << 20)) >> 21; s13 += carry12; s12 -= carry12 * (Int64(1) << 21)
    carry14 = (s14 + (Int64(1) << 20)) >> 21; s15 += carry14; s14 -= carry14 * (Int64(1) << 21)
    carry16 = (s16 + (Int64(1) << 20)) >> 21; s17 += carry16; s16 -= carry16 * (Int64(1) << 21)
    carry7  = (s7  + (Int64(1) << 20)) >> 21; s8  += carry7;  s7  -= carry7  * (Int64(1) << 21)
    carry9  = (s9  + (Int64(1) << 20)) >> 21; s10 += carry9;  s9  -= carry9  * (Int64(1) << 21)
    carry11 = (s11 + (Int64(1) << 20)) >> 21; s12 += carry11; s11 -= carry11 * (Int64(1) << 21)
    carry13 = (s13 + (Int64(1) << 20)) >> 21; s14 += carry13; s13 -= carry13 * (Int64(1) << 21)
    carry15 = (s15 + (Int64(1) << 20)) >> 21; s16 += carry15; s15 -= carry15 * (Int64(1) << 21)

    # Second reduction pass: fold s12..s17 into s0..s10
    s5  += s17 * 666643; s6  += s17 * 470296; s7  += s17 * 654183
    s8  -= s17 * 997805; s9  += s17 * 136657; s10 -= s17 * 683901
    s4  += s16 * 666643; s5  += s16 * 470296; s6  += s16 * 654183
    s7  -= s16 * 997805; s8  += s16 * 136657; s9  -= s16 * 683901
    s3  += s15 * 666643; s4  += s15 * 470296; s5  += s15 * 654183
    s6  -= s15 * 997805; s7  += s15 * 136657; s8  -= s15 * 683901
    s2  += s14 * 666643; s3  += s14 * 470296; s4  += s14 * 654183
    s5  -= s14 * 997805; s6  += s14 * 136657; s7  -= s14 * 683901
    s1  += s13 * 666643; s2  += s13 * 470296; s3  += s13 * 654183
    s4  -= s13 * 997805; s5  += s13 * 136657; s6  -= s13 * 683901
    s0  += s12 * 666643; s1  += s12 * 470296; s2  += s12 * 654183
    s3  -= s12 * 997805; s4  += s12 * 136657; s5  -= s12 * 683901
    s12 = Int64(0)

    # Carry propagation (even then odd)
    carry0  = (s0  + (Int64(1) << 20)) >> 21; s1  += carry0;  s0  -= carry0  * (Int64(1) << 21)
    carry2  = (s2  + (Int64(1) << 20)) >> 21; s3  += carry2;  s2  -= carry2  * (Int64(1) << 21)
    carry4  = (s4  + (Int64(1) << 20)) >> 21; s5  += carry4;  s4  -= carry4  * (Int64(1) << 21)
    carry6  = (s6  + (Int64(1) << 20)) >> 21; s7  += carry6;  s6  -= carry6  * (Int64(1) << 21)
    carry8  = (s8  + (Int64(1) << 20)) >> 21; s9  += carry8;  s8  -= carry8  * (Int64(1) << 21)
    carry10 = (s10 + (Int64(1) << 20)) >> 21; s11 += carry10; s10 -= carry10 * (Int64(1) << 21)
    carry1  = (s1  + (Int64(1) << 20)) >> 21; s2  += carry1;  s1  -= carry1  * (Int64(1) << 21)
    carry3  = (s3  + (Int64(1) << 20)) >> 21; s4  += carry3;  s3  -= carry3  * (Int64(1) << 21)
    carry5  = (s5  + (Int64(1) << 20)) >> 21; s6  += carry5;  s5  -= carry5  * (Int64(1) << 21)
    carry7  = (s7  + (Int64(1) << 20)) >> 21; s8  += carry7;  s7  -= carry7  * (Int64(1) << 21)
    carry9  = (s9  + (Int64(1) << 20)) >> 21; s10 += carry9;  s9  -= carry9  * (Int64(1) << 21)
    carry11 = (s11 + (Int64(1) << 20)) >> 21; s12 += carry11; s11 -= carry11 * (Int64(1) << 21)

    # Final reduction
    s0 += s12 * 666643; s1 += s12 * 470296; s2 += s12 * 654183
    s3 -= s12 * 997805; s4 += s12 * 136657; s5 -= s12 * 683901
    s12 = Int64(0)

    # Final carry chain
    carry0  = s0  >> 21; s1  += carry0;  s0  -= carry0  * (Int64(1) << 21)
    carry1  = s1  >> 21; s2  += carry1;  s1  -= carry1  * (Int64(1) << 21)
    carry2  = s2  >> 21; s3  += carry2;  s2  -= carry2  * (Int64(1) << 21)
    carry3  = s3  >> 21; s4  += carry3;  s3  -= carry3  * (Int64(1) << 21)
    carry4  = s4  >> 21; s5  += carry4;  s4  -= carry4  * (Int64(1) << 21)
    carry5  = s5  >> 21; s6  += carry5;  s5  -= carry5  * (Int64(1) << 21)
    carry6  = s6  >> 21; s7  += carry6;  s6  -= carry6  * (Int64(1) << 21)
    carry7  = s7  >> 21; s8  += carry7;  s7  -= carry7  * (Int64(1) << 21)
    carry8  = s8  >> 21; s9  += carry8;  s8  -= carry8  * (Int64(1) << 21)
    carry9  = s9  >> 21; s10 += carry9;  s9  -= carry9  * (Int64(1) << 21)
    carry10 = s10 >> 21; s11 += carry10; s10 -= carry10 * (Int64(1) << 21)
    carry11 = s11 >> 21; s12 += carry11; s11 -= carry11 * (Int64(1) << 21)

    s0 += s12 * 666643; s1 += s12 * 470296; s2 += s12 * 654183
    s3 -= s12 * 997805; s4 += s12 * 136657; s5 -= s12 * 683901

    carry0  = s0  >> 21; s1  += carry0;  s0  -= carry0  * (Int64(1) << 21)
    carry1  = s1  >> 21; s2  += carry1;  s1  -= carry1  * (Int64(1) << 21)
    carry2  = s2  >> 21; s3  += carry2;  s2  -= carry2  * (Int64(1) << 21)
    carry3  = s3  >> 21; s4  += carry3;  s3  -= carry3  * (Int64(1) << 21)
    carry4  = s4  >> 21; s5  += carry4;  s4  -= carry4  * (Int64(1) << 21)
    carry5  = s5  >> 21; s6  += carry5;  s5  -= carry5  * (Int64(1) << 21)
    carry6  = s6  >> 21; s7  += carry6;  s6  -= carry6  * (Int64(1) << 21)
    carry7  = s7  >> 21; s8  += carry7;  s7  -= carry7  * (Int64(1) << 21)
    carry8  = s8  >> 21; s9  += carry8;  s8  -= carry8  * (Int64(1) << 21)
    carry9  = s9  >> 21; s10 += carry9;  s9  -= carry9  * (Int64(1) << 21)
    carry10 = s10 >> 21; s11 += carry10; s10 -= carry10 * (Int64(1) << 21)

    _sc_pack(s0,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11)
end

"""
    sc_muladd(a, b, c) -> MVector{32, UInt8}

Compute (a*b + c) mod L where a, b, c are 32-byte little-endian scalars.
Uses UInt128 schoolbook multiply to produce 64-byte result, then sc_reduce.
No BigInt. Static-compilation friendly.
"""
function sc_muladd(a::AbstractVector{UInt8}, b::AbstractVector{UInt8},
                   c::AbstractVector{UInt8})::MVector{32, UInt8}
    # Multiply a*b using 4×UInt64 limbs with UInt128 intermediates, add c
    a_lo = UInt128(_le64(a, 1)) | (UInt128(_le64(a, 9)) << 64)
    a_hi = UInt128(_le64(a, 17)) | (UInt128(_le64(a, 25)) << 64)
    b_lo = UInt128(_le64(b, 1)) | (UInt128(_le64(b, 9)) << 64)
    b_hi = UInt128(_le64(b, 17)) | (UInt128(_le64(b, 25)) << 64)
    c_lo = UInt128(_le64(c, 1)) | (UInt128(_le64(c, 9)) << 64)
    c_hi = UInt128(_le64(c, 17)) | (UInt128(_le64(c, 25)) << 64)

    # Split into 64-bit limbs for schoolbook: a = a0 + a1*2^64 + a2*2^128 + a3*2^192
    a0 = UInt128(_le64(a, 1)); a1 = UInt128(_le64(a, 9))
    a2 = UInt128(_le64(a, 17)); a3 = UInt128(_le64(a, 25))
    b0 = UInt128(_le64(b, 1)); b1 = UInt128(_le64(b, 9))
    b2 = UInt128(_le64(b, 17)); b3 = UInt128(_le64(b, 25))

    # Schoolbook multiply: 4×4 = 8 limbs of 64 bits (with carries in UInt128)
    # p[i] = sum(a[j]*b[i-j]) for valid j
    p0 = a0*b0
    p1 = a0*b1 + a1*b0
    p2 = a0*b2 + a1*b1 + a2*b0
    p3 = a0*b3 + a1*b2 + a2*b1 + a3*b0
    p4 = a1*b3 + a2*b2 + a3*b1
    p5 = a2*b3 + a3*b2
    p6 = a3*b3

    # Propagate carries through 64-bit limbs to get 8 × UInt64
    r = MVector{8, UInt64}(undef)
    carry = UInt128(0)

    carry = p0; r[1] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p1; r[2] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p2; r[3] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p3; r[4] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p4; r[5] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p5; r[6] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    carry += p6; r[7] = UInt64(carry & 0xFFFFFFFFFFFFFFFF); carry >>= 64
    r[8] = UInt64(carry & 0xFFFFFFFFFFFFFFFF)

    # Add c (256-bit) to the low 4 limbs
    add = UInt128(r[1]) + UInt128(_le64(c, 1))
    r[1] = UInt64(add & 0xFFFFFFFFFFFFFFFF); add >>= 64
    add += UInt128(r[2]) + UInt128(_le64(c, 9))
    r[2] = UInt64(add & 0xFFFFFFFFFFFFFFFF); add >>= 64
    add += UInt128(r[3]) + UInt128(_le64(c, 17))
    r[3] = UInt64(add & 0xFFFFFFFFFFFFFFFF); add >>= 64
    add += UInt128(r[4]) + UInt128(_le64(c, 25))
    r[4] = UInt64(add & 0xFFFFFFFFFFFFFFFF); add >>= 64
    # Propagate carry into high limbs
    for i in 5:8
        add += UInt128(r[i])
        r[i] = UInt64(add & 0xFFFFFFFFFFFFFFFF)
        add >>= 64
        add == 0 && break
    end

    # Serialize to 64 bytes little-endian
    buf = MVector{64, UInt8}(undef)
    @inbounds for k in 1:8
        w = r[k]
        off = (k-1)*8
        for j in 0:7; buf[off+j+1] = UInt8((w >> (8*j)) & 0xFF); end
    end

    # Reduce mod L using the proven sc_reduce
    sc_reduce(buf)
end

@inline function _le64(s::AbstractVector{UInt8}, off::Int)::UInt64
    @inbounds UInt64(s[off]) | (UInt64(s[off+1]) << 8) | (UInt64(s[off+2]) << 16) |
              (UInt64(s[off+3]) << 24) | (UInt64(s[off+4]) << 32) | (UInt64(s[off+5]) << 40) |
              (UInt64(s[off+6]) << 48) | (UInt64(s[off+7]) << 56)
end

function _sc_load12(s::AbstractVector{UInt8})
    @inbounds begin
    s0  = Int64(2097151) & _load3(s, 1)
    s1  = Int64(2097151) & (_load4(s, 3) >> 5)
    s2  = Int64(2097151) & (_load3(s, 6) >> 2)
    s3  = Int64(2097151) & (_load4(s, 8) >> 7)
    s4  = Int64(2097151) & (_load4(s, 11) >> 4)
    s5  = Int64(2097151) & (_load3(s, 14) >> 1)
    s6  = Int64(2097151) & (_load4(s, 16) >> 6)
    s7  = Int64(2097151) & (_load3(s, 19) >> 3)
    s8  = Int64(2097151) & _load3(s, 22)
    s9  = Int64(2097151) & (_load4(s, 24) >> 5)
    s10 = Int64(2097151) & (_load3(s, 27) >> 2)
    s11 = _load4(s, 29) >> 7
    end
    (s0,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11)
end

function _sc_pack(s0,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11)::MVector{32, UInt8}
    out = MVector{32, UInt8}(undef)
    @inbounds begin
    out[ 1] = UInt8((s0 >> 0) & 0xFF)
    out[ 2] = UInt8((s0 >> 8) & 0xFF)
    out[ 3] = UInt8(((s0 >> 16) | (s1 << 5)) & 0xFF)
    out[ 4] = UInt8((s1 >> 3) & 0xFF)
    out[ 5] = UInt8((s1 >> 11) & 0xFF)
    out[ 6] = UInt8(((s1 >> 19) | (s2 << 2)) & 0xFF)
    out[ 7] = UInt8((s2 >> 6) & 0xFF)
    out[ 8] = UInt8(((s2 >> 14) | (s3 << 7)) & 0xFF)
    out[ 9] = UInt8((s3 >> 1) & 0xFF)
    out[10] = UInt8((s3 >> 9) & 0xFF)
    out[11] = UInt8(((s3 >> 17) | (s4 << 4)) & 0xFF)
    out[12] = UInt8((s4 >> 4) & 0xFF)
    out[13] = UInt8((s4 >> 12) & 0xFF)
    out[14] = UInt8(((s4 >> 20) | (s5 << 1)) & 0xFF)
    out[15] = UInt8((s5 >> 7) & 0xFF)
    out[16] = UInt8(((s5 >> 15) | (s6 << 6)) & 0xFF)
    out[17] = UInt8((s6 >> 2) & 0xFF)
    out[18] = UInt8((s6 >> 10) & 0xFF)
    out[19] = UInt8(((s6 >> 18) | (s7 << 3)) & 0xFF)
    out[20] = UInt8((s7 >> 5) & 0xFF)
    out[21] = UInt8((s7 >> 13) & 0xFF)
    out[22] = UInt8((s8 >> 0) & 0xFF)
    out[23] = UInt8((s8 >> 8) & 0xFF)
    out[24] = UInt8(((s8 >> 16) | (s9 << 5)) & 0xFF)
    out[25] = UInt8((s9 >> 3) & 0xFF)
    out[26] = UInt8((s9 >> 11) & 0xFF)
    out[27] = UInt8(((s9 >> 19) | (s10 << 2)) & 0xFF)
    out[28] = UInt8((s10 >> 6) & 0xFF)
    out[29] = UInt8(((s10 >> 14) | (s11 << 7)) & 0xFF)
    out[30] = UInt8((s11 >> 1) & 0xFF)
    out[31] = UInt8((s11 >> 9) & 0xFF)
    out[32] = UInt8((s11 >> 17) & 0xFF)
    end
    out
end
