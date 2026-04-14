#!/usr/bin/env julia
# Static compilation of pure-Julia crypto kernels into working executables.
#
# Strategy: wrap each kernel to avoid patterns that trigger gpu_gc_pool_alloc:
#   1. No MVector creation inside functions with large loop bodies
#   2. No mutable struct construction (Blake2bContext)
#   3. No throw/error paths
# Then compile as .o and link with a C main().

using Pkg
Pkg.activate(@__DIR__; io=devnull)
Pkg.instantiate(; io=devnull)

using StaticCompiler, StaticTools, StaticArrays

# ── Include source ────────────────────────────────────────────────────────────

const BLAKE2_SRC = joinpath(@__DIR__, "..", "..", "BLAKE2.jl", "src")
include(joinpath(BLAKE2_SRC, "blake2b.jl"))
include(joinpath(BLAKE2_SRC, "blake2s.jl"))

const CRYPTO_SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(CRYPTO_SRC, "field25519.jl"))
include(joinpath(CRYPTO_SRC, "curve25519.jl"))
include(joinpath(CRYPTO_SRC, "x25519.jl"))
include(joinpath(CRYPTO_SRC, "chacha20.jl"))
include(joinpath(CRYPTO_SRC, "poly1305.jl"))

# ── Static kernel wrappers ───────────────────────────────────────────────────

# ChaCha20: already clean — just forward
function kern_chacha20!(out::MVector{64,UInt8}, key::MVector{32,UInt8},
                        counter::UInt32, nonce::MVector{12,UInt8})
    chacha20_block!(out, key, counter, nonce)
    return nothing
end

# X25519: avoid MVector copy — clamp scalar in-place, inline fe_frombytes
function kern_x25519!(out::MVector{32,UInt8}, k::MVector{32,UInt8}, u::MVector{32,UInt8})
    # Clamp in-place (caller's MVector)
    k[1] &= 248; k[32] &= 127; k[32] |= 64
    x_1 = fe_frombytes(u)
    x_2 = FE_ONE; z_2 = FE_ZERO; x_3 = x_1; z_3 = FE_ONE; swap = 0
    for t in 254:-1:0
        k_t = Int((k[(t >> 3) + 1] >> (t & 7)) & 1)
        swap ⊻= k_t
        x_2, x_3 = fe_cswap(x_2, x_3, swap)
        z_2, z_3 = fe_cswap(z_2, z_3, swap)
        swap = k_t
        A = fe_add(x_2, z_2); AA = fe_sq(A); B = fe_sub(x_2, z_2); BB = fe_sq(B)
        E = fe_sub(AA, BB); C = fe_add(x_3, z_3); D = fe_sub(x_3, z_3)
        DA = fe_mul(D, A); CB = fe_mul(C, B)
        x_3 = fe_sq(fe_add(DA, CB)); z_3 = fe_mul(x_1, fe_sq(fe_sub(DA, CB)))
        x_2 = fe_mul(AA, BB); z_2 = fe_mul(E, fe_add(AA, fe_mul32(E, UInt32(121665))))
    end
    x_2, x_3 = fe_cswap(x_2, x_3, swap); z_2, z_3 = fe_cswap(z_2, z_3, swap)
    fe_tobytes!(out, fe_mul(x_2, fe_inv(z_2)))
    return nothing
end

# BLAKE2b: avoid mutable struct — use the compress/update primitives directly
# Inline a fixed-output-length, no-key hash for "hello" (5 bytes < 128, single block)
function kern_blake2b!(out::MVector{32,UInt8}, data::MVector{5,UInt8})
    # Init state (outlen=32, no key)
    h1 = BLAKE2B_IV[1] ⊻ (UInt64(32) | 0x0000000001010000)
    h2 = BLAKE2B_IV[2]; h3 = BLAKE2B_IV[3]; h4 = BLAKE2B_IV[4]
    h5 = BLAKE2B_IV[5]; h6 = BLAKE2B_IV[6]; h7 = BLAKE2B_IV[7]; h8 = BLAKE2B_IV[8]

    # Build padded block (128 bytes, data + zeros)
    m = MVector{16, UInt64}(undef)
    @inbounds begin
        m[1] = UInt64(data[1]) | (UInt64(data[2]) << 8) | (UInt64(data[3]) << 16) |
               (UInt64(data[4]) << 24) | (UInt64(data[5]) << 32)
        for i in 2:16; m[i] = UInt64(0); end
    end

    # Compress (final block, t=5, f=0xFFFFFFFFFFFFFFFF)
    v = MVector{16, UInt64}(undef)
    @inbounds begin
        v[1]=h1; v[2]=h2; v[3]=h3; v[4]=h4; v[5]=h5; v[6]=h6; v[7]=h7; v[8]=h8
        v[9]=BLAKE2B_IV[1]; v[10]=BLAKE2B_IV[2]; v[11]=BLAKE2B_IV[3]; v[12]=BLAKE2B_IV[4]
        v[13]=BLAKE2B_IV[5] ⊻ UInt64(5)  # t_lo = 5
        v[14]=BLAKE2B_IV[6]               # t_hi = 0
        v[15]=BLAKE2B_IV[7] ⊻ 0xFFFFFFFFFFFFFFFF  # finalization
        v[16]=BLAKE2B_IV[8]
    end

    @inbounds for round in 1:12
        s = BLAKE2B_SIGMA[round]
        _gb!(v, 1, 5,  9, 13, m[s[ 1]+1], m[s[ 2]+1])
        _gb!(v, 2, 6, 10, 14, m[s[ 3]+1], m[s[ 4]+1])
        _gb!(v, 3, 7, 11, 15, m[s[ 5]+1], m[s[ 6]+1])
        _gb!(v, 4, 8, 12, 16, m[s[ 7]+1], m[s[ 8]+1])
        _gb!(v, 1, 6, 11, 16, m[s[ 9]+1], m[s[10]+1])
        _gb!(v, 2, 7, 12, 13, m[s[11]+1], m[s[12]+1])
        _gb!(v, 3, 8,  9, 14, m[s[13]+1], m[s[14]+1])
        _gb!(v, 4, 5, 10, 15, m[s[15]+1], m[s[16]+1])
    end

    @inbounds begin
        h1 ⊻= v[1] ⊻ v[9];  h2 ⊻= v[2] ⊻ v[10]; h3 ⊻= v[3] ⊻ v[11]; h4 ⊻= v[4] ⊻ v[12]
        h5 ⊻= v[5] ⊻ v[13]; h6 ⊻= v[6] ⊻ v[14]; h7 ⊻= v[7] ⊻ v[15]; h8 ⊻= v[8] ⊻ v[16]
    end

    # Serialize first 32 bytes (4 words)
    @inbounds for (idx, w) in enumerate((h1, h2, h3, h4))
        off = (idx - 1) * 8
        for j in 0:7; out[off+j+1] = UInt8((w >> (8*j)) & 0xFF); end
    end
    return nothing
end

# Poly1305: copy of poly1305_mac! without the throw (which pulls in Julia runtime)
function kern_poly1305!(out::MVector{16,UInt8}, key::MVector{32,UInt8}, msg::MVector{34,UInt8})
    r_lo = _poly_le64(key, 1) & 0x0ffffffc0fffffff
    r_hi = _poly_le64(key, 9) & 0x0ffffffc0ffffffc
    r0 = r_lo & 0x0fffffffffff
    r1 = ((r_lo >> 44) | (r_hi << 20)) & 0x0fffffffffff
    r2 = (r_hi >> 24) & 0x03ffffffffff
    s1 = r1 * UInt64(20); s2 = r2 * UInt64(20)
    pad_lo = _poly_le64(key, 17); pad_hi = _poly_le64(key, 25)
    h0 = UInt64(0); h1 = UInt64(0); h2 = UInt64(0)
    off = 1; remaining = Int(34)
    while remaining > 0
        n = min(remaining, 16)
        lo = UInt64(0); hi = UInt64(0)
        if n >= 8
            lo = _poly_le64(msg, off)
            if n >= 16; hi = _poly_le64(msg, off + 8)
            else; @inbounds for i in 0:(n-9); hi |= UInt64(msg[off+8+i]) << (8*i); end; end
        else
            @inbounds for i in 0:(n-1); lo |= UInt64(msg[off+i]) << (8*i); end
        end
        bitpos = 8 * n
        hibit_lo = UInt64(0); hibit_mid = UInt64(0); hibit_hi = UInt64(0)
        if bitpos < 44; hibit_lo = UInt64(1) << bitpos
        elseif bitpos < 88; hibit_mid = UInt64(1) << (bitpos - 44)
        else; hibit_hi = UInt64(1) << (bitpos - 88); end
        h0 += (lo & 0x0fffffffffff) + hibit_lo
        h1 += (((lo >> 44) | (hi << 20)) & 0x0fffffffffff) + hibit_mid
        h2 += ((hi >> 24) & 0x03ffffffffff) + hibit_hi
        d0 = UInt128(h0)*UInt128(r0) + UInt128(h1)*UInt128(s2) + UInt128(h2)*UInt128(s1)
        d1 = UInt128(h0)*UInt128(r1) + UInt128(h1)*UInt128(r0) + UInt128(h2)*UInt128(s2)
        d2 = UInt128(h0)*UInt128(r2) + UInt128(h1)*UInt128(r1) + UInt128(h2)*UInt128(r0)
        h0 = UInt64(d0 & 0x0fffffffffff); d1 += d0 >> 44
        h1 = UInt64(d1 & 0x0fffffffffff); d2 += d1 >> 44
        h2 = UInt64(d2 & 0x03ffffffffff)
        h0 += UInt64(d2 >> 42) * 5; h1 += h0 >> 44; h0 &= 0x0fffffffffff
        off += n; remaining -= n
    end
    h1 += h0 >> 44; h0 &= 0x0fffffffffff
    h2 += h1 >> 44; h1 &= 0x0fffffffffff
    h0 += (h2 >> 42) * 5; h2 &= 0x03ffffffffff
    h1 += h0 >> 44; h0 &= 0x0fffffffffff
    g0 = h0 + 5; g1 = h1 + (g0 >> 44); g0 &= 0x0fffffffffff
    g2 = h2 + (g1 >> 44) - (UInt64(1) << 42); g1 &= 0x0fffffffffff
    mask = (g2 >> 63) - 1
    h0 = (h0 & ~mask) | (g0 & mask); h1 = (h1 & ~mask) | (g1 & mask); h2 = (h2 & ~mask) | (g2 & mask)
    h_lo = h0 | (h1 << 44); h_hi = (h1 >> 20) | (h2 << 24)
    f_lo = UInt128(h_lo) + UInt128(pad_lo)
    f_hi = UInt128(h_hi) + UInt128(pad_hi) + (f_lo >> 64)
    tag_lo = UInt64(f_lo & 0xFFFFFFFFFFFFFFFF); tag_hi = UInt64(f_hi & 0xFFFFFFFFFFFFFFFF)
    @inbounds for i in 0:7; out[i+1] = UInt8((tag_lo >> (8*i)) & 0xFF); end
    @inbounds for i in 0:7; out[i+9] = UInt8((tag_hi >> (8*i)) & 0xFF); end
    return nothing
end

# ── Build ─────────────────────────────────────────────────────────────────────

builddir = joinpath(@__DIR__, "build")
mkpath(builddir)

println("Generating kernel .o files...")

kernels = [
    ("kern_chacha20", kern_chacha20!,
     (MVector{64,UInt8}, MVector{32,UInt8}, UInt32, MVector{12,UInt8})),
    ("kern_x25519", kern_x25519!,
     (MVector{32,UInt8}, MVector{32,UInt8}, MVector{32,UInt8})),
    ("kern_blake2b", kern_blake2b!,
     (MVector{32,UInt8}, MVector{5,UInt8})),
    ("kern_poly1305", kern_poly1305!,
     (MVector{16,UInt8}, MVector{32,UInt8}, MVector{34,UInt8})),
]

global all_clean = true
for (name, func, types) in kernels
    StaticCompiler.generate_obj(func, types, builddir, name)
    opath = joinpath(builddir, "$name.o")
    undef = strip(read(`nm -u $opath`, String))
    sz = filesize(opath)
    has_gc = occursin("gpu_gc_pool_alloc", undef)
    has_jl = occursin("ijl_", undef) || occursin("jl_", undef)
    clean = !has_gc && !has_jl
    global all_clean &= clean
    status = clean ? "✓ clean" : "⚠ $(has_gc ? "gc_alloc " : "")$(has_jl ? "jl_runtime" : "")"
    println("  $name.o: $(round(sz/1024, digits=1)) KB  $status")
end

if !all_clean
    println("\n⚠ Some kernels have runtime deps. Checking details...")
    for (name, _, _) in kernels
        opath = joinpath(builddir, "$name.o")
        undef = strip(read(`nm -u $opath`, String))
        isempty(undef) && continue
        println("  $name: $undef")
    end
end

# Write C test harness
c_main = joinpath(builddir, "main.c")
write(c_main, raw"""
#include <stdio.h>
#include <string.h>
#include <stdint.h>

// Julia kernels (MVector is passed as pointer to stack array)
extern void kern_chacha20_(uint8_t out[64], uint8_t key[32], uint32_t counter, uint8_t nonce[12]);
extern void kern_x25519_(uint8_t out[32], uint8_t k[32], uint8_t u[32]);
extern void kern_blake2b_(uint8_t out[32], uint8_t data[5]);
extern void kern_poly1305_(uint8_t out[16], uint8_t key[32], uint8_t msg[34]);

static void print_hex(const uint8_t *buf, int len) {
    for (int i = 0; i < len; i++) printf("%02x", buf[i]);
}

static int check(const char *name, const uint8_t *got, int len, const char *expected) {
    char hex[256];
    for (int i = 0; i < len; i++) sprintf(hex + i*2, "%02x", got[i]);
    hex[len*2] = 0;
    int ok = strcmp(hex, expected) == 0;
    printf("  %s: %s  %s\n", name, ok ? "✓ PASS" : "✗ FAIL", hex);
    if (!ok) printf("    expected: %s\n", expected);
    return ok;
}

int main() {
    int pass = 0, total = 0;
    uint8_t out[64];

    printf("=== Pure Julia Crypto — Static Binaries ===\n\n");

    // ChaCha20 block (RFC 8439 §2.3.2)
    {
        uint8_t key[32], nonce[12] = {0};
        for (int i = 0; i < 32; i++) key[i] = i;
        nonce[3] = 0x09; nonce[7] = 0x4a;
        kern_chacha20_(out, key, 1, nonce);
        pass += check("ChaCha20", out, 32,
            "10f1e7e4d13b5915500fdd1fa32071c4c7d1f4c733c068030422aa9ac3d46c4e");
        total++;
    }

    // X25519 (RFC 7748)
    {
        uint8_t scalar[32] = {
            0x77,0x07,0x6d,0x0a,0x73,0x18,0xa5,0x7d,
            0x3c,0x16,0xc1,0x72,0x51,0xb2,0x66,0x45,
            0xdf,0x4c,0x2f,0x87,0xeb,0xc0,0x99,0x2a,
            0xb1,0x77,0xfb,0xa5,0x1d,0xb9,0x2c,0x2a};
        uint8_t base[32] = {9};
        kern_x25519_(out, scalar, base);
        pass += check("X25519", out, 32,
            "8520f0098930a754748b7ddcb43ef75a0dbf3a0d26381af4eba4a98eaa9b4e6a");
        total++;
    }

    // BLAKE2b-256("hello")
    {
        uint8_t data[5] = {'h','e','l','l','o'};
        kern_blake2b_(out, data);
        pass += check("BLAKE2b", out, 32,
            "324dcf027dd4a30a932c441f365a25e86b173defa4b8e58948253471b81b72cf");
        total++;
    }

    // Poly1305 (RFC 8439 §2.5.2)
    {
        uint8_t key[32] = {
            0x85,0xd6,0xbe,0x78,0x57,0x55,0x6d,0x33,
            0x7f,0x44,0x52,0xfe,0x42,0xd5,0x06,0xa8,
            0x01,0x03,0x80,0x8a,0xfb,0x0d,0xb2,0xfd,
            0x4a,0xbf,0xf6,0xaf,0x41,0x49,0xf5,0x1b};
        uint8_t msg[34] = "Cryptographic Forum Research Group";
        kern_poly1305_(out, key, msg);
        pass += check("Poly1305", out, 16,
            "a8061dc1305136c6c22b8baf0c0127a9");
        total++;
    }

    printf("\n%d/%d passed\n", pass, total);

    // Print binary sizes
    printf("\nKernel object sizes:\n");
    return pass == total ? 0 : 1;
}
""")

# Compile and link
println("\nCompiling C main + linking...")
binary = joinpath(builddir, "crypto_test")
ofiles = Cmd(Cmd([joinpath(builddir, "$(name).o") for (name, _, _) in kernels]))
run(`cc -o $binary $c_main $ofiles -lm`)
sz = filesize(binary)
println("Binary: $(round(sz/1024, digits=1)) KB")

# Strip
run(`strip -o $(binary)_stripped $binary`)
sz_stripped = filesize("$(binary)_stripped")
println("Stripped: $(round(sz_stripped/1024, digits=1)) KB")

println("\nRunning:")
run(`$binary`)

println("\nDependencies:")
run(`ldd $binary`)

println("\nKernel sizes:")
for (name, _, _) in kernels
    opath = joinpath(builddir, "$name.o")
    println("  $name.o: $(round(filesize(opath)/1024, digits=1)) KB")
end
