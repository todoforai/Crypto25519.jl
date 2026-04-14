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
