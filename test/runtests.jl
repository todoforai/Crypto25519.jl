using Test
using Crypto25519

@testset "Crypto25519" begin

@testset "ChaCha20 (RFC 8439 §2.4.2)" begin
    key = hex2bytes("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f")
    nonce = hex2bytes("000000000000004a00000000")
    plaintext = Vector{UInt8}(b"Ladies and Gentlemen of the class of '99: If I could offer you only one tip for the future, sunscreen would be it.")
    expected_ct = hex2bytes(
        "6e2e359a2568f98041ba0728dd0d6981" *
        "e97e7aec1d4360c20a27afccfd9fae0b" *
        "f91b65c5524733ab8f593dabcd62b357" *
        "1639d624e65152ab8f530c359f0861d8" *
        "07ca0dbf500d6a6156a38e088a22b65e" *
        "52bc514d16ccf806818ce91ab7793736" *
        "5af90bbf74a35be6b40b8eedf2785e42" *
        "874d"
    )
    ct = chacha20_encrypt(key, nonce, plaintext; counter=UInt32(1))
    @test ct == expected_ct
    @test chacha20_decrypt(key, nonce, ct; counter=UInt32(1)) == plaintext
end

@testset "ChaCha20 block (RFC 8439 §2.3.2)" begin
    key = hex2bytes("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f")
    nonce = hex2bytes("000000090000004a00000000")
    block = Crypto25519.chacha20_block(key, UInt32(1), nonce)
    expected = hex2bytes(
        "10f1e7e4d13b5915500fdd1fa32071c4" *
        "c7d1f4c733c068030422aa9ac3d46c4e" *
        "d2826446079faa0914c2d705d98b02a2" *
        "b5129cd1de164eb9cbd083e8a2503c4e"
    )
    @test block == expected
end

@testset "Poly1305 (RFC 8439 §2.5.2)" begin
    key = hex2bytes("85d6be7857556d337f4452fe42d506a80103808afb0db2fd4abff6af4149f51b")
    msg = Vector{UInt8}(b"Cryptographic Forum Research Group")
    @test bytes2hex(poly1305_mac(key, msg)) == "a8061dc1305136c6c22b8baf0c0127a9"
end

@testset "ChaCha20-Poly1305 AEAD (RFC 8439 §2.8.2)" begin
    key = hex2bytes("808182838485868788898a8b8c8d8e8f909192939495969798999a9b9c9d9e9f")
    nonce = hex2bytes("070000004041424344454647")
    aad = hex2bytes("50515253c0c1c2c3c4c5c6c7")
    plaintext = Vector{UInt8}(b"Ladies and Gentlemen of the class of '99: If I could offer you only one tip for the future, sunscreen would be it.")

    ct_tag = chacha20_poly1305_encrypt(key, nonce, plaintext, aad)
    expected_ct = hex2bytes(
        "d31a8d34648e60db7b86afbc53ef7ec2" *
        "a4aded51296e08fea9e2b5a736ee62d6" *
        "3dbea45e8ca9671282fafb69da92728b" *
        "1a71de0a9e060b2905d6a5b67ecd3b36" *
        "92ddbd7f2d778b8c9803aee328091b58" *
        "fab324e4fad675945585808b4831d7bc" *
        "3ff4def08e4b7a9de576d26586cec64b" *
        "6116"
    )
    expected_tag = hex2bytes("1ae10b594f09e26a7e902ecbd0600691")

    @test ct_tag[1:end-16] == expected_ct
    @test ct_tag[end-15:end] == expected_tag
    @test chacha20_poly1305_decrypt(key, nonce, ct_tag, aad) == plaintext

    tampered = copy(ct_tag); tampered[1] ⊻= 0x01
    @test_throws ErrorException chacha20_poly1305_decrypt(key, nonce, tampered, aad)
end

@testset "X25519 (RFC 7748 §6.1)" begin
    alice_sk = hex2bytes("77076d0a7318a57d3c16c17251b26645df4c2f87ebc0992ab177fba51db92c2a")
    alice_pk = x25519_public_key(alice_sk)
    @test bytes2hex(alice_pk) == "8520f0098930a754748b7ddcb43ef75a0dbf3a0d26381af4eba4a98eaa9b4e6a"

    bob_sk = hex2bytes("5dab087e624a8a4b79e17f8b83800ee66f3bb1292618b6fd1c2f8b27ff88e0eb")
    bob_pk = x25519_public_key(bob_sk)
    @test bytes2hex(bob_pk) == "de9edb7d7b7dc1b4d35b61c2ece435373f8343c85b78674dadfc7e146f882b4f"

    alice_shared = x25519(alice_sk, bob_pk)
    bob_shared = x25519(bob_sk, alice_pk)
    @test alice_shared == bob_shared
    @test bytes2hex(alice_shared) == "4a5d9d5ba4ce2de1728e3bf480350f25e07e21c947d19e3376f09b3c1e161742"
end

@testset "Ed25519 (RFC 8032 §7.1)" begin
    using SHA: sha2_512

    # Test 1: empty message
    sk1 = hex2bytes("9d61b19deffd5a60ba844af492ec2cc44449c5697b326919703bac031cae7f60")
    pk1_expected = hex2bytes("d75a980182b10ab7d54bfed3c964073a0ee172f3daa62325af021a68f707511a")

    h = sha2_512(sk1)
    a = h[1:32]; a[1] &= 248; a[32] &= 127; a[32] |= 64
    pk1 = Crypto25519.ge_tobytes(Crypto25519.ge_scalarmult_base(a))
    @test pk1 == pk1_expected

    sig1 = ed25519_sign(UInt8[], sk1)
    expected_sig1 = hex2bytes(
        "e5564300c360ac729086e2cc806e828a" *
        "84877f1eb8e5d974d873e06522490155" *
        "5fb8821590a33bacc61e39701cf9b46b" *
        "d25bf5f0595bbe24655141438e7a100b"
    )
    @test sig1 == expected_sig1
    @test ed25519_verify(sig1, UInt8[], pk1)

    # Test 2: one-byte message 0x72
    sk2 = hex2bytes("4ccd089b28ff96da9db6c346ec114e0f5b8a319f35aba624da8cf6ed4fb8a6fb")
    pk2_expected = hex2bytes("3d4017c3e843895a92b70aa74d1b7ebc9c982ccf2ec4968cc0cd55f12af4660c")

    h2 = sha2_512(sk2)
    a2 = h2[1:32]; a2[1] &= 248; a2[32] &= 127; a2[32] |= 64
    pk2 = Crypto25519.ge_tobytes(Crypto25519.ge_scalarmult_base(a2))
    @test pk2 == pk2_expected

    sig2 = ed25519_sign(UInt8[0x72], sk2)
    expected_sig2 = hex2bytes(
        "92a009a9f0d4cab8720e820b5f642540" *
        "a2b27b5416503f8fb3762223ebdb69da" *
        "085ac1e43e15996e458f3613d0f11d8c" *
        "387b2eaeb4302aeeb00d291612bb0c00"
    )
    @test sig2 == expected_sig2
    @test ed25519_verify(sig2, UInt8[0x72], pk2)

    # Tampered signature should fail
    bad_sig = copy(sig2); bad_sig[1] ⊻= 0x01
    @test !ed25519_verify(bad_sig, UInt8[0x72], pk2)
end

@testset "Roundtrip" begin
    sk1, pk1 = x25519_keypair()
    sk2, pk2 = x25519_keypair()
    @test x25519(sk1, pk2) == x25519(sk2, pk1)

    sk, pk = ed25519_keypair()
    msg = Vector{UInt8}(b"test message")
    sig = ed25519_sign(msg, sk)
    @test ed25519_verify(sig, msg, pk)
    @test !ed25519_verify(sig, Vector{UInt8}(b"wrong message"), pk)

    key = rand(UInt8, 32); nonce = rand(UInt8, 12)
    pt = Vector{UInt8}(b"hello world"); aad = Vector{UInt8}(b"metadata")
    ct = chacha20_poly1305_encrypt(key, nonce, pt, aad)
    @test chacha20_poly1305_decrypt(key, nonce, ct, aad) == pt
end

end # testset
