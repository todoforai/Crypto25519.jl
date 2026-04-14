# X25519 Diffie-Hellman — RFC 7748
# Pure Julia, uses Montgomery ladder from curve25519.jl

const X25519_BASEPOINT = let
    u = zeros(UInt8, 32)
    u[1] = 9
    u
end

"""
    x25519(k, u) -> Vector{UInt8}

X25519 Diffie-Hellman. `k` is 32-byte scalar, `u` is 32-byte u-coordinate.
"""
function x25519(k::AbstractVector{UInt8}, u::AbstractVector{UInt8})::Vector{UInt8}
    length(k) == 32 || throw(ArgumentError("scalar must be 32 bytes"))
    length(u) == 32 || throw(ArgumentError("u-coordinate must be 32 bytes"))
    x25519_scalar_mult(k, u)
end

"""Compute X25519 public key from 32-byte secret key."""
x25519_public_key(sk::AbstractVector{UInt8}) = x25519(sk, X25519_BASEPOINT)

"""Generate a random X25519 keypair using OS CSPRNG. Returns (secret_key, public_key)."""
function x25519_keypair()
    sk = rand(RandomDevice(), UInt8, 32)
    (sk, x25519_public_key(sk))
end
