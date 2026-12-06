#!/usr/bin/env python3
"""
Hybrid Involutory Hill-Vigenere Cipher with 4-Prime ESRKGS-RSA
==============================================================
Reference implementation and verification suite accompanying research supervised
by Salwa Nursyahida (Department of Mathematics, UIN Sunan Gunung Djati Bandung):
  - M. R. Aldifa & S. Nursyahida (2024), hybrid Vigenere-Hill-RSA cryptosystem
    combining Acharya's 4x4 involutory key matrix over Z_256 with the 4-prime
    Enhanced Security RSA Key Generation Scheme (ESRKGS).

Mathematical Construction
-------------------------
1. Involutory 4x4 Hill Matrix over Z_256 (self-invertible, K^2 == I_4 mod 256):
   Given a 4-character key mapped to a 2x2 submatrix A_22 over Z_256 and an odd
   scalar k (coprime to 256, default k = 1):
       A_11 = -A_22           (mod 256)
       A_12 = k * (I_2 - A_11) (mod 256)
       A_21 = k^{-1} * (I_2 + A_11) (mod 256)
       K = [[A_11, A_12], [A_21, A_22]] (mod 256)
   Because K^2 == I_4 (mod 256), encryption and decryption share the same matrix
   K with no matrix inversion required at decryption time.

2. 4-Prime ESRKGS-RSA Key Generation:
   Given four distinct primes (p, q, r, s):
       n = p * q,           m = r * s
       phi(n) = (p-1)(q-1), phi(m) = (r-1)(s-1)
       N = phi(n) * phi(m)
       E_1 = e_1^{e_2} mod N   (with gcd(e_1, phi(n)) = 1, gcd(e_2, phi(m)) = 1)
       M = N * E_1
       Choose E coprime to M, and compute D = E^{-1} mod M.
   Since N | M and phi(n) | N, E * D == 1 (mod phi(n)), guaranteeing exact RSA
   decryption c^D == v (mod n) for all 0 <= v < n.

3. Layered Encryption Pipeline:
   Plaintext -> 4x4 Involutory Hill (mod 256) -> Vigenere shift (mod 256)
             -> ESRKGS-RSA modular exponentiation (mod n) -> 3-digit blocks.

Usage:
    python3 hybrid_involutory_hill_esrkgs_rsa.py
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Sequence, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# 1. Involutory 4x4 Hill Matrix over Z_256
# ---------------------------------------------------------------------------

def build_involutory_matrix_4x4(key_4chars: str, scalar_k: int = 1) -> np.ndarray:
    """
    Construct a 4x4 involutory matrix K over Z_256 (K^2 == I_4 mod 256)
    seeded by a 4-character ASCII key.
    """
    if len(key_4chars) != 4:
        raise ValueError("Hill key must be exactly 4 characters.")
    if math.gcd(scalar_k, 256) != 1:
        raise ValueError("scalar_k must be odd (coprime to 256).")

    kb = [ord(c) % 256 for c in key_4chars]
    a22 = np.array([[kb[0], kb[1]], [kb[2], kb[3]]], dtype=np.int64)
    i2 = np.eye(2, dtype=np.int64)

    a11 = (-a22) % 256
    k_inv = pow(scalar_k, -1, 256)
    a12 = (scalar_k * (i2 - a11)) % 256
    a21 = (k_inv * (i2 + a11)) % 256

    mat = np.block([[a11, a12], [a21, a22]]) % 256
    return mat


def is_involutory_mod(mat: np.ndarray, modulus: int = 256) -> bool:
    """Verify that mat @ mat == I (mod modulus)."""
    n = mat.shape[0]
    prod = (mat @ mat) % modulus
    return bool(np.array_equal(prod, np.eye(n, dtype=np.int64)))


def hill_transform_bytes(data: Sequence[int], key_mat: np.ndarray) -> List[int]:
    """
    Apply a 4x4 involutory Hill cipher over Z_256 to 4-byte column blocks.
    Because K is involutory, applying the same function twice recovers `data`.
    """
    if len(data) % 4 != 0:
        raise ValueError("Input byte length must be a multiple of 4.")
    out: List[int] = []
    for i in range(0, len(data), 4):
        vec = np.array(data[i : i + 4], dtype=np.int64)
        out.extend(((key_mat @ vec) % 256).tolist())
    return out


# ---------------------------------------------------------------------------
# 2. Vigenere Layer over Z_256
# ---------------------------------------------------------------------------

def vigenere_encrypt_bytes(data: Sequence[int], key: str) -> List[int]:
    kb = [ord(c) % 256 for c in key]
    return [(val + kb[i % len(kb)]) % 256 for i, val in enumerate(data)]


def vigenere_decrypt_bytes(data: Sequence[int], key: str) -> List[int]:
    kb = [ord(c) % 256 for c in key]
    return [(val - kb[i % len(kb)]) % 256 for i, val in enumerate(data)]


# ---------------------------------------------------------------------------
# 3. 4-Prime ESRKGS-RSA Key Generation and Cipher
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ESRKGSKeyPair:
    p: int
    q: int
    r: int
    s: int
    n: int
    m: int
    phi_n: int
    phi_m: int
    big_n: int
    e1_aux: int
    modulus_m: int
    public_e: int
    private_d: int


def _is_prime(num: int) -> bool:
    if num < 2:
        return False
    if num in (2, 3):
        return True
    if num % 2 == 0:
        return False
    for d in range(3, math.isqrt(num) + 1, 2):
        if num % d == 0:
            return False
    return True


def generate_esrkgs_keys(
    p: int, q: int, r: int, s: int, e1: int, e2: int, public_e: int
) -> ESRKGSKeyPair:
    """
    Generate an ESRKGS-RSA keypair from four distinct primes (p, q, r, s),
    auxiliary exponents (e1, e2), and public exponent E.
    """
    primes = (p, q, r, s)
    if len(set(primes)) != 4 or not all(_is_prime(x) for x in primes):
        raise ValueError("p, q, r, s must be four distinct prime numbers.")

    n = p * q
    m = r * s
    phi_n = (p - 1) * (q - 1)
    phi_m = (r - 1) * (s - 1)
    big_n = phi_n * phi_m

    if math.gcd(e1, phi_n) != 1 or math.gcd(e2, phi_m) != 1:
        raise ValueError("Require gcd(e1, phi(n)) = 1 and gcd(e2, phi(m)) = 1.")

    e1_aux = pow(e1, e2, big_n)
    modulus_m = big_n * e1_aux

    if math.gcd(public_e, modulus_m) != 1:
        raise ValueError("public_e must be coprime to N * E1.")

    private_d = pow(public_e, -1, modulus_m)
    return ESRKGSKeyPair(
        p=p, q=q, r=r, s=s,
        n=n, m=m, phi_n=phi_n, phi_m=phi_m,
        big_n=big_n, e1_aux=e1_aux, modulus_m=modulus_m,
        public_e=public_e, private_d=private_d,
    )


# ---------------------------------------------------------------------------
# 4. Full Hybrid Encrypt / Decrypt Pipeline
# ---------------------------------------------------------------------------

def hybrid_encrypt(
    plaintext: str, key_4chars: str, rsa_keys: ESRKGSKeyPair, scalar_k: int = 1
) -> Tuple[List[int], str]:
    """
    Encrypt plaintext via:
        4x4 Involutory Hill (mod 256) -> Vigenere (mod 256) -> ESRKGS-RSA (mod n).
    Pads plaintext with trailing spaces if its length is not a multiple of 4.
    """
    padded = plaintext
    rem = len(padded) % 4
    if rem != 0:
        padded += " " * (4 - rem)

    pt_bytes = [ord(c) for c in padded]
    k_mat = build_involutory_matrix_4x4(key_4chars, scalar_k=scalar_k)
    hill_bytes = hill_transform_bytes(pt_bytes, k_mat)
    vig_bytes = vigenere_encrypt_bytes(hill_bytes, key_4chars)

    if any(b >= rsa_keys.n for b in vig_bytes):
        raise ValueError(
            f"Intermediate byte exceeds RSA modulus n={rsa_keys.n}; "
            "choose primes with p*q > 255 for arbitrary byte streams."
        )

    rsa_cipher = [pow(b, rsa_keys.public_e, rsa_keys.n) for b in vig_bytes]
    width = len(str(rsa_keys.n - 1))
    formatted = "".join(f"{c:0{width}d}" for c in rsa_cipher)
    return rsa_cipher, formatted


def hybrid_decrypt(
    rsa_cipher: Sequence[int],
    key_4chars: str,
    rsa_keys: ESRKGSKeyPair,
    scalar_k: int = 1,
) -> str:
    """
    Decrypt ciphertext via:
        ESRKGS-RSA decryption (mod n) -> Vigenere inverse (mod 256)
        -> 4x4 Involutory Hill (mod 256).
    """
    vig_bytes = [pow(c, rsa_keys.private_d, rsa_keys.n) for c in rsa_cipher]
    hill_bytes = vigenere_decrypt_bytes(vig_bytes, key_4chars)
    k_mat = build_involutory_matrix_4x4(key_4chars, scalar_k=scalar_k)
    pt_bytes = hill_transform_bytes(hill_bytes, k_mat)
    return "".join(chr(b) for b in pt_bytes)


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def run_verification() -> None:
    print("Running Hybrid Involutory Hill-Vigenere + ESRKGS-RSA verification...")

    # 1. Verify involutory property K^2 == I_4 (mod 256) across multiple keys & odd scalars
    for key in ("NKRF", "MATH", "UIN!", "2026"):
        for k_val in (1, 3, 7, 15):
            k_mat = build_involutory_matrix_4x4(key, scalar_k=k_val)
            assert is_involutory_mod(k_mat, 256), f"Matrix not involutory for {key}, k={k_val}"
    print("[PASS] 4x4 Hill key matrices satisfy K^2 == I_4 (mod 256)")

    # 2. Reproduce exact thesis test vector:
    #    Plaintext = "Glory Man United", Key = "NKRF"
    #    Primes: p=23, q=11, r=3, s=5; e1=167, e2=3 -> E1=503, E=31, n=253, D=542591
    thesis_keys = generate_esrkgs_keys(p=23, q=11, r=3, s=5, e1=167, e2=3, public_e=31)
    assert thesis_keys.n == 253
    assert thesis_keys.e1_aux == 503
    assert thesis_keys.private_d == 542591
    assert (thesis_keys.public_e * thesis_keys.private_d) % thesis_keys.phi_n == 1

    plaintext = "Glory Man United"
    expected_cipher_str = "021225139060238178242097146088252184148084013150"
    cipher_blocks, cipher_str = hybrid_encrypt(plaintext, "NKRF", thesis_keys)
    assert cipher_str == expected_cipher_str, (
        f"Ciphertext mismatch:\n  got:      {cipher_str}\n  expected: {expected_cipher_str}"
    )
    recovered = hybrid_decrypt(cipher_blocks, "NKRF", thesis_keys)
    assert recovered == plaintext, f"Decryption mismatch: got {recovered!r}"
    print(f"[PASS] Thesis test vector exact match (D={thesis_keys.private_d}, "
          f"ciphertext={cipher_str})")

    # 3. Verify lossless round-trip for arbitrary ASCII messages with n = p*q > 256
    general_keys = generate_esrkgs_keys(p=29, q=31, r=5, s=7, e1=17, e2=5, public_e=13)
    assert general_keys.n == 899 > 256
    sample = "Computational Mathematics Research @ UIN SGD 2026!"
    c_blocks, _ = hybrid_encrypt(sample, "MATH", general_keys, scalar_k=3)
    dec = hybrid_decrypt(c_blocks, "MATH", general_keys, scalar_k=3).rstrip(" ")
    assert dec == sample
    print(f"[PASS] General lossless round-trip verified (n={general_keys.n}, "
          f"D={general_keys.private_d})")


if __name__ == "__main__":
    run_verification()
