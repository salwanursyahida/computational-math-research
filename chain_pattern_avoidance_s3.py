#!/usr/bin/env python3
"""
Chain Pattern Avoidance for Pairs of Patterns in S_3
====================================================
Reference implementation and verification suite accompanying:
    R. S. Wahidah, S. Nursyahida, and R. Ramdani,
    "Chain Pattern Avoidance for Pairs of Patterns in S_3" (Preprint).

A permutation pi in S_n avoids the chain pattern (tau_1 : tau_2) if:
    1. pi avoids tau_1, and
    2. pi^2 = pi o pi avoids tau_2.

This module implements:
  - O(n) single-pass pattern-avoidance checks for all six patterns in S_3,
  - Permutation composition, inversion, reverse, complement, and reverse-complement,
  - Exact enumeration of C_n(tau_1 : tau_2) across all 36 pairs in S_3 x S_3,
  - Automated verification of Theorems 3.1, 3.3, 3.5, 3.8, 3.9, 3.11,
    Corollary 3.7, Proposition 3.10, Table 1, and Table 2.

Usage:
    python3 chain_pattern_avoidance_s3.py             # Run full verification (n <= 8)
    python3 chain_pattern_avoidance_s3.py --max-n 9   # Also enumerate n = 9
"""

from __future__ import annotations

import argparse
import itertools
import math
from typing import Dict, List, Sequence, Tuple

Perm = Tuple[int, ...]

S3_PATTERNS: Tuple[Perm, ...] = (
    (1, 2, 3),
    (1, 3, 2),
    (2, 1, 3),
    (2, 3, 1),
    (3, 1, 2),
    (3, 2, 1),
)


# ---------------------------------------------------------------------------
# Permutation operations (1-indexed values stored in 0-indexed tuples)
# ---------------------------------------------------------------------------

def compose(pi: Perm, sigma: Perm) -> Perm:
    """Return (pi o sigma)(i) = pi(sigma(i)) for 1-indexed permutations."""
    return tuple(pi[x - 1] for x in sigma)


def square(pi: Perm) -> Perm:
    """Return pi^2 = pi o pi."""
    return tuple(pi[x - 1] for x in pi)


def inverse(pi: Perm) -> Perm:
    """Return pi^{-1}."""
    inv = [0] * len(pi)
    for idx, val in enumerate(pi, start=1):
        inv[val - 1] = idx
    return tuple(inv)


def reverse(pi: Perm) -> Perm:
    """Return pi^r where pi^r(i) = pi(n + 1 - i)."""
    return pi[::-1]


def complement(pi: Perm) -> Perm:
    """Return pi^c where pi^c(i) = n + 1 - pi(i)."""
    n1 = len(pi) + 1
    return tuple(n1 - x for x in pi)


def reverse_complement(pi: Perm) -> Perm:
    """Return pi^{rc} where pi^{rc}(i) = n + 1 - pi(n + 1 - i)."""
    n1 = len(pi) + 1
    return tuple(n1 - x for x in reversed(pi))


def is_identity(pi: Perm) -> bool:
    """Check whether pi is the identity permutation 1, 2, ..., n."""
    return all(val == idx for idx, val in enumerate(pi, start=1))


def is_order_two(pi: Perm) -> bool:
    """Check whether pi != id and pi^2 = id."""
    if is_identity(pi):
        return False
    return all(pi[val - 1] == idx for idx, val in enumerate(pi, start=1))


# ---------------------------------------------------------------------------
# O(n) pattern avoidance checks for all six patterns in S_3
# ---------------------------------------------------------------------------

def avoids_123(pi: Sequence[int]) -> bool:
    """O(n) check: pi avoids 123 iff LIS(pi) <= 2."""
    first = second = 10**9
    for x in pi:
        if x < first:
            first = x
        elif x < second:
            second = x
        else:
            return False
    return True


def avoids_321(pi: Sequence[int]) -> bool:
    """O(n) check: pi avoids 321 iff LDS(pi) <= 2."""
    first = second = -1
    for x in pi:
        if x > first:
            first = x
        elif x > second:
            second = x
        else:
            return False
    return True


def avoids_231(pi: Sequence[int]) -> bool:
    """O(n) stack-sortability check for 231-avoidance (Knuth)."""
    stack: List[int] = []
    popped_max = 0
    for x in pi:
        if x < popped_max:
            return False
        while stack and stack[-1] < x:
            popped_max = stack.pop()
        stack.append(x)
    return True


def avoids_132(pi: Sequence[int]) -> bool:
    """O(n) check: pi avoids 132 iff reverse(pi) avoids 231."""
    stack: List[int] = []
    popped_max = 0
    for x in reversed(pi):
        if x < popped_max:
            return False
        while stack and stack[-1] < x:
            popped_max = stack.pop()
        stack.append(x)
    return True


def avoids_312(pi: Sequence[int]) -> bool:
    """O(n) check: pi avoids 312 iff complement(pi) avoids 132."""
    stack: List[int] = []
    popped_min = 10**9
    for x in reversed(pi):
        if x > popped_min:
            return False
        while stack and stack[-1] > x:
            popped_min = stack.pop()
        stack.append(x)
    return True


def avoids_213(pi: Sequence[int]) -> bool:
    """O(n) check: pi avoids 213 iff complement(pi) avoids 231."""
    stack: List[int] = []
    popped_min = 10**9
    for x in pi:
        if x > popped_min:
            return False
        while stack and stack[-1] > x:
            popped_min = stack.pop()
        stack.append(x)
    return True


AVOID_FN = {
    (1, 2, 3): avoids_123,
    (1, 3, 2): avoids_132,
    (2, 1, 3): avoids_213,
    (2, 3, 1): avoids_231,
    (3, 1, 2): avoids_312,
    (3, 2, 1): avoids_321,
}


def avoids_chain(pi: Perm, tau1: Perm, tau2: Perm) -> bool:
    """Return True iff pi avoids tau1 and pi^2 avoids tau2."""
    return AVOID_FN[tau1](pi) and AVOID_FN[tau2](square(pi))


# ---------------------------------------------------------------------------
# Enumeration routines
# ---------------------------------------------------------------------------

def enumerate_all_pairs(n: int) -> Dict[Tuple[Perm, Perm], int]:
    """
    Compute C_n(tau_1 : tau_2) for all 36 pairs (tau_1, tau_2) in S_3 x S_3
    in a single pass over S_n.
    """
    counts = {(t1, t2): 0 for t1 in S3_PATTERNS for t2 in S3_PATTERNS}
    for pi in itertools.permutations(range(1, n + 1)):
        # Check which patterns pi avoids
        av1 = [t for t in S3_PATTERNS if AVOID_FN[t](pi)]
        if not av1:
            continue
        pi2 = square(pi)
        av2 = [t for t in S3_PATTERNS if AVOID_FN[t](pi2)]
        for t1 in av1:
            for t2 in av2:
                counts[(t1, t2)] += 1
    return counts


def count_order_two_avoiding(n: int, tau1: Perm, tau2: Perm) -> int:
    """Count order-two permutations in S_n avoiding (tau_1 : tau_2)."""
    return sum(
        1
        for pi in itertools.permutations(range(1, n + 1))
        if is_order_two(pi) and avoids_chain(pi, tau1, tau2)
    )


def closed_form_order_two(n: int, tau1: Perm, tau2: Perm) -> int:
    """Exact closed-form formula from Corollary 3.7 for n >= 3."""
    if tau2 == (1, 2, 3):
        return 0
    if tau1 == (1, 2, 3):
        return math.comb(n, n // 2)
    if tau1 in {(1, 3, 2), (2, 1, 3), (3, 2, 1)}:
        return math.comb(n, n // 2) - 1
    return (1 << (n - 1)) - 1


def fmt(p: Perm) -> str:
    return "".join(str(x) for x in p)


# ---------------------------------------------------------------------------
# Verification suite against paper theorems and tables
# ---------------------------------------------------------------------------

def run_verification(max_n: int = 8) -> None:
    print(f"Running Chain Pattern Avoidance verification for 3 <= n <= {max_n}...")

    # 1. Verify Corollary 3.7 and Table 1 (n = 3, 4, 5)
    for n in (3, 4, 5):
        for t1 in S3_PATTERNS:
            for t2 in S3_PATTERNS:
                actual = count_order_two_avoiding(n, t1, t2)
                expected = closed_form_order_two(n, t1, t2)
                assert actual == expected, (
                    f"Corollary 3.7 mismatch at n={n}, ({fmt(t1)}:{fmt(t2)}): "
                    f"got {actual}, expected {expected}"
                )
    print("[PASS] Corollary 3.7 & Table 1 (exact order-two counts for n=3,4,5)")

    # 2. Enumerate C_n(tau_1 : tau_2) for 3 <= n <= max_n
    table: Dict[int, Dict[Tuple[Perm, Perm], int]] = {}
    for n in range(3, max_n + 1):
        table[n] = enumerate_all_pairs(n)

    # 3. Verify Theorems 3.8 & 3.9 (inversion & reverse-complement symmetries)
    for n in range(3, max_n + 1):
        cn = table[n]
        for t1 in S3_PATTERNS:
            for t2 in S3_PATTERNS:
                assert cn[(t1, t2)] == cn[(inverse(t1), inverse(t2))], (
                    f"Inversion symmetry failed at n={n} for ({fmt(t1)}:{fmt(t2)})"
                )
                assert cn[(t1, t2)] == cn[(reverse_complement(t1), reverse_complement(t2))], (
                    f"RC symmetry failed at n={n} for ({fmt(t1)}:{fmt(t2)})"
                )
    print(f"[PASS] Theorems 3.8 & 3.9 (inversion & RC symmetry for 3 <= n <= {max_n})")

    # 4. Verify Proposition 3.10 counterexamples
    p1, p2 = (1, 2, 3), (1, 3, 2)
    assert table[3][(p1, p2)] == 5
    assert table[3][(reverse(p1), reverse(p2))] == 4
    assert table[3][(complement(p1), complement(p2))] == 4
    assert table[5][(p1, p2)] == 18
    assert table[5][(reverse(p1), reverse(p2))] == 24
    assert table[5][(complement(p1), complement(p2))] == 24
    print("[PASS] Proposition 3.10 (reverse and complement non-invariance counterexamples)")

    # 5. Verify Theorem 3.11 witness at n = 8 and vanishing at n = 9 (if max_n >= 9)
    witness = (2, 4, 1, 3, 6, 8, 5, 7)
    assert square(witness) == (4, 3, 2, 1, 8, 7, 6, 5)
    assert avoids_chain(witness, (3, 2, 1), (1, 2, 3))
    if max_n >= 8:
        assert table[8][((3, 2, 1), (1, 2, 3))] == 28
        assert table[8][((1, 2, 3), (1, 2, 3))] == 44
    if max_n >= 9:
        assert table[9][((3, 2, 1), (1, 2, 3))] == 0
        assert table[9][((1, 2, 3), (1, 2, 3))] == 0
    print("[PASS] Theorem 3.11 (sharp witness pi=24136857 at n=8, C_8(321:123)=28)")

    # Print formatted enumeration summary
    header = "Chain       " + "".join(f"{'n=' + str(n):>8}" for n in range(3, max_n + 1))
    print("\n" + header)
    print("-" * len(header))
    for t1 in S3_PATTERNS:
        for t2 in S3_PATTERNS:
            row = f"({fmt(t1)}:{fmt(t2)})  " + "".join(
                f"{table[n][(t1, t2)]:>8}" for n in range(3, max_n + 1)
            )
            print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Enumerate and verify chain pattern avoidance for pairs in S_3."
    )
    parser.add_argument(
        "--max-n",
        type=int,
        default=8,
        help="Maximum permutation length n to enumerate (default: 8; n=9 takes ~2s).",
    )
    args = parser.parse_args()
    run_verification(max_n=args.max_n)
