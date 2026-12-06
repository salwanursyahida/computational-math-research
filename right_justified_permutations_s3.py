#!/usr/bin/env python3
"""
Right-Justified Pattern Sets and Active-Site Enumeration in S_3
===============================================================
Reference implementation and verification suite accompanying research supervised
by Salwa Nursyahida (Department of Mathematics, UIN Sunan Gunung Djati Bandung):
  - N. Cahyani & S. Nursyahida (2025), right-justified permutation pattern sets
    avoiding non-empty subsets P of S_3 and active-site generating-tree analysis.

Mathematical Background
-----------------------
For a set of patterns P subseteq S_3, let Av_n(P) denote the set of permutations
in S_n avoiding every pattern in P. Given pi in Av_n(P), an insertion position
j in {0, 1, ..., n} is an *active site* if inserting (n + 1) at index j produces
a permutation in Av_{n+1}(P).

A pattern set P is *right-justified* if the rightmost insertion position (j = n,
appending n + 1 at the end of pi) is an active site for every n >= 1 and every
pi in Av_n(P).

Key Results Verified
--------------------
1. Exhaustive screening across all 2^6 - 1 = 63 non-empty subsets P of S_3
   identifies exactly 15 right-justified pattern sets: precisely the 2^4 - 1
   non-empty subsets of {132, 231, 312, 321} (the patterns in S_3 not ending
   with their maximum element 3).
2. Generating-tree identity:
       |Av_{n+1}(P)| = sum_{pi in Av_n(P)} active_sites(pi, P)
   verified across all 15 right-justified sets for n = 1..6.
3. Exact enumeration sequences for each of the 15 right-justified pattern sets
   (including Catalan numbers for singleton patterns, 2^{n-1} for pairs such as
   {132, 231}, {132, 312}, {231, 312}, {231, 321}, {312, 321}, and binomial
   formulas for {132, 321} etc.).

Usage:
    python3 right_justified_permutations_s3.py
    python3 right_justified_permutations_s3.py --max-n 7
"""

from __future__ import annotations

import argparse
import itertools
import math
from typing import Dict, FrozenSet, Iterable, List, Sequence, Tuple

Perm = Tuple[int, ...]
PatternSet = FrozenSet[Perm]

S3_PATTERNS: Tuple[Perm, ...] = (
    (1, 2, 3),
    (1, 3, 2),
    (2, 1, 3),
    (2, 3, 1),
    (3, 1, 2),
    (3, 2, 1),
)

RIGHT_JUSTIFIED_BASE: FrozenSet[Perm] = frozenset({
    (1, 3, 2),
    (2, 3, 1),
    (3, 1, 2),
    (3, 2, 1),
})


# ---------------------------------------------------------------------------
# O(n) pattern-avoidance checks for all six patterns in S_3
# ---------------------------------------------------------------------------

def avoids_123(pi: Sequence[int]) -> bool:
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


def avoids_set(pi: Sequence[int], patterns: Iterable[Perm]) -> bool:
    """Return True iff pi avoids every pattern in `patterns`."""
    return all(AVOID_FN[p](pi) for p in patterns)


# ---------------------------------------------------------------------------
# Active sites, right-justification test, and generating-tree enumeration
# ---------------------------------------------------------------------------

def active_sites(pi: Perm, patterns: PatternSet) -> List[int]:
    """
    Return all indices j in {0, ..., len(pi)} such that inserting (len(pi) + 1)
    at position j yields a permutation avoiding `patterns`.
    """
    n_next = len(pi) + 1
    sites: List[int] = []
    for j in range(n_next):
        candidate = pi[:j] + (n_next,) + pi[j:]
        if avoids_set(candidate, patterns):
            sites.append(j)
    return sites


def is_right_justified_up_to(patterns: PatternSet, max_n: int = 5) -> bool:
    """
    Test whether appending (n + 1) to the rightmost position preserves P-avoidance
    for every pi in Av_n(P) across 1 <= n <= max_n.
    """
    current: List[Perm] = [(1,)]
    for n in range(1, max_n + 1):
        next_level: List[Perm] = []
        for pi in current:
            # Rightmost insertion must always stay in Av_{n+1}(P)
            if not avoids_set(pi + (n + 1,), patterns):
                return False
            for j in active_sites(pi, patterns):
                next_level.append(pi[:j] + (n + 1,) + pi[j:])
        current = next_level
    return True


def enumerate_av_by_active_sites(
    patterns: PatternSet, max_n: int
) -> Dict[int, List[Perm]]:
    """
    Build Av_n(P) for n = 1..max_n via the generating tree of active sites
    (inserting n + 1 into each active site of every permutation in Av_n(P)).
    """
    levels: Dict[int, List[Perm]] = {1: [(1,)]}
    for n in range(1, max_n):
        nxt: List[Perm] = []
        for pi in levels[n]:
            for j in active_sites(pi, patterns):
                nxt.append(pi[:j] + (n + 1,) + pi[j:])
        levels[n + 1] = nxt
    return levels


def all_nonempty_subsets(items: Sequence[Perm]) -> List[PatternSet]:
    """Return all 2^len(items) - 1 non-empty subsets ordered by size."""
    result: List[PatternSet] = []
    for k in range(1, len(items) + 1):
        for comb in itertools.combinations(items, k):
            result.append(frozenset(comb))
    return result


def fmt_set(patterns: PatternSet) -> str:
    return "{" + ", ".join("".join(str(x) for x in p) for p in sorted(patterns)) + "}"


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def run_verification(max_n: int = 6) -> None:
    print(f"Screening all 63 non-empty subsets of S_3 (max_n={max_n})...")

    # 1. Screen all 2^6 - 1 = 63 non-empty subsets of S_3
    subsets = all_nonempty_subsets(S3_PATTERNS)
    assert len(subsets) == 63

    rj_sets = [P for P in subsets if is_right_justified_up_to(P, max_n=5)]
    expected_rj = all_nonempty_subsets(tuple(sorted(RIGHT_JUSTIFIED_BASE)))

    assert len(rj_sets) == 15, f"Expected 15 right-justified sets, found {len(rj_sets)}"
    assert set(rj_sets) == set(expected_rj), "Right-justified set characterization mismatch"
    print("[PASS] Exactly 15 of 63 non-empty subsets of S_3 are right-justified "
          "(all non-empty subsets of {132, 231, 312, 321})")

    # 2. Cross-validate generating-tree enumeration against direct S_n filtering (n <= 6)
    direct_max = min(max_n, 6)
    for P in rj_sets:
        tree_levels = enumerate_av_by_active_sites(P, max_n=max_n)
        for n in range(1, direct_max + 1):
            brute = [
                pi for pi in itertools.permutations(range(1, n + 1))
                if avoids_set(pi, P)
            ]
            assert len(tree_levels[n]) == len(brute), (
                f"Active-site enumeration mismatch for {fmt_set(P)} at n={n}"
            )
            assert set(tree_levels[n]) == set(brute)
            # Confirm rightmost site is active for every pi in Av_n(P)
            for pi in tree_levels[n]:
                sites = active_sites(pi, P)
                assert n in sites, f"Rightmost site inactive for pi={pi}, P={fmt_set(P)}"
    print(f"[PASS] Active-site generating tree matches brute-force Av_n(P) for 1 <= n <= {direct_max}")

    # 3. Verify closed-form benchmark sequences for singletons (Catalan) and key pairs
    catalan = [math.comb(2 * n, n) // (n + 1) for n in range(1, max_n + 1)]
    for tau in sorted(RIGHT_JUSTIFIED_BASE):
        levels = enumerate_av_by_active_sites(frozenset({tau}), max_n=max_n)
        seq = [len(levels[n]) for n in range(1, max_n + 1)]
        assert seq == catalan, f"Catalan mismatch for {tau}: {seq} != {catalan}"
    print("[PASS] Singleton right-justified classes match Catalan numbers C_n")

    # Verify {132, 321} has size 1 + C(n, 2) (Simion-Schmidt)
    levels_132_321 = enumerate_av_by_active_sites(
        frozenset({(1, 3, 2), (3, 2, 1)}), max_n=max_n
    )
    expected_poly = [1 + math.comb(n, 2) for n in range(1, max_n + 1)]
    assert [len(levels_132_321[n]) for n in range(1, max_n + 1)] == expected_poly
    print("[PASS] Av_n({132, 321}) matches 1 + C(n, 2)")

    # Print formatted enumeration table for all 15 right-justified sets
    header = f"{'Pattern Set P':<28}" + "".join(f"{'n=' + str(n):>8}" for n in range(1, max_n + 1))
    print("\n" + header)
    print("-" * len(header))
    for P in rj_sets:
        levels = enumerate_av_by_active_sites(P, max_n=max_n)
        row = f"{fmt_set(P):<28}" + "".join(
            f"{len(levels[n]):>8}" for n in range(1, max_n + 1)
        )
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Screen and enumerate right-justified pattern sets in S_3 via active sites."
    )
    parser.add_argument(
        "--max-n",
        type=int,
        default=6,
        help="Maximum permutation length n to enumerate (default: 6).",
    )
    args = parser.parse_args()
    run_verification(max_n=args.max_n)
