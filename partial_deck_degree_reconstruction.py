#!/usr/bin/env python3
"""
Card-Compatible Candidate-Filtering Algorithm and Missing-Card Bound Analysis
for Partial-Deck Degree Sequence Reconstruction
=============================================================================
Reference implementation and verification suite accompanying:
  - S. Nursyahida (2026), "Card-Compatible Candidate-Filtering Algorithm and
    Missing-Card Bound Analysis for Partial-Deck Degree Sequence Reconstruction"
    (Submitted to Jurnal Matematika, Statistika dan Komputasi, JMSK),
  - L. V. Sari & S. Nursyahida (2026), undergraduate thesis research supervised
    at Department of Mathematics, UIN Sunan Gunung Djati Bandung.

Mathematical Background
-----------------------
Given an unknown simple graph G = (V, E) on n vertices, its vertex-deleted deck
is the multiset of n cards {G - v_1, ..., G - v_n}. When only a partial deck of
(n - k) cards is observed (k missing cards), each card K_i is represented by its
sorted non-increasing degree sequence of length n - 1, with card edge count:
    e_i = (1 / 2) * sum(K_i).

This module implements:
  1. Erdős-Gallai graphicality test (`is_graphical`),
  2. Exact card-compatibility filter: checking whether an observed card K_i can
     be obtained from a candidate degree sequence D by deleting a vertex of
     degree d_i = m - e_i and decrementing d_i neighbor degrees by 1,
  3. Full-deck (k = 0) and partial-deck (k >= 1) degree sequence reconstruction
     (`reconstruct_degree_sequences`),
  4. Missing-card reconstructibility bound analysis:
         k <= n / (10^4 * d^3)
     including specialization to trees (d = 2(n - 1)/n < 2  =>  k <= n / 80,000).

Usage:
    python3 partial_deck_degree_reconstruction.py
"""

from __future__ import annotations

import itertools
import math
from typing import Dict, List, Sequence, Tuple

DegreeSeq = Tuple[int, ...]


# ---------------------------------------------------------------------------
# Core graph-theoretic utilities
# ---------------------------------------------------------------------------

def card_edge_count(card: Sequence[int]) -> int:
    """Return the number of edges e(G - v) of a vertex-deleted card."""
    total = sum(card)
    if total % 2 != 0:
        raise ValueError(f"Card degree sum must be even, got {total} for {card}")
    return total // 2


def is_graphical(sequence: Sequence[int]) -> bool:
    """
    Determine whether a finite sequence of integers is the degree sequence of a
    simple graph using the Erdős-Gallai theorem.
    """
    deg = sorted(sequence, reverse=True)
    n = len(deg)
    if n == 0:
        return True
    if deg[-1] < 0 or deg[0] >= n:
        return False
    if sum(deg) % 2 != 0:
        return False

    prefix_sum = 0
    for r in range(1, n + 1):
        prefix_sum += deg[r - 1]
        rhs = r * (r - 1) + sum(min(deg[j], r) for j in range(r, n))
        if prefix_sum > rhs:
            return False
    return True


def is_card_compatible(
    full_deg: Sequence[int], deleted_degree: int, card: Sequence[int]
) -> bool:
    """
    Check whether `card` (length n - 1) is degree-sequence compatible with
    deleting a vertex of degree `deleted_degree` from a graph with degree
    sequence `full_deg` (length n).

    Necessary and sufficient condition on sorted non-increasing sequences:
    after removing one occurrence of `deleted_degree` from `full_deg` to get A,
    `card` (sorted non-increasingly as B) is obtainable by decrementing
    `deleted_degree` distinct entries of A by 1 iff:
        0 <= A[j] - B[j] <= 1  for all j, and  sum_j (A[j] - B[j]) == deleted_degree.
    """
    remaining = sorted(full_deg, reverse=True)
    try:
        remaining.remove(deleted_degree)
    except ValueError:
        return False

    obs = sorted(card, reverse=True)
    if len(remaining) != len(obs):
        return False

    diffs = [a - b for a, b in zip(remaining, obs)]
    return all(d in (0, 1) for d in diffs) and sum(diffs) == deleted_degree


# ---------------------------------------------------------------------------
# Candidate-filtering reconstruction algorithm
# ---------------------------------------------------------------------------

def _nonincreasing_compositions(
    total: int, length: int, max_val: int
) -> List[Tuple[int, ...]]:
    """Generate all non-increasing tuples of `length` integers in [0, max_val] summing to `total`."""
    results: List[Tuple[int, ...]] = []

    def backtrack(rem_sum: int, rem_len: int, upper: int, prefix: List[int]) -> None:
        if rem_len == 0:
            if rem_sum == 0:
                results.append(tuple(prefix))
            return
        low = max(0, rem_sum - (rem_len - 1) * upper)
        high = min(upper, rem_sum)
        for val in range(high, low - 1, -1):
            prefix.append(val)
            backtrack(rem_sum - val, rem_len - 1, val, prefix)
            prefix.pop()

    backtrack(total, length, max_val, [])
    return results


def reconstruct_degree_sequences(
    cards: Sequence[Sequence[int]],
) -> List[DegreeSeq]:
    """
    Reconstruct all card-compatible graphical degree sequences of a simple graph
    on n vertices from a full or partial deck of (n - k) vertex-deleted cards.

    Each card is a sequence of (n - 1) vertex degrees of G - v_i.
    """
    if not cards:
        raise ValueError("At least one card is required.")

    n = len(cards[0]) + 1
    if any(len(c) != n - 1 for c in cards):
        raise ValueError("All cards must have length n - 1.")

    num_obs = len(cards)
    k = n - num_obs
    if k < 0:
        raise ValueError(f"Observed {num_obs} cards, exceeding n = {n}.")

    card_edges = [card_edge_count(c) for c in cards]

    # Full deck (k = 0, n >= 3): unique edge count via Kelly's Lemma
    if k == 0 and n >= 3:
        total_card_edges = sum(card_edges)
        if total_card_edges % (n - 2) != 0:
            return []
        m = total_card_edges // (n - 2)
        m_candidates = [m]
    else:
        min_m = max(card_edges)
        max_m = min(n * (n - 1) // 2, min(card_edges) + (n - 1))
        m_candidates = list(range(min_m, max_m + 1))

    valid_sequences: set[DegreeSeq] = set()

    for m in m_candidates:
        known_degrees = [m - e_i for e_i in card_edges]
        if any(d < 0 or d >= n for d in known_degrees):
            continue

        missing_deg_sum = 2 * m - sum(known_degrees)
        if missing_deg_sum < 0 or missing_deg_sum > k * (n - 1):
            continue

        for missing_degs in _nonincreasing_compositions(missing_deg_sum, k, n - 1):
            candidate = tuple(sorted(known_degrees + list(missing_degs), reverse=True))
            if not is_graphical(candidate):
                continue
            if all(
                is_card_compatible(candidate, d_i, card)
                for d_i, card in zip(known_degrees, cards)
            ):
                valid_sequences.add(candidate)

    return sorted(valid_sequences)


# ---------------------------------------------------------------------------
# Missing-card bound analysis
# ---------------------------------------------------------------------------

def max_missing_cards_bound(n: int, avg_degree: float) -> float:
    """
    Compute the asymptotic missing-card upper bound:
        k_max(n, d) = n / (10^4 * d^3)
    for degree sequence reconstructibility of graphs with average degree d.
    """
    if n <= 0 or avg_degree <= 0:
        raise ValueError("n and avg_degree must be positive.")
    return n / (10_000.0 * (avg_degree ** 3))


def tree_missing_card_bound(n: int) -> Tuple[float, float, int]:
    """
    Return (exact_avg_degree, exact_bound, floor_k_max) for a tree on n vertices,
    where m = n - 1, d = 2(n - 1)/n < 2, and asymptotic bound is n / 80,000.
    """
    if n < 2:
        raise ValueError("A tree requires n >= 2 vertices.")
    d_exact = 2.0 * (n - 1) / n
    bound_exact = max_missing_cards_bound(n, d_exact)
    bound_asymp = n / 80_000.0
    return d_exact, bound_asymp, math.floor(bound_exact)


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def deck_from_adjacency(adj: Dict[int, List[int]]) -> List[DegreeSeq]:
    """Build the full degree-sequence deck from an undirected adjacency dict."""
    vertices = sorted(adj.keys())
    deck: List[DegreeSeq] = []
    for v in vertices:
        degs = sorted(
            (sum(1 for u in adj[w] if u != v) for w in vertices if w != v),
            reverse=True,
        )
        deck.append(tuple(degs))
    return deck


def run_verification() -> None:
    print("Running Partial-Deck Degree Sequence Reconstruction verification...")

    # 1. Verify Erdős-Gallai graphicality checks
    assert is_graphical((2, 2, 1, 1)) is True      # P_4
    assert is_graphical((3, 2, 2, 1)) is True      # Paw graph
    assert is_graphical((3, 1, 0, 0)) is False     # Impossible
    assert is_graphical((3, 3, 3, 1)) is False     # Fails r=3 check
    print("[PASS] Erdős-Gallai graphicality test (positive & negative cases)")

    # 2. Verify thesis benchmark partial deck (n=4, k=1 missing card)
    # Observed cards: K1=(2,1,1), K2=(2,1,1), K3=(1,1,0)
    thesis_partial_deck = [
        (2, 1, 1),
        (2, 1, 1),
        (1, 1, 0),
    ]
    candidates = reconstruct_degree_sequences(thesis_partial_deck)
    assert candidates == [(2, 2, 1, 1), (3, 2, 2, 1)], f"Unexpected candidates: {candidates}"
    print(f"[PASS] Thesis benchmark deck (n=4, k=1) yields exact candidates: {candidates}")

    # 3. Verify full-deck exact reconstruction on P_4, C_5, and Petersen-like K_{3,3}
    p4_adj = {0: [1], 1: [0, 2], 2: [1, 3], 3: [2]}
    assert reconstruct_degree_sequences(deck_from_adjacency(p4_adj)) == [(2, 2, 1, 1)]

    c5_adj = {i: [(i - 1) % 5, (i + 1) % 5] for i in range(5)}
    assert reconstruct_degree_sequences(deck_from_adjacency(c5_adj)) == [(2, 2, 2, 2, 2)]

    k33_adj = {
        0: [3, 4, 5], 1: [3, 4, 5], 2: [3, 4, 5],
        3: [0, 1, 2], 4: [0, 1, 2], 5: [0, 1, 2],
    }
    full_k33 = deck_from_adjacency(k33_adj)
    assert reconstruct_degree_sequences(full_k33) == [(3, 3, 3, 3, 3, 3)]
    # Even with k=1 missing card, true sequence must remain in candidate set
    assert (3, 3, 3, 3, 3, 3) in reconstruct_degree_sequences(full_k33[:-1])
    print("[PASS] Full-deck and partial-deck reconstruction on P_4, C_5, and K_{3,3}")

    # 4. Verify missing-card bound for trees (k <= n / 80,000)
    print("\nMissing-card bound analysis for trees (d = 2(n-1)/n, k <= n / (10^4 d^3)):")
    print(f"{'n':>12} {'d_exact':>12} {'n/80000':>12} {'floor(k_max)':>14}")
    print("-" * 54)
    for n in (10_000, 80_000, 160_000, 1_000_000):
        d_ex, asymp, k_fl = tree_missing_card_bound(n)
        print(f"{n:>12,} {d_ex:>12.6f} {asymp:>12.2f} {k_fl:>14,}")
        if n == 80_000:
            assert k_fl == 1
        elif n == 160_000:
            assert k_fl == 2
    print("[PASS] Tree missing-card threshold verified (n=80,000 -> k_max=1)")


if __name__ == "__main__":
    run_verification()
