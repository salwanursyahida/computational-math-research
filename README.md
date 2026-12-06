# Computational Mathematics Research Code Portfolio

**Author / Research Supervisor:** Salwa Nursyahida, M.Si.  
**Affiliation:** Department of Mathematics, UIN Sunan Gunung Djati Bandung, Indonesia  
**Contact:** salwanursyahida@uinsgd.ac.id

This repository collects clean, self-contained, and unit-tested Python 3 reference implementations accompanying my combinatorics, graph theory, and applied cryptography research (including manuscripts submitted to peer-reviewed journals and undergraduate research theses supervised at UIN Sunan Gunung Djati Bandung).

Each module implements exact mathematical algorithms together with an automated verification suite that checks closed-form theorems, symmetries, edge cases, and published test vectors from the corresponding papers.

## Modules Overview

| File | Mathematical Domain | Key Algorithms & Verified Results |
| :--- | :--- | :--- |
| `chain_pattern_avoidance_s3.py` | Enumerative Combinatorics | $O(n)$ single-pass avoidance checks for all 6 patterns in $S_3$; single-pass enumeration of $C_n(\tau_1:\tau_2)$ across all 36 pairs; verification of Corollary 3.7, Theorems 3.8–3.9 (inversion & RC symmetries), Proposition 3.10 counterexamples, and Theorem 3.11 sharp bound ($C_8(321:123)=28$, $C_9(321:123)=0$). |
| `right_justified_permutations_s3.py` | Enumerative Combinatorics | Exhaustive screening of all $2^6 - 1 = 63$ non-empty subsets $P \subseteq S_3$; active-site generating-tree enumeration; proof verification that exactly 15 subsets (all non-empty subsets of $\{132, 231, 312, 321\}$) are right-justified; Catalan and Simion–Schmidt benchmarks. |
| `partial_deck_degree_reconstruction.py` | Graph Theory & Reconstruction | Erdős–Gallai graphicality test; exact card-compatibility filtering for full-deck ($k=0$) and partial-deck ($k \ge 1$) degree sequence reconstruction; missing-card threshold analysis $k \le n / (10^4 d^3)$ specialized to trees ($k \le n / 80{,}000$). |
| `hybrid_involutory_hill_esrkgs_rsa.py` | Applied Algebraic Cryptography | Self-invertible $4 \times 4$ involutory Hill matrix construction over $\mathbb{Z}_{256}$ ($K^2 \equiv I_4 \pmod{256}$); Vigenère layer over $\mathbb{Z}_{256}$; 4-prime Enhanced Security RSA Key Generation Scheme (ESRKGS); exact reproduction of thesis test vectors and general lossless round-trip verification. |

## Requirements

- Python 3.9+
- Standard library only for the three combinatorics and graph theory modules
- `numpy` for `hybrid_involutory_hill_esrkgs_rsa.py`

## Running the Verification Suites

```bash
python3 chain_pattern_avoidance_s3.py --max-n 9
python3 right_justified_permutations_s3.py --max-n 6
python3 partial_deck_degree_reconstruction.py
python3 hybrid_involutory_hill_esrkgs_rsa.py
```

All four scripts exit with status `0` and print `[PASS]` for every theorem, symmetry, and benchmark assertion.

## Related Manuscripts

1. R. S. Wahidah, **S. Nursyahida**\*, and R. Ramdani (2026). *Chain Pattern Avoidance for Pairs of Patterns in $S_3$*. Preprint (prepared for *Palestine Journal of Mathematics*).
2. N. Cahyani and **S. Nursyahida** (2025/2026). *Right-Justified Pattern Sets and Active-Site Enumeration for $S_3$-Avoiding Permutations*. Supervised thesis & manuscript.
3. **S. Nursyahida** (2026). *Card-Compatible Candidate-Filtering Algorithm and Missing-Card Bound Analysis for Partial-Deck Degree Sequence Reconstruction*. Submitted to *Jurnal Matematika, Statistika dan Komputasi (JMSK)* (building on supervised thesis by L. V. Sari, 2026).
4. M. R. Aldifa and **S. Nursyahida** (2024). *Hybrid Vigenère–Hill Cipher and ESRKGS-RSA Cryptosystem Using Involutory Key Matrices*. Supervised thesis, UIN Sunan Gunung Djati Bandung.
