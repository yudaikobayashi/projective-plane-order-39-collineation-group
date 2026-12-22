# Code

`checks39.py` (Python 3, standard library only) repeats the arithmetic of the paper. It does not prove anything by itself; every step is also done by hand in the paper.

- [1] Theorem 1.1: for each prime p, the candidate fixed structures of a collineation of order p, the number m = (v − f)/p of non-trivial orbits, and whether the Hermitian parity condition (Lemma 2.4 of the order-15 paper) excludes the type. 39 is not a norm from Q(ζ_p) to its real subfield when 3 or 13 has even order modulo p.
- [2] Theorem 1.2: the sign form that excludes a Sylow 2-subgroup of order 16.
- [3] Lemma 6.3 and Lemma 6.4: the sign forms of the dihedral groups used in the proof of Theorem 1.4, and the odd number m = 41 in Lemma 6.2.
- [4] Section 5: divisibility and orbit counts (orders of elements, Z₇², Z₅², elementary abelian 3-groups, the count for |T| = 13³).
- [5] Section 7: the list of q for PSL(2, q).

The Hilbert symbols are computed from the standard formulas, with a self-test of the product formula; two positive definite diagonal forms are compared by dimension, discriminant and Hasse invariants (Hasse–Minkowski).

`idle.py` runs a script at Idle priority (Windows; no effect elsewhere). `run.sh` writes `out/checks39.out` and compares it with `expected/checks39.out`. Running time: well under a second.

Source licence: MIT (`LICENSE` in this directory).
