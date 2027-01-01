# A Pure QMDS Stabilizer Code `[[11,1,6]]_5` over GF(25)

**Repository:** <https://github.com/pabloagudo01/qecc-gf25-qmds-11-1-6>

This release contains an explicit GF(25)-linear Hermitian self-orthogonal
quantum stabilizer code:

- **`[[11,1,6]]_5`** — pure quantum MDS code over GF(25) = GF(5)[w]/(w² − 2).

It is a direct improvement over the live `codetables.de` lower bound recorded
on **2026-12-30T17:27:02Z**: the cell `[[11,1]]_5` had lower bound **5** and
upper bound **6** (cell last modified **2014-10-16**). The explicit code below
proves `d = 6`, closing the cell at **LB 6 = UB 6**. The quantum Singleton bound
for `[[11,1]]_5` is 6, so this is the exact optimum.

## Results

The stabilizer generator matrix `G` is `5 × 11` over GF(25), with
`w² = 2`, `w^5 = −w = 4w mod 5`, and Hermitian conjugation `x ↦ x^5`.
The integer labels `0..24` denote `a0 + a1 w` with `v = a0 + 5 a1`.
Dagger means transpose followed by conjugation.

| Code | `G` shape | `G G^dagger` | `rank_GF25(G)` | `rank_GF25(D)` | `rank_F5(H)` | `d(C)` | `d(D)` | `d_quantum` | `A_6(D)` | `dim(C*C)` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `[[11,1,6]]_5` | `5 × 11` | `0_{5×5}` | 5 | 6 | 10 | 7 | 6 | 6 | 11088 | 11 |

Here `D = C^{⊥_H}` is the Hermitian dual, and
`H = [H_X | H_Z]` is the direct GF(5) symplectic lift of `G` to `10 × 22`.
Because `d(D) = 6 < d(C) = 7`, the quantum code is **pure**, with quantum
distance `min(d(D), d(C)) = 6`.

## Improved cell

The live cell was fetched by read-only HTTP GET from
`https://www.codetables.de/QECC.php?q=25&n=11&k=1` at
**2026-12-30T17:27:02Z**.

| Cell | Live lower bound | Live upper bound | Certified `d` | Cell last modified | Effect |
|---|---:|---:|---:|---|---|
| `[[11,1]]_5` | 5 | 6 | **6** | 2014-10-16 | **LB 5 → 6; closes at UB = 6** |

### Propagation check

The nearest-neighbor propagation cone was checked live: all **22 neighboring
cells** were fetched at **2026-12-30T17:29:40Z**. No neighboring cell receives
a strict lower-bound improvement beyond its existing live bound. In particular:

| Neighbor cell | Live LB / UB | Implied bound | Effect |
|---|---:|---:|---|
| `[[11,0]]` | 6 / 6 | 6 | no change |
| `[[12,1]]` | 6 / 6 | 6 | no change |
| `[[13,1]]` | 7 / 7 | ≥ 6 | no change |
| `[[14,1]]` | 7 / 7 | ≥ 6 | no change |
| `[[10,2]]` | 5 / 5 | 5 | no change |
| `[[9,3]]` | 4 / 4 | 4 | no change |
| `[[12,0]]` | 6 / 7 | 6 | remains open (6 / 7) |

Thus `[[11,1,6]]_5` gives exactly one new cell closure and no additional
propagated improvement.

## Exact verification

The code was verified independently in three complementary ways:

1. **C++20 full Brouwer–Zimmermann enumeration** (no early abort):
   `d(D) = 6` with 294,048 words enumerated, `d(C) = 7` with 155,880 words
   enumerated, quantum distance 6, pure, with a weight-6 dual witness outside
   the stabilizer `C`. See `logs/cpp20_verify_cand1.log`.
2. **Pure Python over GF(25)** (`verify_standalone.py`, standard library only):
   - txt/Magma/GAP round-trip matches the numeric matrix payload byte for byte;
   - `rank(G) = 5`, `G G^dagger = 0_{5×5}`, `rank(D) = 6`, and `D` is the exact
     Hermitian dual of `C`;
   - all `C(11,6) = 462` six-column subsets of `D` have rank 6, proving
     `d(D) >= 6`;
   - all `C(11,5) = 462` five-column subsets of `G` have rank 5, proving
     `d(C) >= 7`;
   - exact weight enumerator coefficient `A_6(D) = 462 · 24 = 11088`;
   - an explicit weight-6 logical witness lies in `D` and outside `C`.
3. **Direct GF(5) symplectic check** of `H = [H_X | H_Z]` (`10 × 22`):
   - each GF(25) row `g = a + w b` expands to the two GF(5) rows `(a|b)` and `(2b|a)`;
   - `rank_F5(H) = 10`;
   - `H_X H_Z^T − H_Z H_X^T = 0 mod 5` (all 100 entries zero);
   - exhaustive syndrome sweeps over all **264** nonzero weight-1 Paulis and all
     **31,680** weight-2 Paulis find no nonzero zero-syndrome error;
   - the weight-6 logical witness has zero syndrome and is nontrivial.

Two negative controls are included in `verify_standalone.py`:

- changing one entry of `G` breaks Hermitian self-orthogonality (9 nonzero
  Gram entries, control detected);
- flipping one entry of `H_X` produces 16 nonzero entries in
  `H_X H_Z^T − H_Z H_X^T` (control detected).

## Non-GRS and equivalence classes

The Schur square of the classical `[11,5]_25` code has
`dim_GF25(C*C) = 11`, filling the ambient space. For a `[11,5]` MDS code the
GRS value is `2k − 1 = 9`, so this code is **not GRS**.

The search emitted 20 candidates, all with `dim(C*C) = 11` and all non-GRS.
Complete projective-frame testing in `PG(4,25)` partitions them into **4
monomial-equivalence classes** with representatives **1, 2, 3, and 20**.
Representative 1 is the primary code packaged here (`matrix_11_1_6_q5.txt`,
`code_11_1_6_q5.m`, `code_11_1_6_q5.g`). The other three representatives are
in `non_equivalent_classes/`; all four satisfy rank 5, Hermitian
self-orthogonality, `d(D) = 6`, `d(C) = 7`, `A_6(D) = 11088`, and
`dim(C*C) = 11`, and all 6 pairs are verified monomial non-equivalent.

## One-command verification

From this directory:

```bash
python3 verify_standalone.py
```

Requirements: Python 3, standard library only, no third-party packages and no
network access. The script checks the round-trip files, GF(25) algebra and
distance certificates, weight-6 witness, symplectic commutator and full
weight-1/2 syndrome sweeps, both negative controls, Schur dimension, all four
non-equivalent representatives, and pairwise monomial non-equivalence.

Expected result: `ALL CHECKS PASSED` in a few seconds. The clean local run is
saved in `logs/verify_standalone.log`.

## Magma and GAP scripts

`code_11_1_6_q5.m` and `code_11_1_6_q5.g` are self-contained Magma and GAP
scripts for representative 1. The `magma` and `gap` executables were **not
installed** in the preparation environment, so these scripts were not executed
locally. They were validated by exact round-trip parsing in
`verify_standalone.py`: every matrix entry is parsed from its symbolic
`a0 + a1*w` form and compared against the numeric payload of
`matrix_11_1_6_q5.txt`, byte for byte for `G`, with `D` matching between the
two scripts. All execution logs in `logs/` are from the C++20 and Python
verifiers that were actually run.

## Contents

- `README.md` — this file.
- `LICENSE` — MIT License (Pablo Agudo Moreno, 2026).
- `matrix_11_1_6_q5.txt` — primary `5 × 11` GF(25) stabilizer matrix `G` and field convention.
- `symplectic_11_1_6_q5_gf5.txt` — direct `10 × 22` GF(5) symplectic matrix `[H_X | H_Z]`.
- `code_11_1_6_q5.m` — Magma script for representative 1.
- `code_11_1_6_q5.g` — GAP script for representative 1.
- `verify_standalone.py` — zero-dependency standalone Python verifier.
- `non_equivalent_classes/` — clean matrices for representatives 2, 3, and 20, plus the verification table.
- `logs/verify_standalone.log` — clean local run of `verify_standalone.py`.
- `logs/cpp20_verify_cand1.log` — clean summary of the C++20 full-BZ verification for candidate 1.
- `SHA256SUMS` — SHA-256 checksums for all release files except `SHA256SUMS` itself.

## Citation and provenance

The live comparison bounds were taken from `codetables.de` on 2026-12-30.
The public repository for this release is
<https://github.com/pabloagudo01/qecc-gf25-qmds-11-1-6>.

Pablo Agudo Moreno
