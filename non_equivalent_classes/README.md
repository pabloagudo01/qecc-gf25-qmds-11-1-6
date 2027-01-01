# Non-equivalent representatives

This directory contains clean GF(25) generator matrices for the other three
monomial-equivalence class representatives (`cand2`, `cand3`, `cand20`) of the
20 candidates found by the `q=5, n=11, b=1` bordered quasi-cyclic search. The
primary representative (`cand1`) is `../matrix_11_1_6_q5.txt`.

All four representatives are Hermitian self-orthogonal `[11,5]_25` codes with
Hermitian dual distance `d(D)=6`, primal distance `d(C)=7`, and Schur-square
dimension `dim(C*C)=11` (so they are non-GRS; the GRS value is `2k-1=9`).
The exact classification of all 20 emitted candidates by complete
projective-frame testing in `PG(4,25)` is:

| Class representative | Candidates in class | Count |
|---:|---|---:|
| 1 | 1, 5, 8, 10, 16, 19 | 6 |
| 2 | 2, 4, 7, 12, 13, 15, 17 | 7 |
| 3 | 3, 6, 9, 11, 14, 18 | 6 |
| 20 | 20 | 1 |

The four representative matrices are pairwise non-equivalent under monomial
equivalence, as checked by the complete projective-frame test in
`../verify_standalone.py` (6/6 pairs verified distinct).

## Representative verification table

| Rep. | Matrix file | `rank_GF25(G)` | `G G^dagger = 0` | `rank_GF25(D)` | `d(D)` | `d(C)` | `A_6(D)` | `dim(C*C)` | Non-GRS |
|---:|---|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `../matrix_11_1_6_q5.txt` | 5 | yes | 6 | 6 | 7 | 11088 | 11 | yes |
| 2 | `matrix_11_1_6_q5_cand2.txt` | 5 | yes | 6 | 6 | 7 | 11088 | 11 | yes |
| 3 | `matrix_11_1_6_q5_cand3.txt` | 5 | yes | 6 | 6 | 7 | 11088 | 11 | yes |
| 20 | `matrix_11_1_6_q5_cand20.txt` | 5 | yes | 6 | 6 | 7 | 11088 | 11 | yes |

Run `python3 ../verify_standalone.py` from the release root to recheck all
four representatives and the pairwise non-equivalence assertions.
