#!/usr/bin/env python3
"""Standalone, dependency-free verification for the [[11,1,6]]_5 release.

Verifies the primary representative (cand1) and the three non-equivalent
representatives (cand2, cand3, cand20) using only the Python standard library.

Checks performed:
  * exact txt <-> Magma/GAP round-trip for G and D;
  * GF(25)=GF(5)[w]/(w^2-2) arithmetic, rank, Hermitian self-orthogonality,
    exact Hermitian dual D, and exact distance lower bounds over GF(25) via
    the zero-set column-rank criterion over all 462 supports;
  * A_6(D)=11088;
  * explicit weight-6 logical witness outside the stabilizer;
  * direct GF(5) symplectic check of the 10x22 matrix H=[H_X|H_Z], including
    full weight-1 and weight-2 Pauli syndrome sweeps and two negative controls;
  * Schur-square dimension dim(C*C)=11 (non-GRS);
  * all four representatives plus pairwise monomial non-equivalence.
"""
import itertools
import os
import re
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))

# ------------------------- GF(25) arithmetic -------------------------
# Label v = a0 + 5*a1 denotes a0 + a1*w, w^2 = 2 over GF(5).
def add(a, b):
    return ((a % 5 + b % 5) % 5) + 5 * ((a // 5 + b // 5) % 5)

def neg(a):
    return (-(a % 5) % 5) + 5 * (-(a // 5) % 5)

def mul(a, b):
    a0, a1 = a % 5, a // 5
    b0, b1 = b % 5, b // 5
    return (a0 * b0 + 2 * a1 * b1) % 5 + 5 * ((a0 * b1 + a1 * b0) % 5)

def conj(a):
    return (a % 5) + 5 * (-(a // 5) % 5)

INV = [0] * 25
for _a in range(1, 25):
    for _b in range(1, 25):
        if mul(_a, _b) == 1:
            INV[_a] = _b
            break
MUL = [[mul(a, b) for b in range(25)] for a in range(25)]
ADD = [[add(a, b) for b in range(25)] for a in range(25)]
NEG = [neg(a) for a in range(25)]

def rref(M, ncols):
    A = [row[:] for row in M]
    rows = len(A)
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, rows):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        Mr = MUL[INV[A[r][c]]]
        A[r] = [Mr[x] for x in A[r]]
        Ar = A[r]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                Mf = MUL[A[i][c]]
                Ai = A[i]
                A[i] = [ADD[Ai[j]][NEG[Mf[Ar[j]]]] for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == rows:
            break
    return A, piv, r

def rank(M):
    if not M:
        return 0
    return rref(M, len(M[0]))[2]

def nullspace(M, ncols):
    """Right nullspace basis of M over GF(25), vectors of length ncols."""
    A, piv, _ = rref(M, ncols)
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, p in enumerate(piv):
            v[p] = NEG[A[i][f]]
        out.append(v)
    return out

def matmul(A, B):
    m, p, n = len(A), len(B), len(B[0])
    C = [[0] * n for _ in range(m)]
    for i in range(m):
        for k in range(p):
            if A[i][k]:
                Mk = MUL[A[i][k]]
                for j in range(n):
                    C[i][j] = ADD[C[i][j]][Mk[B[k][j]]]
    return C

def transpose(M):
    return [list(row) for row in zip(*M)]

def in_span(M, v):
    return rank(M + [v]) == rank(M)

def hermdot(a, b):
    s = 0
    for x, y in zip(a, b):
        s = ADD[s][MUL[x][conj(y)]]
    return s

def gram_hermitian_entries(M):
    nz = 0
    for i in range(len(M)):
        for j in range(len(M)):
            if hermdot(M[i], M[j]) != 0:
                nz += 1
    return nz

def zero_set_rank_all(M, zero_count, k):
    """Number of subsets of zero_count columns with rank k, and failures."""
    ncols = len(M[0])
    total = 0
    bad = 0
    for Z in itertools.combinations(range(ncols), zero_count):
        sub = [[M[i][j] for j in Z] for i in range(k)]
        if rank(sub) == k:
            total += 1
        else:
            bad += 1
    return total, bad

def weight_count_A6(D):
    """Exact A_6(D) for the [11,6] GF(25) code D, by 6-support enumeration."""
    k, n = len(D), len(D[0])
    total = 0
    supports = 0
    for T in itertools.combinations(range(n), 6):
        S = [j for j in range(n) if j not in T]
        B = [[D[i][j] for i in range(k)] for j in S]  # 5 x 6
        ns = nullspace(B, k)
        if len(ns) != 1:
            raise AssertionError("unexpected nullity on a 6-support complement")
        u = ns[0]
        word = []
        for j in range(n):
            s = 0
            for i in range(k):
                s = ADD[s][MUL[u[i]][D[i][j]]]
            word.append(s)
        if any(word[j] == 0 for j in T) or any(word[j] != 0 for j in S):
            raise AssertionError("weight-6 support check failed")
        total += 24  # q_field - 1 = 25 - 1 nonzero scalar multiples
        supports += 1
    return total, supports

def schur_dim(G):
    p2 = []
    for a in range(len(G)):
        for b in range(a, len(G)):
            p2.append([MUL[x][y] for x, y in zip(G[a], G[b])])
    return rank(p2)

def symplectic_H(G):
    HX, HZ = [], []
    for g in G:
        a = [x % 5 for x in g]
        b = [x // 5 for x in g]
        HX.append(a)
        HZ.append(b)
        HX.append([(2 * x) % 5 for x in b])
        HZ.append(a)
    return HX, HZ

def rank_mod5(M):
    A = [row[:] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    for c in range(cols):
        p = None
        for i in range(r, rows):
            if A[i][c] % 5:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % 5, 3, 5)
        A[r] = [(x * inv) % 5 for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] % 5:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 5 for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r

def matmul_mod5(A, B):
    m, p, n = len(A), len(B), len(B[0])
    C = [[0] * n for _ in range(m)]
    for i in range(m):
        for k in range(p):
            if A[i][k]:
                for j in range(n):
                    C[i][j] = (C[i][j] + A[i][k] * B[k][j]) % 5
    return C

# ------------------------- file parsing -------------------------
def numeric_payload_bytes(path):
    lines = [ln.rstrip("\n") for ln in open(path, encoding="utf-8")
             if ln.strip() and not ln.lstrip().startswith("#")]
    return ("\n".join(lines) + "\n").encode("utf-8")

def parse_matrix_txt(path):
    raw = numeric_payload_bytes(path).decode("utf-8").split()
    q, n, k, d = map(int, raw[:4])
    vals = list(map(int, raw[4:]))
    if (q, n, k, d) != (25, 11, 5, 6) or len(vals) != k * n:
        raise ValueError("unexpected matrix header or payload length")
    return [vals[i * n:(i + 1) * n] for i in range(k)]

def parse_expr(s):
    s = s.strip()
    if s in ("0", ""):
        return 0
    a0, a1 = 0, 0
    for term in s.split("+"):
        t = term.strip()
        if "w" in t:
            coef = t.replace("w", "").replace("*", "").strip()
            a1 = 1 if coef == "" else int(coef)
        else:
            a0 = int(t)
    return (a0 % 5) + 5 * (a1 % 5)

def parse_magma(path):
    s = open(path, encoding="utf-8").read()
    mg = re.search(r"G\s*:=\s*Matrix\(F,\s*5,\s*11,\s*\[(.*?)\]\);", s, re.S)
    md = re.search(r"D\s*:=\s*Matrix\(F,\s*6,\s*11,\s*\[(.*?)\]\);", s, re.S)
    if not mg or not md:
        raise ValueError("Magma G/D block not found")
    def mat(body, rows):
        entries = [parse_expr(x) for x in body.split(",") if x.strip() != ""]
        if len(entries) != rows * 11:
            raise ValueError("Magma matrix size mismatch")
        return [entries[i * 11:(i + 1) * 11] for i in range(rows)]
    return mat(mg.group(1), 5), mat(md.group(1), 6)

def parse_gap(path):
    s = open(path, encoding="utf-8").read()
    def block(name, rows):
        m = re.search(rf"{name}\s*:=\s*\[", s)
        if not m:
            raise ValueError(f"GAP {name} block not found")
        start = m.end() - 1
        depth = 0
        end = None
        for j in range(start, len(s)):
            if s[j] == "[":
                depth += 1
            elif s[j] == "]":
                depth -= 1
                if depth == 0:
                    end = j
                    break
        if end is None:
            raise ValueError(f"unbalanced GAP {name} block")
        flat = re.sub(r"[\[\]]", ",", s[start + 1:end])
        entries = [parse_expr(x) for x in flat.split(",") if x.strip() != ""]
        if len(entries) != rows * 11:
            raise ValueError("GAP matrix size mismatch")
        return [entries[i * 11:(i + 1) * 11] for i in range(rows)]
    return block("G", 5), block("D", 6)

def parse_symplectic(path):
    lines = [ln.strip() for ln in open(path, encoding="utf-8")
             if ln.strip() and not ln.lstrip().startswith("#")]
    if lines[0] != "5 22 10":
        raise ValueError("unexpected symplectic header")
    vals = [[int(x) for x in ln.split()] for ln in lines[1:]]
    if len(vals) != 20 or any(len(r) != 11 for r in vals):
        raise ValueError("unexpected symplectic dimensions")
    return vals[:10], vals[10:]

# ------------------------- monomial equivalence -------------------------
def col_list(G):
    return [[G[i][j] for i in range(len(G))] for j in range(len(G[0]))]

def inv5(M):
    A = [[M[j][i] for j in range(5)] + [1 if i == j else 0 for j in range(5)]
         for i in range(5)]
    for c in range(5):
        p = None
        for i in range(c, 5):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        iv = INV[A[c][c]]
        A[c] = [MUL[iv][x] for x in A[c]]
        for i in range(5):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [ADD[A[i][j]][NEG[MUL[f][A[c][j]]]] for j in range(10)]
    return [row[5:] for row in A]

def dot5(r, c):
    s = 0
    for a, b in zip(r, c):
        s = ADD[s][MUL[a][b]]
    return s

def norm_with_unit(v, u):
    w = [MUL[v[r]][INV[u[r]]] for r in range(5)]
    iv = INV[w[0]]
    return tuple(MUL[iv][x] for x in w)

def frame_signature(G, frame=(0, 1, 2, 3, 4, 5)):
    C = col_list(G)
    b = list(frame[:5])
    u = frame[5]
    R = inv5([C[j] for j in b])
    uv = [dot5(r, C[u]) for r in R]
    rem = [j for j in range(11) if j not in frame]
    sig = [norm_with_unit([dot5(r, C[j]) for r in R], uv) for j in rem]
    return tuple(sorted(sig))

def monomial_equivalent(sigA, B):
    """Complete projective-frame test for [11,5] GF(25) MDS codes."""
    C = col_list(B)
    S = set(sigA)
    target = sigA
    perms = list(itertools.permutations(range(5)))
    for comb in itertools.combinations(range(11), 5):
        rest = [j for j in range(11) if j not in comb]
        R = inv5([C[j] for j in comb])
        if R is None:
            continue
        raw = {j: [dot5(r, C[j]) for r in R] for j in rest}
        for u in rest:
            uv = raw[u]
            others = [j for j in rest if j != u]
            q = raw[others[0]]
            for p in perms:
                qp = tuple(q[i] for i in p)
                up = tuple(uv[i] for i in p)
                if norm_with_unit(qp, up) not in S:
                    continue
                sig = []
                for j in others:
                    rp = tuple(raw[j][i] for i in p)
                    nn = norm_with_unit(rp, up)
                    if nn not in S:
                        break
                    sig.append(nn)
                else:
                    if tuple(sorted(sig)) == target:
                        return True
    return False

# ------------------------- analysis -------------------------
def analyze_G(G, D_claimed=None, full_symplectic=False, check_a6=True):
    k, n = len(G), len(G[0])
    res = {}
    res["rank_G"] = rank(G)
    res["G_Gdag_zero_entries"] = gram_hermitian_entries(G)
    Gconj = [[conj(x) for x in row] for row in G]
    N = nullspace(Gconj, n)
    res["rank_D"] = len(N)
    res["D"] = N
    if D_claimed is not None:
        res["D_matches_claim"] = (rank(N + D_claimed) == len(N) == len(D_claimed)
                                  and rank(D_claimed) == len(D_claimed))
    res["D_equals_dual"] = (res["rank_D"] == len(N))
    res["dD_subsets_full"], res["dD_bad"] = zero_set_rank_all(N, 6, 6)
    res["dC_subsets_full"], res["dC_bad"] = zero_set_rank_all(G, 5, 5)
    res["dim_CC"] = schur_dim(G)
    if check_a6:
        res["A6_D"], res["A6_supports"] = weight_count_A6(N)
    if full_symplectic:
        HX, HZ = symplectic_H(G)
        H = [HX[i] + HZ[i] for i in range(10)]
        res["rank_F5_H"] = rank_mod5(H)
        P = matmul_mod5(HX, transpose(HZ))
        Q = matmul_mod5(HZ, transpose(HX))
        comm = [[(P[i][j] - Q[i][j]) % 5 for j in range(10)] for i in range(10)]
        res["comm_nnz"] = sum(1 for row in comm for x in row if x)
        res["HX"], res["HZ"] = HX, HZ
    return res

def main():
    t0 = time.time()
    print("[[11,1,6]]_5 standalone verification (pure Python stdlib)")
    print("Field: GF(25)=GF(5)[w]/(w^2-2); labels v=a0+5*a1 denote a0+a1*w")
    ok = True

    # 0. Field sanity
    if not (MUL[5][5] == 2 and all(conj(x) == x for x in (0, 1, 2, 3, 4))):
        raise AssertionError("field checks failed")
    for x in range(25):
        # Frobenius x^5 computed by repeated squaring
        r, e, a = 1, 5, x
        while e:
            if e & 1:
                r = MUL[r][a]
            a = MUL[a][a]
            e >>= 1
        if r != conj(x):
            raise AssertionError("Frobenius conjugation check failed")
    print("field: w^2=2, w^5=4w=-w, conjugation x^5 OK")

    # 1. Primary round-trip and GF(25) algebra
    txt_path = os.path.join(ROOT, "matrix_11_1_6_q5.txt")
    m_path = os.path.join(ROOT, "code_11_1_6_q5.m")
    g_path = os.path.join(ROOT, "code_11_1_6_q5.g")
    txt_bytes = numeric_payload_bytes(txt_path)
    G_txt = parse_matrix_txt(txt_path)
    G_m, D_m = parse_magma(m_path)
    G_g, D_g = parse_gap(g_path)
    def serialize(G, header="25 11 5 6"):
        return (header + "\n" + "\n".join(" ".join(map(str, r)) for r in G) + "\n").encode()
    rt = {
        "magma_G_equals_txt": G_m == G_txt,
        "gap_G_equals_txt": G_g == G_txt,
        "magma_D_equals_gap_D": D_m == D_g,
        "magma_serialization_bytes_equal": serialize(G_m) == txt_bytes,
        "gap_serialization_bytes_equal": serialize(G_g) == txt_bytes,
    }
    assert all(rt.values()), rt
    print("roundtrip: txt == Magma G == GAP G; Magma D == GAP D; byte-identical G payload OK")

    main_analysis = analyze_G(G_txt, D_claimed=D_m, full_symplectic=True, check_a6=True)
    assert main_analysis["rank_G"] == 5
    assert main_analysis["G_Gdag_zero_entries"] == 0
    assert main_analysis["rank_D"] == 6 and main_analysis["D_matches_claim"]
    assert main_analysis["dD_bad"] == 0 and main_analysis["dD_subsets_full"] == 462
    assert main_analysis["dC_bad"] == 0 and main_analysis["dC_subsets_full"] == 462
    assert main_analysis["A6_D"] == 11088 and main_analysis["A6_supports"] == 462
    assert main_analysis["dim_CC"] == 11
    print("GF25: rank(G)=5, G*G^dagger=0, rank(D)=6, D=exact Hermitian dual OK")
    print("distance: all 462 six-column subsets of D have rank 6 -> d(D)>=6; "
          "all 462 five-column subsets of G have rank 5 -> d(C)>=7")
    print("A6(D): 11088 (=462 supports * 24 nonzero GF(25) scalars) OK")

    # 2. Explicit logical witness weight 6
    witness = [0, 0, 0, 0, 0, 3, 6, 12, 24, 11, 1]
    wt = sum(1 for x in witness if x != 0)
    assert wt == 6
    assert in_span(main_analysis["D"], witness)
    assert not in_span(G_txt, witness)
    print(f"logical witness: weight={wt}, in D, outside stabilizer C OK")

    # 3. Symplectic check and syndrome sweeps
    HX, HZ = main_analysis["HX"], main_analysis["HZ"]
    HXf, HZf = parse_symplectic(os.path.join(ROOT, "symplectic_11_1_6_q5_gf5.txt"))
    assert HX == HXf and HZ == HZf
    assert main_analysis["rank_F5_H"] == 10
    assert main_analysis["comm_nnz"] == 0
    def syn(x, z):
        return [(sum(HX[i][j] * z[j] for j in range(11))
                 - sum(HZ[i][j] * x[j] for j in range(11))) % 5 for i in range(10)]
    contrib = {}
    for j in range(11):
        lst = []
        for a in range(5):
            for b in range(5):
                if a == 0 and b == 0:
                    continue
                s = tuple((HX[i][j] * b - HZ[i][j] * a) % 5 for i in range(10))
                lst.append((a, b, s))
        contrib[j] = lst
    wt1_checked = 0
    wt1_zero = 0
    for j in range(11):
        for a, b, s in contrib[j]:
            wt1_checked += 1
            if all(t == 0 for t in s):
                wt1_zero += 1
    wt2_checked = 0
    wt2_zero = 0
    for j1, j2 in itertools.combinations(range(11), 2):
        for a1, b1, s1 in contrib[j1]:
            for a2, b2, s2 in contrib[j2]:
                wt2_checked += 1
                if all((s1[t] + s2[t]) % 5 == 0 for t in range(10)):
                    wt2_zero += 1
    assert (wt1_checked, wt1_zero) == (264, 0)
    assert (wt2_checked, wt2_zero) == (31680, 0)
    xw = [v % 5 for v in witness]
    zw = [v // 5 for v in witness]
    wsyn = syn(xw, zw)
    assert all(v == 0 for v in wsyn)
    print("symplectic: H shape 10x22, rank_F5(H)=10, H_X H_Z^T - H_Z H_X^T = 0 mod 5 OK")
    print("syndrome sweep: weight-1 264/264 nonzero syndrome; weight-2 31680/31680 nonzero syndrome")
    print("logical witness: zero symplectic syndrome OK")

    # 4. Two negative controls
    Gbad = [row[:] for row in G_txt]
    Gbad[0][0] = ADD[Gbad[0][0]][1]
    broken_gram = gram_hermitian_entries(Gbad)
    assert broken_gram > 0
    HXbad = [row[:] for row in HX]
    HXbad[0][0] = (HXbad[0][0] + 1) % 5
    Pbad = matmul_mod5(HXbad, transpose(HZ))
    Qbad = matmul_mod5(HZ, transpose(HXbad))
    broken_comm = sum(1 for i in range(10) for j in range(10)
                      if (Pbad[i][j] - Qbad[i][j]) % 5 != 0)
    assert broken_comm == 16
    print(f"negative controls: broken G orthogonality yields {broken_gram} nonzero Gram entries; "
          f"flipped H_X[0][0] yields {broken_comm} nonzero commutator entries OK")

    # 5. Schur square
    print("Schur: dim_GF25(C*C)=11 (GRS reference 2k-1=9; non-GRS) OK")

    # 6. Four representatives and pairwise monomial non-equivalence
    reps = {1: G_txt}
    for c in (2, 3, 20):
        reps[c] = parse_matrix_txt(
            os.path.join(ROOT, "non_equivalent_classes",
                         f"matrix_11_1_6_q5_cand{c}.txt"))
    classes = {
        1: [1, 5, 8, 10, 16, 19],
        2: [2, 4, 7, 12, 13, 15, 17],
        3: [3, 6, 9, 11, 14, 18],
        20: [20],
    }
    print("non-equivalent representatives (class members):")
    analyses = {}
    for rep in (1, 2, 3, 20):
        Gi = reps[rep]
        ai = analyze_G(Gi, check_a6=True)
        analyses[rep] = ai
        assert ai["rank_G"] == 5
        assert ai["G_Gdag_zero_entries"] == 0
        assert ai["rank_D"] == 6
        assert ai["dD_bad"] == 0 and ai["dC_bad"] == 0
        assert ai["A6_D"] == 11088
        assert ai["dim_CC"] == 11
        print(f"  rep {rep:2d}: rank_G=5, G*G^dag=0, rank_D=6, d_D=6, d_C=7, "
              f"A6(D)=11088, dim(C*C)=11, class={classes[rep]}")
    sigs = {rep: frame_signature(reps[rep]) for rep in (1, 2, 3, 20)}
    pair_count = 0
    for a, b in itertools.combinations((1, 2, 3, 20), 2):
        eq = monomial_equivalent(sigs[a], reps[b])
        assert not eq, f"representatives {a} and {b} unexpectedly equivalent"
        pair_count += 1
    print(f"pairwise monomial non-equivalence: {pair_count}/6 pairs verified distinct "
          "(complete projective-frame test)")

    elapsed = time.time() - t0
    print(f"ALL CHECKS PASSED in {elapsed:.2f} s")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
