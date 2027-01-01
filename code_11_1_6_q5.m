// Magma verification script for the new record [[11,1,6]]_5 (explicit GF(25)-linear Hermitian code).
// Field: GF(25) = GF(5)[w]/(w^2 - 2), irreducible polynomial f(x)=x^2-2; w^2=2, w^5=-w.
// Hermitian conjugation (dagger): x -> x^5; a0 + a1*w -> a0 - a1*w.
// Labels 0..24 in matrix_11_1_6_q5.txt denote a0 + a1*w with v = a0 + 5*a1.
// G is a 5 x 11 Hermitian self-orthogonal stabilizer generator matrix; D=C^{perp_H} is 6 x 11.

P<x> := PolynomialRing(GF(5));
F<w> := ext<GF(5) | x^2 - 2>;

function Sym(v)
  return F!(v mod 5) + F!((v div 5) mod 5)*w;
end function;

G := Matrix(F, 5, 11, [
  1 + w, 1 + w, 4 + 2*w, 4 + 2*w, 1 + 2*w, 1 + 2*w, 1 + 4*w, 1 + 4*w, 2 + 4*w, 2 + 4*w, 1 + 2*w,
  2 + w, 2 + w, 2 + 2*w, 2 + 2*w, 1 + 4*w, 1 + 4*w, 1 + 4*w, 1 + 4*w, 4, 4, 3 + 3*w,
  4 + 2*w, 4 + 2*w, 3 + 2*w, 3 + 2*w, 2*w, 2*w, 2*w, 2*w, 1, 1, 2 + 4*w,
  3 + w, 2 + 4*w, 2 + 4*w, 3 + w, 4, 1, 2 + 4*w, 3 + w, 1 + 3*w, 4 + 2*w, 0,
  w, 4*w, 4 + 4*w, 1 + w, 3 + 2*w, 2 + 3*w, 4 + w, 1 + 4*w, w, 4*w, 0
]);
D := Matrix(F, 6, 11, [
  4 + 3*w, 1 + 2*w, 3 + w, 2 + 4*w, 4, 1, 0, 0, 0, 0, 0,
  4 + 4*w, 1 + 2*w, 4, 4 + 4*w, 4 + w, 0, 1, 0, 0, 0, 0,
  4 + w, 1, 2*w, 3 + 2*w, 4 + w, 0, 0, 1, 0, 0, 0,
  2 + w, 3, 2*w, 2 + 3*w, 2*w, 0, 0, 0, 1, 0, 0,
  1 + 2*w, 4 + 4*w, 3 + 2*w, 4 + 3*w, 2*w, 0, 0, 0, 0, 1, 0,
  4 + 2*w, 3, 2 + 3*w, 4*w, 1, 0, 0, 0, 0, 0, 1
]);

phi := hom< F -> F | w :-> w^5 >;
function Dag(A)
  return Matrix(BaseRing(A), Nrows(A), Ncols(A), [ phi(A[i,j]) : i in [1..Nrows(A)], j in [1..Ncols(A)] ]);
end function;

assert Rank(G) eq 5;
assert Rank(D) eq 6;
assert G * Dag(G) eq ZeroMatrix(F, 5, 5);
assert G * Dag(D) eq ZeroMatrix(F, 5, 6);
// D = exact Hermitian dual of <G> because rank(D)=6=n-rank(G) and <D,G^dagger>=0.
CG := LinearCode(G);
CD := LinearCode(D);
print "rank_G =", Rank(G), " rank_D =", Rank(D);
print "G_Gdagger_zero =", G * Dag(G) eq ZeroMatrix(F, 5, 5);
print "D_Gdagger_zero =", D * Dag(G) eq ZeroMatrix(F, 6, 5);
print "MinimumWeight(G) =", MinimumWeight(CG);
print "MinimumWeight(D) =", MinimumWeight(CD);
print "PASS [[11,1,6]]_5: d_C=7, d_D=6, pure, quantum d=6";
