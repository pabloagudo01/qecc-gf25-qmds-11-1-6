# GAP verification script for the new record [[11,1,6]]_5.
# Field F = GF(25) with w chosen so that w^2 = 2 (irreducible f(x)=x^2-2 over GF(5)); then w^5 = -w.
# Hermitian conjugation: x -> x^5; labels 0..24 denote a0 + a1*w with v = a0 + 5*a1.

F := GF(25);;
z := PrimitiveRoot(F);;
w := First(Filtered([z^3, z^9, z^15, z^21], t -> t^2 = 2*One(F)), t -> true);;
if w^2 <> 2*One(F) then Error("no square root of 2 found"); fi;

G := [
  [1 + w, 1 + w, 4 + 2*w, 4 + 2*w, 1 + 2*w, 1 + 2*w, 1 + 4*w, 1 + 4*w, 2 + 4*w, 2 + 4*w, 1 + 2*w],
  [2 + w, 2 + w, 2 + 2*w, 2 + 2*w, 1 + 4*w, 1 + 4*w, 1 + 4*w, 1 + 4*w, 4, 4, 3 + 3*w],
  [4 + 2*w, 4 + 2*w, 3 + 2*w, 3 + 2*w, 2*w, 2*w, 2*w, 2*w, 1, 1, 2 + 4*w],
  [3 + w, 2 + 4*w, 2 + 4*w, 3 + w, 4, 1, 2 + 4*w, 3 + w, 1 + 3*w, 4 + 2*w, 0],
  [w, 4*w, 4 + 4*w, 1 + w, 3 + 2*w, 2 + 3*w, 4 + w, 1 + 4*w, w, 4*w, 0]
];;
D := [
  [4 + 3*w, 1 + 2*w, 3 + w, 2 + 4*w, 4, 1, 0, 0, 0, 0, 0],
  [4 + 4*w, 1 + 2*w, 4, 4 + 4*w, 4 + w, 0, 1, 0, 0, 0, 0],
  [4 + w, 1, 2*w, 3 + 2*w, 4 + w, 0, 0, 1, 0, 0, 0],
  [2 + w, 3, 2*w, 2 + 3*w, 2*w, 0, 0, 0, 1, 0, 0],
  [1 + 2*w, 4 + 4*w, 3 + 2*w, 4 + 3*w, 2*w, 0, 0, 0, 0, 1, 0],
  [4 + 2*w, 3, 2 + 3*w, 4*w, 1, 0, 0, 0, 0, 0, 1]
];;

Dag := M -> TransposedMat(List(M, row -> List(row, x -> x^5)));;
if Rank(G) <> 5 then Error("rank G != 5"); fi;
if Rank(D) <> 6 then Error("rank D != 6"); fi;
if G * Dag(G) <> List([1..5], i -> List([1..5], j -> Zero(F))) then Error("G G^dagger != 0"); fi;
if D * Dag(G) <> List([1..6], i -> List([1..5], j -> Zero(F))) then Error("D G^dagger != 0"); fi;
Print("PASS [[11,1,6]]_5: rank G=5, rank D=6, G G^dagger=0, D G^dagger=0\n");
