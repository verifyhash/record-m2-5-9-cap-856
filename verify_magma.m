// Standalone Magma verification for the complete 856-cap in PG(5, 9)
// and its associated [856, 850, 4]_9 linear code.
// Usage: magma verify_magma.m

P<X> := PolynomialRing(GF(3));
F<a> := ext<GF(3) | X^2 + X + 2>;

// Edel encoding: a_0 + a_1*a <-> a_0 + 3*a_1 in {0..8}
elem := [ F!0, F!1, F!2, a, 1 + a, 2 + a, 2*a, 1 + 2*a, 2 + 2*a ];

lines := Split(Read("caps/pg5_9_856.txt"), "\n");
mat_rows := [];
for L in lines do
    s := &cat Split(L, " \t\r");
    if #s eq 0 or s[1] eq "#" then continue; end if;
    Append(~mat_rows, [ elem[StringToInteger(s[j]) + 1] : j in [1..#s] ]);
    if #mat_rows eq 6 then break; end if;
end for;

assert #mat_rows eq 6;
n := #mat_rows[1];
assert n eq 856;

H := Matrix(F, 6, n, mat_rows);
assert Rank(H) eq 6;

C_dual := LinearCode(H);        // [856, 6, 698]_9 code spanned by rows of H
C := Dual(C_dual);              // [856, 850, 4]_9 code with parity-check matrix H

d := MinimumDistance(C);
assert d eq 4;

wd := WeightDistribution(C_dual);
assert wd[2][1] eq 698;         // minimum nonzero dual weight
assert wd[#wd][1] eq 844;       // maximum dual weight (s_min = 856 - 844 = 12)
assert wd[#wd][2] eq 312;       // 312 / 8 = 39 hyperplanes meeting the cap in 12 points

printf "[MAGMA PASS] Complete 856-cap in PG(5, 9) verified: [856, 850, %o]_9, w_min=%o, w_max=%o (s_min=%o).\n",
    d, wd[2][1], wd[#wd][1], n - wd[#wd][1];
quit;
