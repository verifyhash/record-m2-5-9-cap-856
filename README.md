# Complete 856-Cap in $\mathrm{PG}(5, 9)$: New Lower Bounds for $m_2(5, 9)$, $m_2(8, 9)$, $m_2(11, 9)$, and $C_5(9)$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25147405.svg)](https://doi.org/10.5281/zenodo.25147405)

This repository presents an explicit, independently verifiable **complete 856-cap** in the five-dimensional projective space $\mathrm{PG}(5, 9)$ over $\mathbb{F}_9$, establishing new lower bounds for the maximum cap size $m_2(N, 9)$ in three dimensions of Yves Edel's benchmark table (last updated November 26, 2026) together with an explicit affine **844-cap** in $\mathrm{AG}(5, 9)$ and a linear **$[856, 850, 4]_9$** error-correcting code.

## Summary of New Lower Bounds

All values below are computed directly from [`caps/index.json`](caps/index.json) and verified by [`verify_cap_pg5_9.py`](verify_cap_pg5_9.py).

| Geometry / Object | New Lower Bound | Previous Best Published | Gain | Source of Previous Best |
|---|---:|---:|---:|---|
| $m_2(5, 9)$ in $\mathrm{PG}(5, 9)$ | **856** | 840 | **+16** | Edel & Bierbrauer (1999), Theorem 14; Edel live table (Nov. 26, 2026) |
| $C_5(9)$ in $\mathrm{AG}(5, 9)$ (slice $x_5 \ne 0$) | **844** | 830 | **+14** | Hyperplane deletion from the Edel–Bierbrauer 840-cap ($w_{\max} = 830$) |
| $m_2(8, 9)$ in $\mathrm{PG}(8, 9)$ (Theorem 8) | **69,220** | 68,070 | **+1,150** | Edel & Bierbrauer (1999), Theorem 8 ($830 \cdot 82 + 10 = 68{,}070$); Edel live table |
| $m_2(11, 9)$ in $\mathrm{PG}(11, 9)$ (Theorem 8) | **5,674,224** | 5,580,100 | **+94,124** | Edel & Bierbrauer (1999), Theorem 8 ($830 \cdot 6723 + 10 = 5{,}580{,}100$); Edel live table |

## Finite Field & Matrix Representation

- **Finite field:** $\mathbb{F}_9 = \mathbb{F}_3[X]/(X^2 + X + 2)$, matching Yves Edel's table convention. Each field element $a_0 + a_1 X$ ($a_0, a_1 \in \{0, 1, 2\}$) is encoded as the digit $a_0 + 3 a_1 \in \{0, \dots, 8\}$.
- **Projective cap ([`caps/pg5_9_856.txt`](caps/pg5_9_856.txt)):** A $6 \times 856$ matrix $H$ over $\mathbb{F}_9$ whose columns are 856 distinct projective points of $\mathrm{PG}(5, 9)$ ($|\mathrm{PG}(5, 9)| = 66,430$), scaled so each column's last nonzero coordinate equals $1$.
- **Affine cap ([`caps/ag5_9_844.txt`](caps/ag5_9_844.txt)):** The coordinate hyperplane $H_\infty : x_5 = 0$ meets the 856-cap in exactly 12 points (the first 12 columns of $H$). The remaining 844 columns satisfy $x_5 = 1$ and form an explicit 844-cap in $\mathrm{AG}(5, 9) = \mathbb{F}_9^5$.

## Algebraic & Geometric Properties

1. **No three collinear & completeness:** Across all $\binom{856}{2} = 365{,}940$ pairs of points in $K$, no third point of $K$ lies on any secant line. Every one of the $65,574$ points in $\mathrm{PG}(5, 9) \setminus K$ lies on at least **2** secants of $K$, so $K$ is a **complete cap** in $\mathrm{PG}(5, 9)$.
2. **Associated linear code & orthogonal array:** The matrix $H$ has full rank **6** over $\mathbb{F}_9$ and is the parity-check matrix of a linear code $C = [856, 850, 4]_9$ (equivalently, a linear orthogonal array $\mathrm{OA}(9^{850}, 856, 9, 3)$ of strength $3$). The minimum distance satisfies $d(C) \ge 4$ by the cap property and $d(C) \le 4$ by the Hamming sphere-packing bound ($1 + 856 \cdot 8 + \binom{856}{2} \cdot 8^2 = 23,427,009 > 9^6 = 531,441$), hence $d(C) = 4$ exactly.
3. **Hyperplane intersection spectrum (dual code $C^\perp = [856, 6, 698]_9$):**
   The row space $C^\perp$ of $H$ has **81** distinct nonzero weights ranging from $w_{\min} = 698$ to $w_{\max} = 844$ (corresponding to hyperplane intersections of size $s \in [12, 158]$):
   - Lowest nonzero weights: $A'_{698} = 32$, $A'_{700} = 64$, $A'_{701} = 80$, $A'_{702} = 112$
   - Highest weights: $A'_{841} = 64$, $A'_{842} = 264$, $A'_{843} = 144$, $A'_{844} = 312$
   - Exactly $312 / 8 = 39$ projective hyperplanes meet $K$ in the minimum size $s_{\min} = 12$ (including $x_5 = 0$). The full exact weight distribution is stored in [`caps/index.json`](caps/index.json).
4. **Recursive corollaries (Edel & Bierbrauer 1999, Theorem 8):**
   Theorem 8 of Edel & Bierbrauer (1999) states that an $n$-cap in $\mathrm{PG}(k, q)$ possessing a hyperplane meeting it in $n - w$ points, combined with an $m$-cap in $\mathrm{PG}(l, q)$, yields a $(w m + n - w)$-cap in $\mathrm{PG}(k + l, q)$. Taking our 856-cap in $\mathrm{PG}(5, 9)$ with $w = 844$ and $n - w = 12$:
   - With an elliptic quadric ovoid ($82$-cap in $\mathrm{PG}(3, 9)$): $844 \times 82 + 12 = \mathbf{69{,}220}$ in $\mathrm{PG}(8, 9)$ (improving on $68{,}070$ by $+1{,}150$).
   - With the Edel–Bierbrauer $6{,}723$-cap in $\mathrm{PG}(6, 9)$: $844 \times 6{,}723 + 12 = \mathbf{5{,}674{,}224}$ in $\mathrm{PG}(11, 9)$ (improving on $5{,}580{,}100$ by $+94{,}124$).

## Independent Verification

Run the standalone zero-dependency Python 3 verifier (no third-party packages required):

```bash
python3 verify_cap_pg5_9.py
```

The verifier independently constructs $\mathbb{F}_9$, checks all field axioms, verifies full rank $6$, exhaustively checks all $365{,}940$ point pairs for collinearity and completeness over all $66{,}430$ points of $\mathrm{PG}(5, 9)$, independently verifies the affine $844$-cap in $\mathrm{AG}(5, 9)$, checks the Theorem 8 arithmetic, and executes a fail-closed mutation control (replacing the last column with a collinear point and asserting rejection).

An independent Magma verification script [`verify_magma.m`](verify_magma.m) is also included:

```bash
magma verify_magma.m
```

## References

1. Y. Edel and J. Bierbrauer, *Recursive constructions for large caps*, Bulletin of the Belgian Mathematical Society – Simon Stevin **6** (1999), 249–258.
2. Y. Edel and J. Bierbrauer, *Large caps in small spaces*, Designs, Codes and Cryptography **23** (2001), 197–212.
3. Y. Edel, *Tables of lower bounds on $m_2(k, q)$*, `https://www.yvesedel.de/Matritzen/CAPs/CAPMatIndex.html` (last changed November 26, 2026).

## License

MIT License (see [`LICENSE`](LICENSE)).
