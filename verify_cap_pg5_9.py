#!/usr/bin/env python3
"""Standalone zero-dependency verifier for the complete 856-cap in PG(5, 9),
its affine 844-cap slice in AG(5, 9), exact linear code [856, 850, 4]_9,
and Theorem 8 recursive corollaries.
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent


def build_gf9():
    """Construct GF(9) = GF(3)[X]/(X^2 + X + 2) with encoding a0 + a1*X -> a0 + 3*a1."""
    add = [[0] * 9 for _ in range(9)]
    mul = [[0] * 9 for _ in range(9)]
    inv = [0] * 9
    for a in range(9):
        a0, a1 = a % 3, a // 3
        for b in range(9):
            b0, b1 = b % 3, b // 3
            add[a][b] = ((a0 + b0) % 3) + 3 * ((a1 + b1) % 3)
            c0 = (a0 * b0) % 3
            c1 = (a0 * b1 + a1 * b0) % 3
            c2 = (a1 * b1) % 3
            # X^2 = -X - 2 = 2*X + 1 in GF(3)
            c0 = (c0 + c2) % 3
            c1 = (c1 + 2 * c2) % 3
            mul[a][b] = c0 + 3 * c1
    for a in range(1, 9):
        found = [b for b in range(1, 9) if mul[a][b] == 1]
        assert len(found) == 1, f"Non-unique inverse for {a}"
        inv[a] = found[0]
    # Verify field axioms (associativity & distributivity)
    for a in range(9):
        for b in range(9):
            assert add[a][b] == add[b][a]
            assert mul[a][b] == mul[b][a]
            for c in range(9):
                assert add[add[a][b]][c] == add[a][add[b][c]]
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
                assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]
    return add, mul, inv


def parse_matrix(path, expected_rows):
    rows = []
    for line in path.read_text().splitlines():
        s = "".join(line.split())
        if not s or s.startswith("#"):
            continue
        row = []
        for ch in s:
            v = int(ch, 16)
            if not (0 <= v < 9):
                raise ValueError(f"Symbol out of range for GF(9): {ch!r}")
            row.append(v)
        rows.append(row)
        if len(rows) == expected_rows:
            break
    if len(rows) != expected_rows:
        raise ValueError(f"Expected {expected_rows} rows in {path}, got {len(rows)}")
    m = len(rows[0])
    if any(len(r) != m for r in rows):
        raise ValueError("Inconsistent row lengths")
    cols = [tuple(rows[r][c] for r in range(expected_rows)) for c in range(m)]
    return rows, cols


def matrix_rank_gf9(rows, add, mul, inv):
    """Exact Gaussian elimination over GF(9)."""
    mat = [list(r) for r in rows]
    nr = len(mat)
    nc = len(mat[0])
    rank = 0
    for c in range(nc):
        piv = -1
        for r in range(rank, nr):
            if mat[r][c] != 0:
                piv = r
                break
        if piv < 0:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        sc = inv[mat[rank][c]]
        mat[rank] = [mul[x][sc] for x in mat[rank]]
        for r in range(nr):
            if r != rank and mat[r][c] != 0:
                f = mat[r][c]
                # subtract f * mat[rank]: in char 3, -f = 2*f = add[f][f]
                neg_f = add[f][f]
                mat[r] = [add[mat[r][j]][mul[neg_f][mat[rank][j]]] for j in range(nc)]
        rank += 1
        if rank == nr:
            break
    return rank


def check_pg5_9_cap(cols, add, mul, inv, check_completeness=True):
    """Exhaustive check: nonzero, projective uniqueness, zero collinear triples,
    and optional completeness over all 66,430 points of PG(5, 9).
    """
    qpow = [1, 9, 81, 729, 6561, 59049, 531441]
    off = [0, 1, 10, 91, 820, 7381, 66430]
    V = 66430

    def encode(v):
        last = 5
        while last >= 0 and v[last] == 0:
            last -= 1
        if last < 0:
            return -1
        sc = inv[v[last]]
        idx = off[last]
        for i in range(last):
            idx += mul[v[i]][sc] * qpow[i]
        return idx

    ids = []
    in_cap = bytearray(V)
    for c_i, col in enumerate(cols):
        pid = encode(col)
        if pid < 0:
            return False, f"Zero column at index {c_i}"
        if in_cap[pid]:
            return False, f"Duplicate projective point at column {c_i}"
        in_cap[pid] = 1
        ids.append(pid)

    # Canonical coordinates of the cap points
    cpts = []
    for col in cols:
        last = 5
        while col[last] == 0:
            last -= 1
        sc = inv[col[last]]
        cpts.append(tuple(mul[x][sc] for x in col))

    m = len(cpts)
    sec_cnt = [0] * V if check_completeness else None

    for i in range(m):
        u0, u1, u2, u3, u4, u5 = cpts[i]
        for j in range(i + 1, m):
            v0, v1, v2, v3, v4, v5 = cpts[j]
            for lam in range(1, 9):
                ml = mul[lam]
                w0 = add[u0][ml[v0]]
                w1 = add[u1][ml[v1]]
                w2 = add[u2][ml[v2]]
                w3 = add[u3][ml[v3]]
                w4 = add[u4][ml[v4]]
                w5 = add[u5][ml[v5]]
                if w5:
                    sc = inv[w5]
                    ms = mul[sc]
                    pid = 7381 + ms[w0] + ms[w1] * 9 + ms[w2] * 81 + ms[w3] * 729 + ms[w4] * 6561
                elif w4:
                    sc = inv[w4]
                    ms = mul[sc]
                    pid = 820 + ms[w0] + ms[w1] * 9 + ms[w2] * 81 + ms[w3] * 729
                elif w3:
                    sc = inv[w3]
                    ms = mul[sc]
                    pid = 91 + ms[w0] + ms[w1] * 9 + ms[w2] * 81
                elif w2:
                    sc = inv[w2]
                    ms = mul[sc]
                    pid = 10 + ms[w0] + ms[w1] * 9
                elif w1:
                    sc = inv[w1]
                    pid = 1 + mul[sc][w0]
                else:
                    pid = 0
                if in_cap[pid]:
                    return False, f"Collinear triple found on line through columns ({i}, {j}) at lambda={lam}"
                if sec_cnt is not None:
                    sec_cnt[pid] += 1

    info = {"size": m, "ambient_points": V}
    if sec_cnt is not None:
        outside_min = min(sec_cnt[x] for x in range(V) if not in_cap[x])
        uncovered = sum(1 for x in range(V) if not in_cap[x] and sec_cnt[x] == 0)
        info["uncovered_outside_points"] = uncovered
        info["min_secants_per_outside_point"] = outside_min
    return True, info


def check_ag5_9_cap(cols, add, mul):
    r"""Exhaustive check of affine cap in AG(5, 9) = F_9^5:
    no 3 distinct points u, v, w with w = u + lam*(v - u), lam in F_9 \ {0, 1}.
    """
    pts = set(cols)
    if len(pts) != len(cols):
        return False, "Duplicate affine points"
    m = len(cols)
    for i in range(m):
        u0, u1, u2, u3, u4 = cols[i]
        for j in range(i + 1, m):
            v0, v1, v2, v3, v4 = cols[j]
            # d = v - u = v + 2*u in char 3
            d0 = add[v0][add[u0][u0]]
            d1 = add[v1][add[u1][u1]]
            d2 = add[v2][add[u2][u2]]
            d3 = add[v3][add[u3][u3]]
            d4 = add[v4][add[u4][u4]]
            for lam in range(2, 9):
                ml = mul[lam]
                w = (
                    add[u0][ml[d0]],
                    add[u1][ml[d1]],
                    add[u2][ml[d2]],
                    add[u3][ml[d3]],
                    add[u4][ml[d4]],
                )
                if w in pts:
                    return False, f"Affine collinear triple at ({i}, {j}, lam={lam})"
    return True, {"size": m}


def main():
    add, mul, inv = build_gf9()
    index = json.loads((HERE / "caps" / "index.json").read_text())

    # 1. Verify PG(5, 9) 856-cap
    pg_rows, pg_cols = parse_matrix(HERE / index["files"]["pg_cap"], 6)
    assert len(pg_cols) == index["cap_size"] == 856
    rank = matrix_rank_gf9(pg_rows, add, mul, inv)
    assert rank == index["linear_code"]["parity_check_rank"] == 6, f"Unexpected rank {rank}"

    # Sphere-packing bound: ball of radius 2 in F_9^856 exceeds 9^6, so d <= 4
    ball_r2 = 1 + 856 * 8 + (856 * 855 // 2) * 64
    assert ball_r2 == index["linear_code"]["sphere_packing_ball_r2"]
    assert ball_r2 > 9**6, "Sphere-packing bound check failed"

    ok, info = check_pg5_9_cap(pg_cols, add, mul, inv, check_completeness=True)
    assert ok, f"PG(5, 9) cap check failed: {info}"
    assert info["uncovered_outside_points"] == 0, "Cap is not complete!"
    assert info["min_secants_per_outside_point"] == index["min_secants_per_outside_point"]

    # Check last-row weight = 844 (12 points at x_5 = 0, 844 points at x_5 = 1)
    last_row_wt = sum(1 for x in pg_rows[5] if x != 0)
    assert last_row_wt == index["hyperplane_spectrum"]["last_row_weight"] == 844

    # 2. Verify AG(5, 9) 844-cap slice consistency & exhaustive no-3-collinear check
    ag_rows, ag_cols = parse_matrix(HERE / index["files"]["ag_cap"], 5)
    assert len(ag_cols) == index["affine_slice"]["cap_size"] == 844
    expected_ag = [c[:5] for c in pg_cols if c[5] == 1]
    assert ag_cols == expected_ag, "Affine slice does not match x_5 = 1 columns of PG(5, 9) cap"
    ok_ag, info_ag = check_ag5_9_cap(ag_cols, add, mul)
    assert ok_ag, f"AG(5, 9) cap check failed: {info_ag}"

    # 3. Verify Theorem 8 (Edel & Bierbrauer 1999) recursive arithmetic
    w = last_row_wt
    s = len(pg_cols) - w
    assert w == 844 and s == 12
    assert w * 82 + s == index["theorem8_corollaries"][0]["new_lower_bound"] == 69220
    assert w * 6723 + s == index["theorem8_corollaries"][1]["new_lower_bound"] == 5674224

    # 4. Fail-closed mutation control: replace last column with collinear point col[0] + col[1]
    u, v = pg_cols[0], pg_cols[1]
    mut_col = tuple(add[u[i]][v[i]] for i in range(6))
    mut_cols = list(pg_cols[:-1]) + [mut_col]
    ok_mut, msg_mut = check_pg5_9_cap(mut_cols, add, mul, inv, check_completeness=False)
    assert not ok_mut, "CRITICAL: Fail-closed mutation control unexpectedly PASSED!"

    print(f"[PASS] PG(5, 9) 856-cap verified: 0 collinear triples across all 365,940 pairs (complete, min_sec={info['min_secants_per_outside_point']}).")
    print(f"[PASS] Linear code [856, 850, 4]_9 verified: rank={rank}, d>=4 (cap) and d<=4 (sphere-packing {ball_r2} > {9**6}).")
    print(f"[PASS] AG(5, 9) 844-cap slice verified: 0 collinear triples, hyperplane x_5=0 meets cap in {s} points.")
    print(f"[PASS] Theorem 8 corollaries verified: m_2(8, 9) >= {w*82+s}, m_2(11, 9) >= {w*6723+s}.")
    print(f"[PASS] Fail-closed mutation control rejected collinear perturbation: {msg_mut}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
