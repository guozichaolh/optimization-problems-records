"""Standalone zero-float pure-stdlib Verifier V1 (fractions.Fraction) for C_89h."""
import itertools
import json
import sys
from fractions import Fraction


def parse_frac(s):
    if not isinstance(s, str) or "/" not in s:
        raise ValueError("Invalid fraction string")
    parts = s.split("/")
    if len(parts) != 2:
        raise ValueError("Invalid fraction format")
    num = int(parts[0])
    den = int(parts[1])
    if den <= 0:
        raise ValueError("Non-positive denominator")
    return Fraction(num, den)


def enumerate_n6_graphs():
    edges = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    m_edges = len(edges)
    seen = {}
    graphs = []
    for mask in range(1 << m_edges):
        deg = [0, 0, 0, 0, 0, 0]
        for idx, (i, j) in enumerate(edges):
            if (mask >> idx) & 1:
                deg[i] += 1
                deg[j] += 1
        buckets = {}
        for v in range(6):
            buckets.setdefault(deg[v], []).append(v)
        groups = [buckets[d] for d in sorted(buckets)]
        adj = [[0] * 6 for _ in range(6)]
        for idx, (i, j) in enumerate(edges):
            if (mask >> idx) & 1:
                adj[i][j] = 1
                adj[j][i] = 1
        best = 1 << m_edges
        for prod in itertools.product(*(itertools.permutations(g) for g in groups)):
            perm = [v for tup in prod for v in tup]
            cm = 0
            for idx, (i, j) in enumerate(edges):
                if adj[perm[i]][perm[j]]:
                    cm |= 1 << idx
            if cm < best:
                best = cm
        if best not in seen:
            seen[best] = len(graphs)
            graphs.append(best)
    if len(graphs) != 156:
        raise RuntimeError("Expected 156 unlabeled 6-vertex graphs")
    adj_list = []
    for gmask in graphs:
        adj = [[0] * 6 for _ in range(6)]
        for idx, (i, j) in enumerate(edges):
            if (gmask >> idx) & 1:
                adj[i][j] = 1
                adj[j][i] = 1
        adj_list.append(adj)
    return adj_list


def count_cliques_v1(adj_list):
    r_frac = {}
    b_frac = {}
    for k in range(2, 7):
        combs = list(itertools.combinations(range(6), k))
        tot = len(combs)
        rc = []
        bc = []
        for adj in adj_list:
            cr = 0
            cb = 0
            for comb in combs:
                all_r = True
                all_b = True
                for a in range(k):
                    for b in range(a + 1, k):
                        if adj[comb[a]][comb[b]] == 1:
                            all_b = False
                        else:
                            all_r = False
                if all_r:
                    cr += 1
                if all_b:
                    cb += 1
            rc.append(Fraction(cr, tot))
            bc.append(Fraction(cb, tot))
        r_frac[k] = rc
        b_frac[k] = bc
    return r_frac, b_frac


def build_flag_tables_v1(adj_list, type_specs):
    by_s = {}
    for spec in type_specs:
        by_s.setdefault(spec["s"], []).append(spec)
    tables = {}
    verts = list(range(6))
    for s, specs in by_s.items():
        if s not in (0, 2, 4):
            raise ValueError("Unsupported flag type size s")
        m = (6 + s) // 2
        edges_m = [(i, j) for i in range(m) for j in range(i + 1, m)]
        edges_s = [(i, j) for i in range(s) for j in range(i + 1, s)]
        s_eidx = {e: idx for idx, e in enumerate(edges_s)}
        m_eidx = {e: idx for idx, e in enumerate(edges_m)}
        u_perms = [list(range(s)) + list(p) for p in itertools.permutations(range(s, m))]
        canon_lut = {}

        def canon_m(mask):
            if mask in canon_lut:
                return canon_lut[mask]
            best = mask
            for perm in u_perms[1:]:
                cm = 0
                for idx, (i, j) in enumerate(edges_m):
                    a, b = perm[i], perm[j]
                    if a > b:
                        a, b = b, a
                    if (mask >> m_eidx[(a, b)]) & 1:
                        cm |= 1 << idx
                if cm < best:
                    best = cm
            canon_lut[mask] = best
            return best

        t_fmap = {}
        t_mat = {}
        for spec in specs:
            tm = int(spec["type_mask"])
            free_e = [idx for idx, (i, j) in enumerate(edges_m) if j >= s]
            fixed = 0
            for idx, (i, j) in enumerate(edges_m):
                if j < s and ((tm >> s_eidx[(i, j)]) & 1):
                    fixed |= 1 << idx
            fmap = {}
            for fbits in range(1 << len(free_e)):
                mk = fixed
                for bit_i, epos in enumerate(free_e):
                    if (fbits >> bit_i) & 1:
                        mk |= 1 << epos
                cf = canon_m(mk)
                if cf not in fmap:
                    fmap[cf] = len(fmap)
            nf = len(fmap)
            if nf != int(spec["nf"]):
                raise ValueError("Flag count mismatch")
            t_fmap[tm] = fmap
            t_mat[tm] = [[[0] * nf for _ in range(nf)] for _ in range(156)]

        rem_k = m - s
        choices = []
        for lbl in itertools.permutations(verts, s):
            lset = set(lbl)
            rem = [v for v in verts if v not in lset]
            for s1 in itertools.combinations(rem, rem_k):
                s1set = set(s1)
                s2 = tuple(v for v in rem if v not in s1set)
                choices.append((lbl, s1, s2))
        denom = len(choices)
        for spec in specs:
            if denom != int(spec["denom"]):
                raise ValueError("Flag choice denominator mismatch")

        for gi, adj in enumerate(adj_list):
            for lbl, s1, s2 in choices:
                tm = 0
                for idx, (i, j) in enumerate(edges_s):
                    if adj[lbl[i]][lbl[j]]:
                        tm |= 1 << idx
                if tm not in t_mat:
                    continue
                v1 = lbl + s1
                m1 = 0
                for idx, (i, j) in enumerate(edges_m):
                    if adj[v1[i]][v1[j]]:
                        m1 |= 1 << idx
                v2 = lbl + s2
                m2 = 0
                for idx, (i, j) in enumerate(edges_m):
                    if adj[v2[i]][v2[j]]:
                        m2 |= 1 << idx
                fmap = t_fmap[tm]
                t_mat[tm][gi][fmap[canon_m(m1)]][fmap[canon_m(m2)]] += 1

        for spec in specs:
            tm = int(spec["type_mask"])
            tables[spec["name"]] = (int(spec["nf"]), denom, t_mat[tm])
    return tables


def check_flag_certs_v1(flag_certs, r_frac, b_frac, tables):
    proved = {}
    for cert in flag_certs:
        k = int(cert["k"])
        l = int(cert["l"])
        if not (2 <= k <= 6 and 2 <= l <= 6):
            raise ValueError("Flag cert (k, l) out of range")
        gamma = parse_frac(cert["gamma"])
        lb = parse_frac(cert["lb"])
        if gamma <= 0 or lb < 0:
            raise ValueError("Invalid gamma or lb in flag cert")
        w_denom = int(cert["w_denom"])
        if w_denom <= 0:
            raise ValueError("Invalid w_denom")
        sos = [Fraction(0)] * 156
        for term in cert["terms"]:
            tname = term["type"]
            if tname not in tables:
                raise ValueError("Unknown flag type")
            nf, denom, mat_list = tables[tname]
            w = int(term["w"])
            if w <= 0:
                raise ValueError("Non-positive SOS weight")
            vec = [int(x) for x in term["v"]]
            if len(vec) != nf:
                raise ValueError("SOS vector length mismatch")
            nz = [(idx, val) for idx, val in enumerate(vec) if val != 0]
            d_tot = w_denom * denom
            for gi in range(156):
                mg = mat_list[gi]
                qsum = 0
                for i, vi in nz:
                    row = mg[i]
                    acc = 0
                    for j, vj in nz:
                        acc += row[j] * vj
                    qsum += vi * acc
                if qsum != 0:
                    sos[gi] += Fraction(w * qsum, d_tot)
        for gi in range(156):
            val = r_frac[k][gi] + gamma * b_frac[l][gi] - sos[gi]
            if val < lb:
                raise ValueError(f"Flag cert ({k},{l}) failed at graph {gi}")
        proved.setdefault((k, l), []).append((gamma, lb))
    for key in proved:
        proved[key].sort(key=lambda x: x[0])
    return proved


def mm_val_v1(l, gamma, p):
    prod = Fraction(1)
    for j in range(1, l):
        prod *= Fraction(1) - Fraction(j) * p
    return p + gamma * prod


def mm_der_v1(l, gamma, p):
    right_end = Fraction(1, l - 1)
    if p == right_end:
        prod = Fraction(l - 1)
        for j in range(1, l - 1):
            prod *= Fraction(1) - Fraction(j) * p
        return Fraction(1) - gamma * prod
    prod = Fraction(1)
    s = Fraction(0)
    for j in range(1, l):
        fac = Fraction(1) - Fraction(j) * p
        prod *= fac
        s += Fraction(j) / fac
    return Fraction(1) - gamma * prod * s


def check_moon_moser_v1(mm_certs, proved):
    for cert in mm_certs:
        k = int(cert["k"])
        l = int(cert["l"])
        if k != 2 or l < 3:
            raise ValueError("Invalid Moon-Moser (k, l)")
        gamma = parse_frac(cert["gamma"])
        lb = parse_frac(cert["lb"])
        p_l = parse_frac(cert["p_L"])
        p_r = parse_frac(cert["p_R"])
        right_end = Fraction(1, l - 1)
        if gamma <= 0 or lb < 0:
            raise ValueError("Invalid gamma or lb in Moon-Moser cert")
        if not (Fraction(0) <= p_l <= p_r <= right_end):
            raise ValueError("Moon-Moser interval out of bounds")
        if p_l == Fraction(0) and p_r == Fraction(0):
            if mm_der_v1(l, gamma, Fraction(0)) < 0:
                raise ValueError("Moon-Moser left boundary derivative negative")
            if mm_val_v1(l, gamma, Fraction(0)) < lb:
                raise ValueError("Moon-Moser left boundary bound fails")
        elif p_l == right_end and p_r == right_end:
            if mm_der_v1(l, gamma, right_end) > 0:
                raise ValueError("Moon-Moser right boundary derivative positive")
            if right_end < lb:
                raise ValueError("Moon-Moser right boundary bound fails")
        else:
            dl = mm_der_v1(l, gamma, p_l)
            dr = mm_der_v1(l, gamma, p_r)
            if dl > 0 or dr < 0:
                raise ValueError("Moon-Moser derivative bracket invalid")
            b1 = mm_val_v1(l, gamma, p_l) + dl * (p_r - p_l)
            b2 = mm_val_v1(l, gamma, p_r) + dr * (p_l - p_r)
            if max(b1, b2) < lb:
                raise ValueError("Moon-Moser convexity bound fails")
        proved.setdefault((2, l), []).append((gamma, lb))
    for l in range(3, 12):
        if (2, l) in proved:
            proved[(2, l)].sort(key=lambda x: x[0])


def lookup_knots_v1(proved, k, l):
    if (k, l) in proved:
        return proved[(k, l)]
    if (l, k) in proved:
        pts = [(Fraction(1) / g, v / g) for g, v in proved[(l, k)]]
        pts.sort(key=lambda x: x[0])
        return pts
    raise ValueError(f"Missing prerequisite knots for ({k}, {l})")


def decode_affine_v1(pts, spec, u_lo, u_hi):
    mode = spec["mode"]
    if mode == "const":
        idx = int(spec["i"])
        if not (0 <= idx < len(pts)):
            raise ValueError("Affine const index out of range")
        g0, v0 = pts[idx]
        if u_lo < g0:
            raise ValueError("Affine const domain violation")
        return v0, Fraction(0)
    if mode == "linear":
        idx = int(spec["i"])
        if not (0 <= idx < len(pts)):
            raise ValueError("Affine linear index out of range")
        g0, v0 = pts[idx]
        if u_hi > g0:
            raise ValueError("Affine linear domain violation")
        return Fraction(0), v0 / g0
    if mode == "secant":
        i = int(spec["i"])
        j = int(spec["j"])
        if not (0 <= i < j < len(pts)):
            raise ValueError("Affine secant indices invalid")
        g0, v0 = pts[i]
        g1, v1 = pts[j]
        if g1 <= g0 or u_lo < g0 or u_hi > g1:
            raise ValueError("Affine secant domain violation")
        a = (g1 * v0 - g0 * v1) / (g1 - g0)
        b = (v1 - v0) / (g1 - g0)
        if a < 0 or b < 0:
            raise ValueError("Affine secant has negative coefficient")
        return a, b
    raise ValueError("Unknown affine mode")


def eval_p_v1(a1, b1, a2, b2, k, l, gamma, t):
    q = Fraction(1) - t
    return a1 * (t ** k) + b1 * gamma * (t ** l) + a2 * (q ** k) + b2 * gamma * (q ** l)


def der_p_v1(a1, b1, a2, b2, k, l, gamma, t):
    q = Fraction(1) - t
    return (
        a1 * k * (t ** (k - 1))
        + b1 * gamma * l * (t ** (l - 1))
        - a2 * k * (q ** (k - 1))
        - b2 * gamma * l * (q ** (l - 1))
    )


def check_cascade_v1(cascade_certs, proved):
    for cert in cascade_certs:
        k = int(cert["k"])
        l = int(cert["l"])
        if k < 3 or l < k:
            raise ValueError("Invalid cascade (k, l)")
        gamma = parse_frac(cert["gamma"])
        lb = parse_frac(cert["lb"])
        if gamma <= 0 or lb < 0:
            raise ValueError("Invalid cascade gamma or lb")
        pts1 = lookup_knots_v1(proved, k - 1, l)
        pts2 = lookup_knots_v1(proved, k, l - 1)
        mode = cert["mode"]
        if mode == "diag_sym":
            if k != l or gamma != Fraction(1):
                raise ValueError("diag_sym only valid for k == l and gamma == 1")
            i1 = int(cert["i1"])
            if not (0 <= i1 < len(pts1)):
                raise ValueError("diag_sym index out of range")
            g1, v1 = pts1[i1]
            if g1 != Fraction(1):
                raise ValueError("diag_sym requires gamma == 1 knot")
            if v1 < lb * (2 ** (k - 1)):
                raise ValueError("diag_sym bound fails")
        elif mode == "pieces":
            pieces = cert["pieces"]
            if not pieces:
                raise ValueError("Empty pieces list")
            d = l - k
            prev_t = Fraction(0)
            for piece in pieces:
                ta = parse_frac(piece["ta"])
                tb = parse_frac(piece["tb"])
                if ta != prev_t or tb <= ta or tb > Fraction(1):
                    raise ValueError("Piece partition gap or order error")
                u1_lo = gamma * (ta ** d)
                u1_hi = gamma * (tb ** d)
                u2_lo = gamma * ((Fraction(1) - tb) ** d)
                u2_hi = gamma * ((Fraction(1) - ta) ** d)
                a1, b1 = decode_affine_v1(pts1, piece["r1"], u1_lo, u1_hi)
                a2, b2 = decode_affine_v1(pts2, piece["r2"], u2_lo, u2_hi)
                tm_raw = piece.get("tm")
                if tm_raw is None:
                    da = der_p_v1(a1, b1, a2, b2, k, l, gamma, ta)
                    db = der_p_v1(a1, b1, a2, b2, k, l, gamma, tb)
                    if da >= 0:
                        plb = eval_p_v1(a1, b1, a2, b2, k, l, gamma, ta)
                    elif db <= 0:
                        plb = eval_p_v1(a1, b1, a2, b2, k, l, gamma, tb)
                    else:
                        raise ValueError("Interior minimum requires tm")
                else:
                    tm = parse_frac(tm_raw)
                    if not (ta <= tm <= tb):
                        raise ValueError("tm outside [ta, tb]")
                    pm = eval_p_v1(a1, b1, a2, b2, k, l, gamma, tm)
                    dm = der_p_v1(a1, b1, a2, b2, k, l, gamma, tm)
                    plb = pm + min(dm * (ta - tm), dm * (tb - tm))
                if plb < lb:
                    raise ValueError(f"Piece [{ta},{tb}] failed for ({k},{l}) gamma={gamma}")
                prev_t = tb
            if prev_t != Fraction(1):
                raise ValueError("Pieces do not cover [0, 1]")
        else:
            raise ValueError("Unknown cascade mode")
        proved.setdefault((k, l), []).append((gamma, lb))
        proved[(k, l)].sort(key=lambda x: x[0])


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: verify_c89h_v1.py <cert.json>")
    with open(sys.argv[1], "r", encoding="utf-8") as fh:
        cert = json.load(fh)
    if cert.get("problem") != "89h" or int(cert.get("n_flag", 0)) != 6:
        raise ValueError("Invalid certificate header")
    target = parse_frac(cert["target_bound"])
    adj_list = enumerate_n6_graphs()
    r_frac, b_frac = count_cliques_v1(adj_list)
    tables = build_flag_tables_v1(adj_list, cert["flag_types"])
    proved = check_flag_certs_v1(cert["flag_certs"], r_frac, b_frac, tables)
    check_moon_moser_v1(cert["moon_moser_certs"], proved)
    check_cascade_v1(cert["cascade_certs"], proved)
    if (11, 11) not in proved:
        raise ValueError("Missing (11, 11) bound")
    found = [v for g, v in proved[(11, 11)] if g == Fraction(1)]
    if not found or max(found) < target:
        raise ValueError("Final (11, 11) bound below target_bound")
    print(
        f"V1 PASS: C_89h >= {target.numerator}/{target.denominator} "
        f"(flag_certs={len(cert['flag_certs'])}, mm_certs={len(cert['moon_moser_certs'])}, "
        f"cascade_certs={len(cert['cascade_certs'])})"
    )


if __name__ == "__main__":
    main()
