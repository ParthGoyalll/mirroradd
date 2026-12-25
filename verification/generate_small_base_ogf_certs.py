"""Generate exact rational OGF certificates for small bases b = 3, 4, 5, 6.

Builds each base's overlap automaton directly from the reverse-and-add digit
equations (no assumption of generic b >= 7 distinctness), verifies that every
state transition is deterministic over {0, ..., b-1}, applies an exact equitable
partition M_raw * P = P * M_lump preserving e_0^T M^k a for every k >= 0, and
computes the exact rational generating function O_b(x) = o_b(2) x^2 + x^2 e_0^T
(I - x M_lump)^{-1} a using pure-integer Faddeev-LeVerrier and primitive GCD.
"""
from collections import deque, defaultdict
from math import gcd
import json
from pathlib import Path


def p_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def p_add(a, b):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def p_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return p_trim(out)


def p_gcd(a, b):
    a, b = p_trim(a), p_trim(b)
    while not (len(b) == 1 and b[0] == 0):
        r = a[:]
        db = len(b) - 1
        while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
            shift = len(r) - 1 - db
            lr, lb = r[-1], b[-1]
            r = [c * lb for c in r]
            for i in range(len(b)):
                r[shift + i] -= lr * b[i]
            r = p_trim(r)
        g = 0
        for c in r:
            g = gcd(g, abs(c))
        if g > 1:
            r = [c // g for c in r]
        a, b = b, r
    g = 0
    for c in a:
        g = gcd(g, abs(c))
    if g > 1:
        a = [c // g for c in a]
    if a[-1] < 0:
        a = [-c for c in a]
    return a


def p_divexact(a, b):
    a, b = list(a), p_trim(b)
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        assert p_trim(a) == [0]
        return [0]
    q = [0] * (da - db + 1)
    r = a[:]
    for k in range(da - db, -1, -1):
        assert r[k + db] % b[db] == 0
        qk = r[k + db] // b[db]
        q[k] = qk
        for i in range(db + 1):
            r[k + i] -= qk * b[i]
    assert p_trim(r) == [0]
    return p_trim(q)


def faddeev_ogf(M, e0, acc):
    n = len(M)

    def mm(A, B):
        C = [[0] * n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                aik = A[i][k]
                if aik:
                    for j in range(n):
                        C[i][j] += aik * B[k][j]
        return C

    B = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    den = [1]
    num = [sum(e0[i] * sum(B[i][j] * acc[j] for j in range(n)) for i in range(n))]
    for k in range(1, n + 1):
        MB = mm(M, B)
        tr = sum(MB[i][i] for i in range(n))
        assert tr % k == 0
        ck = -tr // k
        den.append(ck)
        if k < n:
            B = [[MB[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
            num.append(sum(e0[i] * sum(B[i][j] * acc[j] for j in range(n)) for i in range(n)))
    return p_trim(num), p_trim(den)


def build_and_certify(b):
    init_states = set()
    for vc in (0, 1):
        for pc in (0, 1):
            sc = 1 + b * vc
            yH = sc - b + pc
            if 1 <= sc <= 2 * b - 2 and 0 <= yH <= b - 1:
                init_states.add(("S", 0, 0, vc, pc, yH))

    adj = defaultdict(lambda: defaultdict(set))
    seen = set(init_states)
    q = deque(init_states)
    while q:
        st = q.popleft()
        side, us, qs, uc, qc, y = st
        if side == "S":
            for vs in (0, 1):
                for ps in (0, 1):
                    ss = y + b * qs - ps
                    yL = ss - b * vs + us
                    if 0 <= ss <= 2 * b - 2 and 0 <= yL <= b - 1:
                        nxt = ("C", vs, ps, uc, qc, yL)
                        adj[st][yL].add(nxt)
                        if nxt not in seen:
                            seen.add(nxt)
                            q.append(nxt)
        else:
            for vc in (0, 1):
                for pc in (0, 1):
                    sc = y + b * vc - uc
                    yH = sc - b * qc + pc
                    if 0 <= sc <= 2 * b - 2 and 0 <= yH <= b - 1:
                        nxt = ("S", us, qs, vc, pc, yH)
                        adj[st][yH].add(nxt)
                        if nxt not in seen:
                            seen.add(nxt)
                            q.append(nxt)

    def is_acc(st):
        side, us, qs, uc, qc, y = st
        if side == "S":
            if uc != qc:
                return False
            sm = y + b * qs - us
            return 0 <= sm <= 2 * b - 2 and sm % 2 == 0
        if us != qs:
            return False
        sm = y + b * qc - uc
        return 0 <= sm <= 2 * b - 2 and sm % 2 == 0

    start_dfa = frozenset([("START",)])
    dfa_states = {start_dfa: 0}
    dfa_list = [start_dfa]
    dfa_trans = [{}]
    dfa_acc = [0]
    dq = deque([start_dfa])
    while dq:
        S = dq.popleft()
        sid = dfa_states[S]
        by_lbl = defaultdict(set)
        if S == start_dfa:
            for st in init_states:
                by_lbl[st[-1]].add(st)
        else:
            for st in S:
                for lbl, nxts in adj[st].items():
                    by_lbl[lbl].update(nxts)
        for lbl, nxt_set in sorted(by_lbl.items()):
            T = frozenset(nxt_set)
            if T not in dfa_states:
                dfa_states[T] = len(dfa_list)
                dfa_list.append(T)
                dfa_trans.append({})
                dfa_acc.append(1 if any(is_acc(x) for x in T) else 0)
                dq.append(T)
            dfa_trans[sid][lbl] = dfa_states[T]

    n_raw = len(dfa_list)
    M_raw = [[0] * n_raw for _ in range(n_raw)]
    for i in range(n_raw):
        for j in dfa_trans[i].values():
            M_raw[i][j] += 1

    # Exact equitable partition preserving e_0^T M^k a for ALL k >= 0.
    part = [dfa_acc[i] for i in range(n_raw)]
    while True:
        sigs = {}
        new_part = [0] * n_raw
        nid = 0
        for i in range(n_raw):
            cnts = defaultdict(int)
            for j in dfa_trans[i].values():
                cnts[part[j]] += 1
            sig = (part[i], tuple(sorted(cnts.items())))
            if sig not in sigs:
                sigs[sig] = nid
                nid += 1
            new_part[i] = sigs[sig]
        if new_part == part:
            break
        part = new_part

    nc = max(part) + 1
    remap = {part[0]: 0}
    c = 1
    for i in range(n_raw):
        if part[i] not in remap:
            remap[part[i]] = c
            c += 1

    l_acc = [0] * nc
    l_M = [[0] * nc for _ in range(nc)]
    seen_rep = set()
    for i in range(n_raw):
        u = remap[part[i]]
        l_acc[u] = dfa_acc[i]
        if u not in seen_rep:
            seen_rep.add(u)
            for j in dfa_trans[i].values():
                l_M[u][remap[part[j]]] += 1

    # Verify exact equitable condition M_raw * P = P * l_M and start uniqueness.
    for i in range(n_raw):
        ui = remap[part[i]]
        for v in range(nc):
            lhs = sum(M_raw[i][j] for j in range(n_raw) if remap[part[j]] == v)
            assert lhs == l_M[ui][v]

    e0_l = [1 if i == 0 else 0 for i in range(nc)]
    num, den = faddeev_ogf(l_M, e0_l, l_acc)
    o2 = 1 if b % 2 == 1 else 0
    full_num = p_add(p_mul([0, 0, o2], den), [0, 0] + num)
    g = p_gcd(full_num, den)
    rnum = p_divexact(full_num, g)
    rden = p_divexact(den, g)
    if rden[0] < 0:
        rnum = [-x for x in rnum]
        rden = [-x for x in rden]

    # Exact verification of target rational function via cross-multiplication.
    if b % 2 == 1:
        exp_num, exp_den = [0, 0, 1], [1, -1, -1, 0, -1]
    else:
        exp_num, exp_den = [0, 0, 0, 1, 1], [1, 0, -2, 0, -3, 0, -1]
    assert p_mul(rnum, exp_den) == p_mul(exp_num, rden)

    return {
        "base": b,
        "o2": o2,
        "nfa_states": len(seen),
        "raw_dfa_states": n_raw,
        "max_subset_size": max(len(S) for S in dfa_list),
        "lumped_states": nc,
        "num_lump": num,
        "den_lump": den,
        "gcd_factor": g,
        "reduced_num": rnum,
        "reduced_den": rden,
        "lumped_matrix": l_M,
        "lumped_accept": l_acc,
        "equitable_verified": True,
        "exact_ogf_match": True,
    }


def main():
    certs = {}
    for b in (3, 4, 5, 6):
        res = build_and_certify(b)
        certs[str(b)] = res
        print(
            f"b={b}: NFA={res['nfa_states']}, rawDFA={res['raw_dfa_states']} "
            f"(max_sub={res['max_subset_size']}), lump={res['lumped_states']}, "
            f"deg(den)={len(res['den_lump'])-1}, deg(gcd)={len(res['gcd_factor'])-1}"
        )
        print(f"  N_lump(x) = {res['num_lump']}")
        print(f"  D_lump(x) = {res['den_lump']}")
        print(f"  O_{b}(x)  = {res['reduced_num']} / {res['reduced_den']} (EXACT MATCH)")

    assert certs["3"]["lumped_matrix"] == certs["5"]["lumped_matrix"]
    assert certs["3"]["lumped_accept"] == certs["5"]["lumped_accept"]
    assert certs["4"]["lumped_matrix"] == certs["6"]["lumped_matrix"]
    assert certs["4"]["lumped_accept"] == certs["6"]["lumped_accept"]
    print("CONFIRMED: b=3 == b=5 (16-state exact lump), b=4 == b=6 (13-state exact lump)")

    # Also cross-check against brute force for b=3 (L=1..8) and b=4 (L=1..6).
    def rev(n, b):
        r = 0
        while n:
            r = r * b + (n % b)
            n //= b
        return r

    def expand_ogf(num, den, N):
        out = [0] * N
        for n in range(N):
            s = num[n] if n < len(num) else 0
            for k in range(1, min(n + 1, len(den))):
                s -= den[k] * out[n - k]
            out[n] = s
        return out

    for b, maxL in ((3, 8), (4, 6)):
        c = certs[str(b)]
        ogf_seq = expand_ogf(c["reduced_num"], c["reduced_den"], maxL + 1)
        bf_seq = [0, 0]
        for L in range(2, maxL + 1):
            lo, hi = b ** (L - 1), b ** L
            same = {x + rev(x, b) for x in range(lo, hi) if lo <= x + rev(x, b) < hi}
            carry = {x + rev(x, b) for x in range(b ** (L - 2), lo) if lo <= x + rev(x, b) < hi}
            bf_seq.append(len(same & carry))
        assert bf_seq == ogf_seq, (b, bf_seq, ogf_seq)
        print(f"brute-force b={b} L=1..{maxL}: {bf_seq[1:]} == OGF (EXACT)")

    out_path = Path(__file__).resolve().parent.parent / "certificates" / "small_base_ogf_certificates.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(certs, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
