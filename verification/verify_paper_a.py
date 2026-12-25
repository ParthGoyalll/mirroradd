"""Consolidated pure-Python verification suite for MirrorAdd Paper A (v2.6.1).

Zero external dependencies (Python 3.11+ standard library only).
Covers:
  1. Theorem 3.1 (s_b, c_b, S_b(x), C_b(x), eigenvalue 2b-1, binary coincidence)
  2. Theorem 4.1 (universal overlap O_odd/O_even, degree-8 identity, psi^2, OEIS)
  3. Corollary 4.3 (exact proof of Colin Barker's 2017 empirical g.f. for A190481)
  4. Theorem 5.1 (M_b(L) and explicit extremizers, including even-b odd-L)
  5. Proposition 6.1 (exact closed-form pure second moments)
  6. Theorem 6.2 (22+22 zig-zag graph, 13 even / 15 odd polynomial degree proof,
                  and 16b-step Cayley-Hamilton check for b = 3, 4, 5, 6)
  7. Proposition 6.3 (30+30 binary zig-zag P_7 annihilation & 16b=32 Cayley-Hamilton)
  8. Proposition 7.1 (consecutive length preservation bound & sharpness witness b^{L-1})
"""
from __future__ import annotations

import json
import sys
import time
from collections import deque, defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60

HERE = Path(__file__).resolve().parent
CERTS = HERE.parent / "certificates"
sys.path.insert(0, str(HERE))

import generate_small_base_ogf_certs as ogf_certs
import verify_barker_a190481_corollary as barker
import verify_cayley_hamilton_small_b as ch_small


def rev_b(n: int, b: int) -> int:
    r = 0
    while n > 0:
        r = r * b + (n % b)
        n //= b
    return r


def len_b(n: int, b: int) -> int:
    L = 0
    while n > 0:
        n //= b
        L += 1
    return L


def series_div(num, den, N):
    a = [0] * N
    for n in range(N):
        s = num[n] if n < len(num) else 0
        for k in range(1, min(n + 1, len(den))):
            s -= den[k] * a[n - k]
        a[n] = s // den[0]
    return a


def w(s: int, b: int) -> int:
    return (s + 1) if 0 <= s <= b - 1 else (2 * b - 1 - s if b <= s <= 2 * b - 2 else 0)


def w0(s: int, b: int) -> int:
    return s if 1 <= s <= b - 1 else (2 * b - 1 - s if b <= s <= 2 * b - 2 else 0)


def check_t1_t2_t3_pure2_bruteforce():
    o_odd_ref = series_div([0, 0, 1], [1, -1, -1, 0, -1], 12)
    o_ev_ref = series_div([0, 0, 0, 1, 1], [1, 0, -2, 0, -3, 0, -1], 12)
    pairs = 0
    for b, maxL in [(2, 9), (3, 6), (4, 5), (5, 4), (6, 4), (7, 3), (8, 3)]:
        pb = b % 2
        beta2 = (b - 1) * b * (2 * b - 1) // 6
        L2 = b * (2 * b * b + 1) // 3
        for L in range(1, maxL + 1):
            same, carry = set(), set()
            ms, mc, mt = {}, {}, {}
            for x in range(b ** (L - 1), b ** L):
                y = x + rev_b(x, b)
                if len_b(y, b) == L:
                    same.add(y)
                    ms[y] = ms.get(y, 0) + 1
                    mt[y] = mt.get(y, 0) + 1
            if L >= 2:
                for x in range(b ** (L - 2), b ** (L - 1)):
                    y = x + rev_b(x, b)
                    if len_b(y, b) == L:
                        carry.add(y)
                        mc[y] = mc.get(y, 0) + 1
                        mt[y] = mt.get(y, 0) + 1
            # Theorem 3.1
            if L == 1:
                s_exp, c_exp = (b - 1) // 2, 0
            elif L % 2 == 0:
                m = L // 2
                s_exp = ((2 * b - 3) * (2 * b - 1) ** (m - 1) + 1) // 2
                c_exp = (b * (2 * b - 1) ** (m - 1) - pb) // 2
            else:
                m = L // 2
                s_exp = (b * (2 * b - 3) * (2 * b - 1) ** (m - 1) + pb) // 2
                c_exp = ((2 * b - 1) ** m - 1) // 2
            assert len(same) == s_exp and len(carry) == c_exp
            if b == 2 and L >= 3 and L % 2 == 1:
                assert len(same) == 3 ** (L // 2 - 1)
            if b == 2 and L >= 2 and L % 2 == 0:
                assert len(carry) == 3 ** (L // 2 - 1)
            # Theorem 4.1
            if b >= 3:
                assert len(same & carry) == (o_odd_ref[L] if pb == 1 else o_ev_ref[L])
            # Theorem 5.1
            max_m = max(mt.values()) if mt else 0
            exp_m = (0 if b == 2 else 1) if L == 1 else (b - 1) * (b ** (L // 2 - 1))
            assert max_m == exp_m
            if L >= 2:
                m = L // 2
                ext_y = (b ** L - 1 - b ** m) if (pb == 0 and L % 2 == 1) else (b ** L - 1)
                assert mt.get(ext_y, 0) == exp_m
            # Proposition 6.1 (pure second moments)
            def pure_form(ell, sig):
                m = ell // 2
                if ell % 2 == 0:
                    return ((2 * beta2 - sig * (b - 1) ** 2) * (L2 ** (m - 1)) + sig * (b - 1) ** 2 * (b ** (2 * (m - 1)))) // 2
                return (b * (2 * beta2 - sig * (b - 1) ** 2) * (L2 ** (m - 1)) + pb * sig * (b - 1) ** 2 * (b ** (2 * (m - 1)))) // 2
            s2s = sum(v * v for v in ms.values())
            s2c = sum(v * v for v in mc.values())
            assert s2s == ((b - 1) // 2 if L == 1 else pure_form(L, 1))
            assert s2c == (0 if L == 1 else (b // 2 if L == 2 else pure_form(L - 1, -1)))
            pairs += 1
    # Check C_b(x) and S_b(x) rational OGFs for b = 2..10, L = 1..15
    for b in range(2, 11):
        pb = b % 2
        d1, d2 = [1, 0, -(2 * b - 1)], [1, 0, -1]
        den = ogf_certs.p_mul(d1, d2)
        c_num2 = ogf_certs.p_add(ogf_certs.p_mul([0, 0, b, 2 * b - 1], d2), ogf_certs.p_mul([0, 0, -pb, -1], d1))
        assert all(x % 2 == 0 for x in c_num2)
        c_seq = series_div([x // 2 for x in c_num2], den, 16)
        for L in range(1, 16):
            exp = 0 if L == 1 else ((b * (2 * b - 1) ** (L // 2 - 1) - pb) // 2 if L % 2 == 0 else ((2 * b - 1) ** (L // 2) - 1) // 2)
            assert c_seq[L] == exp
    return f"{pairs} (b,L) pairs exact"


def check_plastic_oeis_and_deg8():
    psi = Decimal("1.3247")
    for _ in range(15):
        psi -= (psi ** 3 - psi - 1) / (3 * psi ** 2 - 1)
    alpha = psi ** 2
    assert abs(alpha ** 3 - 2 * alpha ** 2 + alpha - 1) < Decimal("1e-50")
    assert abs((1 - psi ** (-4)) - (2 - psi)) < Decimal("1e-50")
    lhs = ogf_certs.p_mul([1, -1, -1, 0, -1], [1, 1, -1, 0, -1])
    rhs = ogf_certs.p_mul([1, 0, -1], [1, 0, -2, 0, -3, 0, -1])
    assert lhs == rhs == [1, 0, -3, 0, -1, 0, 2, 0, 1]
    o_odd = series_div([0, 0, 1], [1, -1, -1, 0, -1], 20)
    o_ev = series_div([0, 0, 0, 1, 1], [1, 0, -2, 0, -3, 0, -1], 20)
    assert o_odd[2:18] == series_div([1], [1, -1, -1, 0, -1], 16)
    assert [o_odd[2 * m + 1] for m in range(1, 9)] == series_div([1], [1, -3, -1, 2, 1], 8)
    assert [o_ev[2 * m + 1] for m in range(1, 9)] == series_div([1], [1, -2, -3, -1], 8)
    assert [o_ev[2 * m + 2] for m in range(1, 9)] == series_div([1], [1, -2, -3, -1], 8)
    return "psi^2, deg-8 identity, A060945/A097472/A218836 exact"


def build_weighted_zigzag(b: int):
    init = {}
    for vc in (0, 1):
        for pc in (0, 1):
            sc = 1 + b * vc
            yH = sc - b + pc
            if 1 <= sc <= 2 * b - 2 and 0 <= yH <= b - 1:
                st = ("S", 0, 0, vc, pc, yH)
                init[st] = init.get(st, 0) + w0(sc, b)
    seen = set(init)
    q = deque(seen)
    edges = defaultdict(list)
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
                        edges[st].append((nxt, w(ss, b)))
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
                        edges[st].append((nxt, w(sc, b)))
                        if nxt not in seen:
                            seen.add(nxt)
                            q.append(nxt)
    VS = sorted(s for s in seen if s[0] == "S")
    VC = sorted(s for s in seen if s[0] == "C")
    iS = {s: i for i, s in enumerate(VS)}
    iC = {s: i for i, s in enumerate(VC)}
    Ts = [[0] * len(VC) for _ in range(len(VS))]
    Tc = [[0] * len(VS) for _ in range(len(VC))]
    for st, lst in edges.items():
        if st[0] == "S":
            for nxt, wt in lst:
                Ts[iS[st]][iC[nxt]] += wt
        else:
            for nxt, wt in lst:
                Tc[iC[st]][iS[nxt]] += wt
    mm = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
    mv = lambda M, v: [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]
    vm = lambda v, M: [sum(v[i] * M[i][j] for i in range(len(v))) for j in range(len(M[0]))]
    vS = [init.get(s, 0) for s in VS]
    vC = vm(vS, Ts)
    MS, MC = mm(Ts, Tc), mm(Tc, Ts)
    co = [1 if (uc == qc and 0 <= y + b * qs - us <= 2 * b - 2 and (y + b * qs - us) % 2 == 0) else 0 for (_, us, qs, uc, qc, y) in VS]
    ce = [1 if (us == qs and 0 <= y + b * qc - uc <= 2 * b - 2 and (y + b * qc - uc) % 2 == 0) else 0 for (_, us, qs, uc, qc, y) in VC]
    return len(VS), len(VC), vS, vC, MS, MC, co, ce, mv


def apply_poly(M, coeffs_hi, v, mv):
    r = [0] * len(v)
    for c in coeffs_hi:
        r = [mv(M, r)[i] + c * v[i] for i in range(len(v))]
    return r


def check_t4_universal_degree_bound():
    def P5(b):
        return [
            1,
            -(b * b + 3 * b - 5),
            -(-b ** 3 + 5 * b - 4),
            -(-b ** 4 - 3 * b ** 3 + 13 * b ** 2 - 10 * b + 4),
            -(-4 * b ** 5 + 21 * b ** 4 - 38 * b ** 3 + 28 * b ** 2 - 8 * b),
            -(2 * b ** 2 * (b - 1) ** 3 * (b - 2)),
        ]
    # Even b = 8, 10, ..., 32 (13 > 12 points)
    for b in range(8, 34, 2):
        nS, nC, vS, vC, MS, MC, co, ce, mv = build_weighted_zigzag(b)
        assert (nS, nC) == (22, 22)
        w0S = apply_poly(MS, P5(b), co, mv)
        w1S = mv(MS, w0S)
        w0C = apply_poly(MC, P5(b), ce, mv)
        w1C = mv(MC, w0C)
        assert sum(x * y for x, y in zip(vS, w0S)) == 0 and all(x == 0 for x in w1S)
        assert sum(x * y for x, y in zip(vC, w0C)) == 0 and all(x == 0 for x in w1C)
    # Odd b = 7, 9, ..., 35 (15 > 14 points)
    for b in range(7, 37, 2):
        nS, nC, vS, vC, MS, MC, co, ce, mv = build_weighted_zigzag(b)
        assert (nS, nC) == (22, 22)
        w0S = apply_poly(MS, P5(b), co, mv)
        w1S = mv(MS, w0S)
        w0C = apply_poly(MC, P5(b), ce, mv)
        w1C = mv(MC, w0C)
        assert sum(x * y for x, y in zip(vS, w0S)) == 0 and sum(x * y for x, y in zip(vS, w1S)) == 0
        assert mv(MS, w1S) == [b * b * x for x in w1S]
        assert sum(x * y for x, y in zip(vC, w0C)) == 0 and sum(x * y for x, y in zip(vC, w1C)) == 0
        assert mv(MC, w1C) == [b * b * x for x in w1C]
    cert = json.loads((CERTS / "t4_and_t2_certificate.json").read_text(encoding="utf-8"))
    assert cert["V_S_size"] == 22 and cert["V_C_size"] == 22
    return "13 even + 15 odd bases (22+22 exact)"


def check_binary_order7_cert():
    cert = json.loads((CERTS / "binary_order7_certificate.json").read_text(encoding="utf-8"))
    MS, MC = cert["MS"], cert["MC"]
    vS, vC = cert["vS"], cert["vC"]
    co, ce = cert["c_odd"], cert["c_even"]
    P7 = cert["P7_coeffs_high_to_low"]
    mv = lambda M, v: [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]
    w0S = apply_poly(MS, P7, co, mv)
    w0C = apply_poly(MC, P7, ce, mv)
    assert sum(x * y for x, y in zip(vS, w0S)) == 0
    assert sum(x * y for x, y in zip(vS, mv(MS, w0S))) == 0
    assert all(x == 0 for x in mv(MS, mv(MS, w0S)))
    assert sum(x * y for x, y in zip(vC, w0C)) == 0
    assert sum(x * y for x, y in zip(vC, mv(MC, w0C))) == 0
    assert all(x == 0 for x in mv(MC, mv(MC, w0C)))
    return "30+30 binary P_7 exact annihilation"


def check_t6_sharpness():
    for b in range(2, 25):
        kmax = (b - 1).bit_length()
        for L in (2, 3, 5):
            x = b ** (L - 1)
            for _ in range(kmax):
                x = x + rev_b(x, b)
                assert len_b(x, b) == L
            x = x + rev_b(x, b)
            assert len_b(x, b) == L + 1
    return "b=2..24, L in {2,3,5} sharp"


def main():
    t0 = time.perf_counter()
    print("[1/7] T1, T2, T3, Prop 6.1 brute-force + C_b(x):", check_t1_t2_t3_pure2_bruteforce())
    print("[2/7] Plastic constant, deg-8 identity, OEIS:", check_plastic_oeis_and_deg8())
    print("[3/7] T4 universal 22+22 degree-bound proof:", check_t4_universal_degree_bound())
    print("[4/7] Prop 6.3 binary 30+30 P_7 certificate:", check_binary_order7_cert())
    print("[5/7] Prop 7.1 sharpness witness b^{L-1}:", check_t6_sharpness())
    print("[6/7] Small-base OGF certs (b=3..6) + Barker A190481:")
    for b in (3, 4, 5, 6):
        ogf_certs.build_and_certify(b)
    barker_cert = json.loads((CERTS / "barker_a190481_corollary_cert.json").read_text(encoding="utf-8"))
    assert barker_cert["exact_rational_identity"] is True
    barker.verify_only()
    print("      b=3..6 exact rational OGFs + Barker (2017) exact")
    print("[7/7] 16b-step Cayley-Hamilton (b=2..6):")
    ch_small.main()
    print(f"ALL 7/7 PAPER A CHECKS PASSED in {time.perf_counter() - t0:.3f}s")


if __name__ == "__main__":
    main()
