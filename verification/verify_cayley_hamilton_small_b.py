"""Cayley-Hamilton proof check for S_{2,b}^{cross} at small bases b = 2, 3, 4, 5, 6.

For each base b in {2, 3, 4, 5, 6}, the joint carry state (u_s, q_s, u_c, q_c, y)
on each side of the bipartite zig-zag graph has at most 16b states. By
Cayley-Hamilton, the residual of a linear recurrence applied to S_{2,b}^{cross}
satisfies a linear recurrence of order at most 16b. Checking that 16b consecutive
residuals vanish in both parity classes proves the recurrence for ALL m.
"""
from collections import deque, defaultdict
import time


def w(s, b):
    return (s + 1) if 0 <= s <= b - 1 else (2 * b - 1 - s if b <= s <= 2 * b - 2 else 0)


def w0(s, b):
    return s if 1 <= s <= b - 1 else (2 * b - 1 - s if b <= s <= 2 * b - 2 else 0)


def cross_sequence(b, max_m):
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

    VS = [s for s in seen if s[0] == "S"]
    VC = [s for s in seen if s[0] == "C"]
    assert len(VS) <= 16 * b and len(VC) <= 16 * b

    vec_S = dict(init)
    odd_seq, even_seq = [], []
    for _ in range(max_m):
        odd_seq.append(
            sum(
                wt
                for (_, us, qs, uc, qc, y), wt in vec_S.items()
                if uc == qc and 0 <= y + b * qs - us <= 2 * b - 2 and (y + b * qs - us) % 2 == 0
            )
        )
        vec_C = defaultdict(int)
        for st, wt in vec_S.items():
            for nxt, ew in edges[st]:
                vec_C[nxt] += wt * ew
        even_seq.append(
            sum(
                wt
                for (_, us, qs, uc, qc, y), wt in vec_C.items()
                if us == qs and 0 <= y + b * qc - uc <= 2 * b - 2 and (y + b * qc - uc) % 2 == 0
            )
        )
        vec_S = defaultdict(int)
        for st, wt in vec_C.items():
            for nxt, ew in edges[st]:
                vec_S[nxt] += wt * ew
    return len(VS), len(VC), odd_seq, even_seq


def main():
    t0 = time.perf_counter()
    for b in (2, 3, 4, 5, 6):
        if b == 2:
            order = 7
            coeffs = [7, -12, 4, 12, -64, -32, 32]
        else:
            order = 5
            coeffs = [
                b * b + 3 * b - 5,
                -b ** 3 + 5 * b - 4,
                -b ** 4 - 3 * b ** 3 + 13 * b ** 2 - 10 * b + 4,
                -4 * b ** 5 + 21 * b ** 4 - 38 * b ** 3 + 28 * b ** 2 - 8 * b,
                2 * b ** 2 * (b - 1) ** 3 * (b - 2),
            ]
        need = 16 * b
        nS, nC, odd_seq, even_seq = cross_sequence(b, order + need)
        for name, seq in (("odd", odd_seq), ("even", even_seq)):
            for idx in range(order, order + need):
                res = seq[idx] - sum(coeffs[j] * seq[idx - 1 - j] for j in range(order))
                assert res == 0, (b, name, idx + 1, res)
        print(
            f"PASS b={b}: |VS|={nS}, |VC|={nC} <= {need}; "
            f"all {need} consecutive residuals == 0 (m={order+1}..{order+need}) in both parities"
        )
    print(f"All 5 small bases PROVED in {time.perf_counter() - t0:.4f}s")


if __name__ == "__main__":
    main()
