"""Exact algebraic verification of Corollary 4.3 (Colin Barker's 2017 A190481 g.f.).

Derives I_{10,1}(x) = S_{10}(x) + C_{10}(x) - O_{even}(x) over Z[x] directly
from Theorems 3.1 and 4.1 at b = 10 and verifies exact coefficient-by-coefficient
equality with Colin Barker's empirical g.f. on OEIS A190481 (Mar 20, 2017).
"""
import json
from pathlib import Path
from generate_small_base_ogf_certs import p_add, p_divexact, p_mul, p_trim


def p_sub(a, b):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def expand_ogf(num, den, N):
    out = [0] * N
    for n in range(N):
        s = num[n] if n < len(num) else 0
        for k in range(1, min(n + 1, len(den))):
            s -= den[k] * out[n - k]
        out[n] = s
    return out


def compute_barker_proof():
    one_m_19 = [1, 0, -19]
    one_m_x2 = [1, 0, -1]
    SC_den_2 = p_mul(one_m_19, one_m_x2)
    t_head2 = [2 * c for c in p_mul([0, 4, 14], SC_den_2)]
    t_19 = p_mul([0, 0, 0, 189, 513], one_m_x2)
    t_1 = p_mul([0, 0, 0, -1, 1], one_m_19)
    SC_num_2 = p_add(p_add(t_head2, t_19), t_1)
    assert all(c % 2 == 0 for c in SC_num_2)
    SC_num = [c // 2 for c in SC_num_2]
    SC_num_r = p_divexact(SC_num, [1, -1])
    SC_den_r = p_divexact(SC_den_2, [1, -1])

    sc_series = expand_ogf(SC_num_r, SC_den_r, 25)
    for L in range(1, 25):
        if L == 1:
            sL, cL = 4, 0
        elif L == 2:
            sL, cL = 9, 5
        elif L % 2 == 1:
            m = (L - 1) // 2
            sL = (10 * 17 * 19 ** (m - 1)) // 2
            cL = (19 ** m - 1) // 2
        else:
            m = L // 2
            sL = (17 * 19 ** (m - 1) + 1) // 2
            cL = (10 * 19 ** (m - 1)) // 2
        assert sc_series[L] == sL + cL

    f3 = [1, -2, 1, -1]
    f4 = [1, 2, 1, 1]
    oe_den = [1, 0, -2, 0, -3, 0, -1]
    assert p_mul(f3, f4) == oe_den
    oe_num = [0, 0, 0, 1, 1]

    term_a = p_mul(SC_num_r, oe_den)
    term_b = p_mul(oe_num, SC_den_r)
    tot_num = p_sub(term_a, term_b)
    tot_den = p_mul(SC_den_r, oe_den)

    barker_num = [0, 4, 18, 23, -29, -58, -34, -81, -45, -32, -9]
    barker_den = p_mul(p_mul([1, 1], [1, 0, -19]), p_mul(f3, f4))
    assert tot_num == barker_num
    assert tot_den == barker_den

    a190481 = [0, 4, 14, 93, 256, 1793, 4872, 34107, 92590, 648154, 1759313]
    assert expand_ogf(tot_num, tot_den, 11) == a190481
    return {
        "SC_num": SC_num,
        "SC_num_r": SC_num_r,
        "SC_den_r": SC_den_r,
        "term_a": term_a,
        "term_b": term_b,
        "barker_num": barker_num,
        "barker_den": barker_den,
        "a190481_1_10": a190481[1:],
        "exact_rational_identity": True,
    }


def verify_only():
    payload = compute_barker_proof()
    cert_path = Path(__file__).resolve().parent.parent / "certificates" / "barker_a190481_corollary_cert.json"
    if cert_path.exists():
        assert json.loads(cert_path.read_text(encoding="utf-8")) == payload
    return payload


def main():
    payload = compute_barker_proof()
    print("SC_num_r =", payload["SC_num_r"])
    print("SC_den_r =", payload["SC_den_r"])
    print("tot_num  =", payload["barker_num"])
    print("tot_den  =", payload["barker_den"])
    print("EXACT MATCH with OEIS A190481 (L=1..10) and Colin Barker (2017) g.f.")
    cert_path = Path(__file__).resolve().parent.parent / "certificates" / "barker_a190481_corollary_cert.json"
    cert_path.parent.mkdir(parents=True, exist_ok=True)
    cert_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
