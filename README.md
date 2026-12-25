# MirrorAdd

Reproducibility package and manuscript for:

> **Enumeration, Predecessor Multiplicity, Second Moments, and Universal Overlap Structure of Reverse-and-Add Images**
> Parth Goyal (Version 2.6.1, December 2026)

Pure Python 3.11+ standard-library verification — zero external packages required.

## Contents

- `paper/Paper_A.pdf` — compiled manuscript (25 pp., 0 TeX warnings)
- `paper/main.tex`, `paper/appendices_generated.tex` — LaTeX source
- `LITERATURE_AUDIT.md` — supplementary literature audit separating directly inspected primary sources from inaccessible/uninspected leads (not ruled out as prior work)
- `verification/verify_paper_a.py` — consolidated verification suite (Lemma 2.2, Theorems 3.1–6.2, Corollary 4.3, Propositions 6.1, 6.3, and 7.1)
- `verification/verify_cayley_hamilton_small_b.py` — exact `16b`-step Cayley–Hamilton proof check for `b = 2, 3, 4, 5, 6`
- `verification/generate_small_base_ogf_certs.py` — pure-integer Faddeev–LeVerrier rational OGF certificates for `b = 3, 4, 5, 6`
- `verification/verify_barker_a190481_corollary.py` — exact polynomial proof of Colin Barker's (2017) empirical generating function for OEIS `A190481`
- `certificates/` — machine-readable JSON proof certificates (`t4_and_t2_certificate.json`, `small_base_ogf_certificates.json`, `barker_a190481_corollary_cert.json`, `binary_order7_certificate.json`)

## Quick Verification

```bash
python verification/verify_paper_a.py
python verification/verify_cayley_hamilton_small_b.py
python verification/generate_small_base_ogf_certs.py
python verification/verify_barker_a190481_corollary.py
```

## Notes

- All scripts use relative paths only and depend solely on the Python standard library.
- This repository contains only the one-step reverse-and-add image manuscript (`Paper A`) and its verification artifacts.
- Theorems have not been formally machine-checked in Lean 4.
- AI assistance disclosure is included in the manuscript.
