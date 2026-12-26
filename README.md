# MirrorAdd

Reproducibility package and manuscript for:

> **Enumeration, Predecessor Multiplicity, Second Moments, and Universal Overlap Structure of Reverse-and-Add Images**  
> Parth Goyal, Independent Researcher (ORCID iD: `0009-0007-9717-2210`, December 26, 2026)

Pure Python 3.10+ standard-library verification — zero external packages required.

## Contents

- `paper/Paper_A.pdf` — current core manuscript (25 pp., author-supplied PDF; SHA-256 `3E49341B587E126E36BE333DCE551C13E4F6BAAF2785A1D15933F97A3A25C570`)
- `paper/main.tex`, `paper/appendices_generated.tex` — LaTeX source (base source with title/metadata, `Corollary 4.3`, `Remark 7.1`, *INTEGERS*-style references, and declaration box; `paper/Paper_A.pdf` contains the latest author-edited prose)
- `paper/MirrorAdd_Originality_Review.pdf` / `.tex` — separate editorial review note assessing prior literature (Griswold 1996/1999, Barker 2017, Dumitru 2026) and journal rules
- `LITERATURE_AUDIT.md` — supplementary literature audit log separating directly inspected primary sources from inaccessible/uninspected leads (including live `oeis.org/A218836` confirmation)
- `verification/verify.py` — primary v2.6.2 verifier (checks Tables 1–6, direct digit reversals for `b = 2..10, L = 1..6`, decimal paired sums `L = 1..10`, overlaps & cross recurrences through `L = 220` for `b = 2..35` and `L = 56` for `b = 36..116`, interpolation nodes, binary `O_2(x)` identity, root bracket, and Barker's decimal numerator)
- `verification/verify_paper_a.py` — additional consolidated suite covering `S_b(x)`/`C_b(x)`, `P_7` annihilation, and `16b`-step Cayley–Hamilton checks
- `verification/verify_cayley_hamilton_small_b.py` — exact `16b`-step Cayley–Hamilton residual check for `b = 2, 3, 4, 5, 6`
- `verification/generate_small_base_ogf_certs.py` — pure-integer Faddeev–LeVerrier rational OGF certificates for `b = 3, 4, 5, 6`
- `verification/verify_barker_a190481_corollary.py` — exact polynomial proof of Colin Barker's (2017) empirical generating function for OEIS `A190481`
- `certificates/` — machine-readable JSON proof certificates (`t4_and_t2_certificate.json`, `small_base_ogf_certificates.json`, `barker_a190481_corollary_cert.json`, `binary_order7_certificate.json`)

## Quick Verification

```bash
python verification/verify.py
python verification/verify_paper_a.py
```

*(Run without `-O` so assertions remain enabled. Note: `verification/verify.py` only adds a fallback lookup for `../paper/appendices_generated.tex` relative to the v2.6.2 release archive; all math and checks are verbatim.)*

## Changelog — Current Core Manuscript

- Updated `paper/Paper_A.pdf` to the latest author-supplied 25-page manuscript (adds `Independent Researcher` affiliation, email, and ORCID iD; removes title-page draft/version subtitle; adds `Corollary 4.3` on `(b+1)` divisibility with Griswold credit; renumbers Barker's `A190481` corollary to `Corollary 4.4`; demotes length-preservation bound to `Remark 7.1` and drops it from the abstract; standardizes references to *INTEGERS* style and removes unused entries `A071266`, `A109134`, `A181532` from `[7]`; updates the Declaration of AI Assistance box).
- Removed the temporary 2-page outreach summary PDF and older archived `Paper_A` PDFs from the current tree (previous releases remain in git history under their tags).

### Earlier v2.6.2 fixes (preserved)

- Corrected all 5 branch-count rows (`L = 6..10`) in Table 5 (`s_10`, `c_10`), where v2.6.1 had equal-and-opposite errors leaving the union unchanged.
- Credited R. E. Griswold's 1996/1999 *Versum* series (`Versum03`, `Versum06`, `Versum07`, `Versum08`) and proved his leading-digit recurrence conjecture `V(L)` in Section 8.
- Added Appendix D: exact binary overlap generating function `O_2(x)` and Rouché's-theorem proof that $\alpha_2 \approx 1.5386013322 < \sqrt{3}$.
- Clarified binary carry initialization `(0,0,0,1,0)`, middle-digit test, both dominant poles $\pm 1/\alpha$ of `O_even(x)`, and explicit finite interpolation/residual stopping bounds (`55` bases per parity in Theorem 6.2; `32` consecutive residuals in Proposition 6.3).

## Notes

- All scripts use relative paths only and depend solely on the Python standard library.
- This repository contains only the one-step reverse-and-add image manuscript (`Paper A`) and its verification artifacts.
- Theorems have not been formally machine-checked in Lean 4.
- AI assistance disclosure is included in the manuscript (Appendix E).
