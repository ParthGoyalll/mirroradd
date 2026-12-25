# Supplementary Literature Audit — Paper A (`MirrorAdd`)

**Audit date:** December 26, 2026  
**Scope:** One-step canonical base-$b$ reverse-and-add image enumeration ($T_b(n) = n + \operatorname{rev}_b(n)$), covering Lemma 2.2, Theorem 3.1 ($s_b, c_b, S_b, C_b$), Theorem 4.1 (universal overlap law, OEIS `A060945`/`A097472`/`A218836`, plastic constant $\psi^2$), Corollary 4.3 (Colin Barker's 2017 empirical g.f. for `A190481`), Theorem 5.1 ($M_b(L)$), Proposition 6.1 (pure second moments), Theorem 6.2 & Proposition 6.3 (cross-moment recurrences for $b \ge 3$ and $b = 2$), and Proposition 7.1 (consecutive length preservation).

This document accompanies `paper/Paper_A.pdf` (v2.6.1) to preserve a transparent record of both **directly inspected primary sources** and **inaccessible or uninspected research leads** without cluttering the manuscript itself.

> **Important disclaimer:** No uninspected or inaccessible source listed in Section 2 has been ruled out as relevant prior work. All originality statements in Paper A are strictly qualified by *"to the best of our knowledge across the inspected sources."*

---

## 1. Directly Inspected Primary Sources

### 1.1 Full PDF Inspected
- **Bogdan Dumitru**, *The inverse trees of reverse-and-add palindromes*, Hexagon `2612.03293v1` (December 17, 2026; 14 pp.; Faculty of Mathematics and Computer Science, University of Bucharest; Semantic Scholar Corpus ID `298295810`). Full 14-page PDF inspected directly via the Semantic Scholar mirror.
  - **Overlap with Paper A:**
    - **Proposition 7.1 (upper bound):** **Direct prior proof.** Theorem 3 (*Shorter ancestors*, pp. 2–3) proves for all $b \ge 2$ and $L \ge 2$ that *"no history contains more than $\lceil \log_2 b \rceil$ consecutive $N$ steps"* with proof *"Hence $2^{t-1} \le b - 1$ and $t \le 1 + \lfloor \log_2(b - 1) \rfloor = \lceil \log_2 b \rceil$."* Paper A explicitly credits Theorem 3 for the upper bound and records only the sharpness witness $x_0 = b^{L-1}$ as an additional observation not proved in Dumitru (2026).
    - **Theorems 3.1, 4.1, 5.1, 6.2; Corollary 4.3; Propositions 6.1, 6.3:** Not present in Dumitru (2026). Dumitru counts *palindromic* targets $A_k(L), S_k(L)$ and typical parent growth $D(P)^{1/h} \to (b!)^{1/b}$, and does not analyze $\operatorname{same}_b(L) \cap \operatorname{carry}_b(L)$ overlaps, OEIS `A060945`/`A097472`/`A218836`, the plastic constant $\psi^2$, global maximum multiplicity $M_b(L)$, or second-moment recurrences.

### 1.2 Live OEIS Entries Inspected (`oeis.org`, HTTP 200)
- **`A190481`** (Aldo González Lorenzo, May 25, 2011; extended by Lars Blomberg, 2013, and Hiroaki Yamanouchi, 2014): counts $I_{10,1}(n)$ (`4, 14, 93, 256, 1793, 4872, 34107, 92590, 648154, 1759313, ...`).
  - Contains **Colin Barker's (Mar 20, 2017) unproved empirical generating function** `x*(4 + 18*x + 23*x^2 - 29*x^3 - 58*x^4 - 34*x^5 - 81*x^6 - 45*x^7 - 32*x^8 - 9*x^9) / ((1 + x)*(1 - 19*x^2)*(1 - 2*x + x^2 - x^3)*(1 + 2*x + x^2 + x^3))`. Corollary 4.3 of Paper A proves this exact rational identity from Theorems 3.1 and 4.1 at $b = 10$ (note `(1 - 2x + x^2 - x^3)(1 + 2x + x^2 + x^3) = 1 - 2x^2 - 3x^4 - x^6`). No proof, base-$b$ generalization, overlap decomposition, or link to `A060945`/`A097472`/`A218836`/$\psi^2$ appears on the entry.
- **`A067030` & `A067031`** (Klaus Brockhaus, Dec 29, 2001): numbers of the form $k + \operatorname{rev}_{10}(k)$ and their complement. No formulas matching Theorems 3.1–6.2.
- **`A072040` & `A072041`** (Klaus Brockhaus, Jun 8, 2002; plus crossref `A071266`): smallest decimal numbers with prescribed preimage counts (checked up to $k \le 10^8$ by Sean A. Irvine, Aug 27, 2024). No general-base $M_b(L)$ formula.
- **`A232729`, `A232730`, `A232731`**: counts of base-10 *preimages* (not distinct images).
- **`A060945`** (Len Smiley, May 7, 2001): compositions of $n$ into $\{1, 2, 4\}$, g.f. `1/(1 - x - x^2 - x^4)`. No mention of reverse-and-add, Lychrel, or palindromes.
- **`A097472`**: candle trees with $m$ edges, g.f. `1/((1 - x)(1 - 2x - 3x^2 - x^3))`. No mention of reverse-and-add, Lychrel, or palindromes.
- **`A181532`** (Gary W. Adamson, Oct 28, 2010): `a(n) = a(n-1) + a(n-2) + a(n-4)`, notes asymptotic ratio `A109134 = 1.754877666...` (R. J. Mathar, Nov 1, 2010). No mention of reverse-and-add, Lychrel, or palindromes.
- **`A218836`** (R. H. Hardin, Nov 7, 2012; g.f. Alois P. Heinz, Apr 21, 2020): unmatched value maps, g.f. `1/(1 - 2x - 3x^2 - x^3)`. No mention of reverse-and-add, Lychrel, or palindromes.

### 1.3 Live OEIS Search Queries (`oeis.org/search`, HTTP 200)
| Query | Result count / hit |
|---|---|
| `"reverse and add" digits` | 85 results (none covering Theorems 3.1–6.2) |
| `"reverse and add" image` | 2 results (`A190481`, `A072385`) |
| `"reverse and add" distinct digits` | 3 results (`A190481`, `A232731`, `A023108`) |
| `"reverse and add" carry` | 31 results (base-$b$ trajectories/step-counts only) |
| `"reverse and add" predecessor` | **0 results** |
| `"reverse and add" "plastic"` | **0 results** |
| `"reverse and add" "second moment"` | **0 results** |
| `"same length" carry reverse` | **0 results** |
| `versum` | **0 results** |
| `0,0,0,1,0,1,1,2,2,4,4,9` (binary overlap) | **0 results** |
| `1,2,7,21,65,200,616` | `A218836` only |
| `1,2,3,6,10,18,31,55` | `A060945`, `A181532`, `A077930` only |
| `4,14,93,256,1793,4872` | `A190481` only |

### 1.4 Live `arXiv.org` and `semanticscholar.org` Searches (HTTP 200/202)
- **`arXiv.org`:** `"reverse-and-add" OR "reverse and add"` (1 unrelated stochastic reaction networks paper); `"Lychrel" predecessor OR image OR automata` (0 results); `"k + reverse" OR "n + rev"` (24 results: 21 unrelated + 3 reverse-multiple papers `1307.0453`, `1410.0106`, `1503.07848`, none on reverse-and-add image enumeration).
- **`semanticscholar.org`:** `"reverse-and-add" image OR predecessor OR overlap` (1 unrelated math hit after filtering to Mathematics); `"reverse and add" "plastic constant"` (Dumitru 2026 ranked #1; no other relevant hit); `versum reverse add Griswold` (3 unrelated medical/MRI hits); `"Mirror Algebra of Digits"` (0 exact-phrase hits).

### 1.5 Standard Background Reference
- **M. Drmota & P. J. Grabner**, *Analysis of digital functions and applications*, in V. Berthé & M. Rigo (Eds.), *Combinatorics, Automata and Number Theory*, Cambridge Univ. Press, 2010, pp. 452–504.

---

## 2. Inaccessible or Uninspected Research Leads (**Not Ruled Out**)

The following databases and publications could **not** be inspected directly during this audit and **must be checked manually** before claiming comprehensive literature coverage or submitting to a peer-reviewed journal:

| Source / Lead | Access / Inspection Status | Why Potentially Relevant |
|---|---|---|
| **`zbMATH Open`** (`zbmath.org`) | **Blocked — HTTP 403** (Cloudflare anti-bot verification; not bypassed) | Primary abstracting index for number theory and combinatorics backfiles. |
| **Yi Yu** (Dec 4, 2026), *The Base-10 Lychrel Problem (OEIS A023108): A Uniform Bound on Early Palindrome Hits*, `doi:10.5281/zenodo.24807515` | **Blocked — HTTP 403** (Anubis anti-bot verification on `zenodo.org`; not bypassed). Known only via Dumitru (2026) and search metadata. | Bounds early palindrome-hit proportions for decimal seeds using rational carry-refinement series. |
| **R. E. Griswold** (1996/1999), *Versum Palindromes*, *Versum Predecessors*, and *Versum Bimorphs*, Univ. of Arizona / *The Icon Analyst* | **Not read in full** (cited in Dumitru 2026; search summaries only) | Specifically studies *versum* (reverse-and-add) predecessors and "bimorphs" (numbers with two primary predecessors). |
| **Daiki Ando** (Feb 23, 2026), *Carry Asymmetry, Palindrome Characterization, and Conditional Non-Convergence in the Reverse-and-Add Process* | **Not read in full** (cited in Dumitru 2026; search summaries only) | Studies carry asymmetry and palindrome characterization under reverse-and-add. |
| **Cătălin-Mircea Vlasie**, *Mirror Algebra of Digits (MAD)* / *Bidirectional Carry-Decoupling* preprints (ResearchGate) | **Not read in full** (web-search metadata only; 0 exact-phrase hits on Semantic Scholar) | Analyzes symmetric digit-pair sum vectors and carry decoupling in arbitrary bases. |
| **`MathSciNet`** | **Paywalled / not queried** | Comprehensive journal review database. |
| **`Google Scholar`** | **Not directly opened** | Broad indexing of theses, preprints, and non-arXiv papers. |
| **Older recreational/combinatorial print backfiles** (*Crux Mathematicorum*, *J. Recreational Math.*, *Math. Magazine*, *Fibonacci Quart.*) | **Not exhaustively searched** | Possible earlier notes on $s_b(L)$, $c_b(L)$, $M_b(L)$, or overlap patterns. |

---

## 3. Summary of Current Originality Assessment

- **Confirmed prior result:** Proposition 7.1's upper bound $k_{\max}(b) \le \lfloor\log_2(b-1)\rfloor + 1 = \lceil\log_2 b\rceil$ (Dumitru, Dec 17, 2026, Theorem 3).
- **Known algebraic constant, new interpretation (to the best of our knowledge):** $\psi^2 \approx 1.7548776662$ and sequences `A060945`, `A097472`, `A181532`, `A218836` are established separately; no inspected source links them to reverse-and-add overlaps.
- **Empirical base-10 special case proved rigorously:** Colin Barker's (Mar 20, 2017) empirical g.f. on OEIS `A190481` matches Corollary 4.3 identically (numerator and denominator).
- **Remaining obligation:** Before journal submission, the human author should manually inspect the items in Section 2 (`zbMATH`, Yu's Zenodo PDF, Griswold, Ando, Vlasie, `MathSciNet`, `Google Scholar`).
