# Work Log — PC-184 (One-Loop Conformally Coupled dS_4 Quartic Box)

Date: 2026-12-13

## 1. Problem Selection & Prior-Submission Check
- Read `https://openrsi.foundation/openrsi-physics/join.txt` and downloaded live catalogs `data/commons.json` (85 own problems) and `data/commons_founding.json` (1,959 Founding Collection problems).
- Checked all 682 issues in `OpenRSI-Foundation/physics-commons` via the GitHub API to identify uncontested, machine-checkable V2/V3 problems with zero prior submissions.
- Selected **PC-184** (`PC-000184`, V2 exact algebraic certificate, 0 GitHub issues): match all 12 connected partial-energy residues of the rational time-integrated one-loop eight-point box in conformally coupled dS_4 $\lambda\phi^4$ theory and minimize the gap between certified upper and lower bounds on the number of connected three-tube terms (published record: gap = 39 from 40 connected terms and trivial lower bound 1).

## 2. First-Principles Derivation & Flat Geometry Analysis
- Computed the exact time-ordered expansion of
  $R(X, q) = \frac{1}{2} \int_{\mathbb{R}^4} \mathrm{d}^4 t \exp(-\sum X_i |t_i| - \sum q_i |t_i - t_{i-1}|)$
  across all $4! \times 5 = 120$ sign/time orderings (60 distinct 4-tube denominators).
- Used the exact complementary-tube identity $L_S - L_{S^c} = \pm B_p(X)$ to reduce all 4-tube terms without $L_{15}$ to 3-tube terms with $B_p(X)$ prefactors, and collapsed the 32 disconnected-tube entries ($L_5 = L_1 + L_4$, $L_{10} = L_2 + L_8$) into 16 connected entries, yielding a canonical 40-term connected representation.
- Enumerated all $\binom{12}{3} = 220$ connected tube triples:
  - 160 loop-independent triples partition into 148 codimension-3 flats: 144 of size 3 and 4 of size 4 (the four cyclic vertex stars $\{1,3,9,11\}$, $\{2,3,6,7\}$, $\{4,6,12,14\}$, $\{8,9,12,13\}$).
  - 60 loop-dependent triples all have $\operatorname{rank}_q = 2$ and $\operatorname{rank}_{X,q} = 3$ (empty intersection in $\mathbb{C}^4_q$ at generic $X$).
- Evaluated the leading $\varepsilon^{-3}$ Laurent obstructions across all 148 flats:
  - 36 active flats in 6 $D_4$ orbits: 32 size-3 flats ($\ge 1$ term each) and 4 size-4 vertex-star flats ($\ge 2$ terms each, since $L_{e^-} + L_{e^+} = L_v + L_t$ is not proportional to any of the four individual tube forms).
  - Exact lower bound $= 32 \times 1 + 4 \times 2 = 40$, matching the upper bound $U = 40$ (gap $= 0$).

## 3. Stronger Theorems & Literature Verification
- Checked exact linear rank modulo two primes ($10^9+7$, $10^9+9$) and then proved algebraically via the decoupled leading-Laurent map $\bigoplus_F \operatorname{Lead}_F$:
  - Connected 12-tube basis (160 loop-independent triples): exact rank 156, nullity 4 (spanned by the 4 disjoint vertex-star syzygies), implying **exactly $2^4 = 16$** minimal 40-term representations over $\mathbb{C}(X)$ (2 of which are $D_4$-invariant).
  - All 14 proper tubes including disconnected $L_5, L_{10}$ (256 loop-independent triples): exact rank 236, nullity 20 (192 size-3 flats + 16 disconnected size-4 flats + 4 connected size-4 flats). All 16 disconnected size-4 flats are active in $R(X,q)$, and on each one the connected triple is the unique 1-term realization. Initial assertion accidentally expected (24, 8, 4) active flats instead of (16, 16, 4); inspected the exact active flat list, corrected the breakdown to (16, 16, 4), and added an explicit non-proportionality check on all 16 disconnected flats.
- Opened and checked the cited arXiv sources (`arXiv:2611.15147`, `arXiv:2608.19720`, `arXiv:2601.00952`, `arXiv:2608.17877`, `arXiv:2606.02686`, `arXiv:1811.00024`), confirming Su & Yang give 48 basic terms in Eq. (2.12) / Table 1 (with Eq. (2.14) a partial-fraction identity) and no minimality lower bound.

## 4. Verification Commands & Results
- Ran `python3 derive_and_prove.py`: passed all exact algebraic assertions, exact rational identity checks against the 120-cone box integral, and verification of all 16 minimal 40-term representations; generated `submission/box.json` (10,283 bytes).
- Ran official checker on a fresh isolated copy (`python3 -I check.py submission`):
  `{"valid": true, "level": "A", "milestone": "L3", "score": 0, "objective": 0, "improves_record": true, "message": "Verified all 12 tube residues and term count bounds [40, 40]."}`
- Verified all 16 minimum-cardinality 40-term representations individually through official `check.py`: 16/16 passed with `valid = true, level = "A", milestone = "L3", score = 0, objective = 0`.

## 5. Post-Review Revision (Addressing Community Review #2728)
- Upgraded `verify_exact_rational_identity` in `derive_and_prove.py` from 64-point rational sampling to a 100% sampling-free exact algebraic identity certificate (verifying the symbolic partial-fraction identities in $\mathbb{Z}[X, q]$ and comparing exact flat-block numerator signatures across all 14-tube flats and poles for the 48-term formula and all 16 minimal 40-term representations).
- Fixed the sign convention note in `README.md` for star 3 ($C_3(X) = 1/B_0(X) + 1/B_7(X)$ matching `submission/box.json`), clarified the 32 pole contributions across 16 disconnected triples, corrected the Su–Yang citation from Eq. (14) to Eq. (2.12) / Table 1, and added the enlarged 364-triple full-rank remark (`201` / `302`) crediting community review #2728 (Xinglang Zhang & Zhiqing Cui). Kept `submission/box.json` byte-for-byte unchanged.
