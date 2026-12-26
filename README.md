# Two (n,r)-arc values in PG(2,13): m₁₁(2,13) = 132 and m₁₀(2,13) = 118

Calculations and writing were done with the help of AI Assistant (2026-12-26). Korean version: [README.ko.md](README.ko.md).

m_r(2,q) is the largest number of points in the projective plane PG(2,q) with at most r points on every line. In Simeon Ball's table of bounds (updated 2026-12-14), six values for q = 13 are open: m₄ ∈ {38..40}, m₅ ∈ {49..53}, m₆ ∈ {64..66}, m₁₀ ∈ {118,119}, m₁₁ ∈ {132,133}, m₁₂ ∈ {145..147}. The lower bounds are Daskalov's examples.

| Value | Statement proved | Equivalent |
|---|---|---|
| **m₁₁(2,13) = 132** | PG(2,13) has no triple blocking set of 50 points (hence none of fewer points) | no (133,11)-arc; no linear [133,3,122]₁₃ code (a Griesmer code) |
| **m₁₀(2,13) = 118** | PG(2,13) has no 4-fold blocking set of 64 points (hence none of fewer points) | no (119,10)-arc; no linear [119,3,109]₁₃ code (a Griesmer code) |

A search on 2026-12-26 (Ball's table and its 2026-12 amendments, arXiv, Zenodo, Braun's papers on putative arcs in PG(2,11) and PG(2,13)) found no claim settling either value. Braun (arXiv 2106.05908; JCMCC 124, 2025) excluded only some automorphism groups. Neither result has been peer reviewed.

## Method

The method is the one used for m₉(2,11) and m₁₀(2,11), written for general prime q. Let B be a t-fold blocking set (every line meets B in at least t points) of size N, and e(L) = |L∩B| − t the excess of a line. (t, N) = (3, 50) for m₁₁ and (4, 64) for m₁₀. The complement of an (n,r)-arc is a (14 − r)-fold blocking set of 183 − n points, and a smaller t-fold blocking set becomes one of size N by adding points, so it suffices to exclude size N.

**0. Counting.** Through a point outside B the excesses add up to N − 14t = 8, through a point of B to N + 13 − 14t = 21. Σe = 151, Σe² = 597 (t = 3) and Σe = 164, Σe² = 688 (t = 4), so some line has e ≥ 4 (t = 3) or e ≥ 5 (t = 4).

**1. Local lemma.** For P ∈ B and a projective coordinate on the pencil at P, let G_P = ∏_{M∋P} ℓ_M^{e(M)} (a binary form of degree 21) and S = X¹³Y − XY¹³. Then the coefficient of S^{t−1}G_P at every monomial XᵃYᵇ (a + b = N − 1) with ⌊a/13⌋ + ⌊b/13⌋ < t is zero.

*Proof.* Take P = (0:0:1) and F(X,Y) = ∏_{Q∈B∖{P}} (q₀X + q₁Y + q₂), of degree N − 1. Each affine point p = (x,y) of the dual plane is the line xX + yY + Z = 0, which does not pass through P and contains at least t points of B, so at least t linear factors of F vanish at p and F ∈ 𝔪_p^t. The ideals 𝔪_p^t are pairwise comaximal, so F ∈ ∩𝔪_p^t = (∩𝔪_p)^t = J^t with J = (X¹³ − X, Y¹³ − Y). Every polynomial is uniquely a combination of XᵃYᵇ(X¹³−X)ⁱ(Y¹³−Y)ʲ with 0 ≤ a, b ≤ 12; J^t is spanned by the elements with i + j ≥ t; and these elements have distinct leading monomials X^{a+13i}Y^{b+13j}. Hence the top homogeneous part of F lies in I^t, I = (X¹³, Y¹³), whose degree-(N−1) monomials are exactly those with ⌊a/13⌋ + ⌊b/13⌋ ≥ t. Up to a scalar the top part of F is ∏_{M∋P} ℓ_M^{|M∩B|−1} = S^{t−1}G_P. A change of coordinate by GL(2,13) preserves I. ∎

For q = 11 this is Zhang's Lemma 2.1 (t = 3, N = 43) and the double blocking lemma of the m₁₀(2,11) work. For (t,N) = (3,50) it gives 6 linear conditions, for (4,64) 4 conditions; the two sets of patterns turn out to be the same.

All excess patterns (14 entries, sum 21) satisfying the lemma: **112,620**, maximum excess 8 (`lacunary/allowed_t3_N50.txt`, used for both t = 3 and t = 4). Since every line contains a point of B, every line has e ≤ 8. Hence the longest secant has m ∈ {7,…,11} (t = 3) or m ∈ {9,…,12} (t = 4).

**2. Case split.** A longest secant is moved to the line at infinity L∞; the set of its points outside B is taken up to PGL(2,13), mapped to contain ∞. This gives 17 cases (t = 3) and 8 cases (t = 4) (`srcA/cases.py`; orbit sizes are checked to add up to the binomial coefficients).

**3. Projection formulation (exact).** For each of the 14 directions D choose the excess vector e_D over the 13 affine lines of direction D: for D ∈ B a pattern from step 1 whose value at L∞ is E = m − t; for D ∉ B any vector with sum 8 − E; all entries ≤ E. At every affine point Q the 14 excesses through Q must add up to 8 (Q ∉ B) or 21 (Q ∈ B). Every direction has the same total N − m of affine points of B, so by the Radon inversion on AG(2,13) a choice satisfying this comes from a t-fold blocking set and conversely.

**4. Exhaustive search.** Directions are fixed one at a time. Because 21 ≡ 8 (mod 13), the residual must lie (mod 13) in the span of the line indicators of the remaining directions; this is tested with a precomputed annihilator and a lookup on its key. The first direction is normalised under c → λc + b (homotheties and translations), the second under the translations fixing the first. No case has a solution.

| t, N | m | cases | solutions (Python / C) |
|---|---|---|---|
| 3, 50 | 11, 10, 9, 8, 7 | 1, 3, 3, 5, 5 | 0 / 0 in every case |
| 4, 64 | 12, 11, 10, 9 | 1, 1, 3, 3 | 0 / 0 in every case |

## Checks

- **Two programs.** `srcA/dfs.py` (Python, hash lookup on annihilator keys) and `srcB/searchg.c` (C, separate direction order, normalisation representatives, span computation and sorted-key lookup) give no solution in every case. Node counts per depth agree in some cases and differ in others, as expected from the different orders. Logs: `logs/m11_py_search.txt`, `logs/m11_c_search.txt`, `logs/m10_py_search.txt`, `logs/m10_c_search.txt`.
- **Regression on q = 11.** The pattern enumerator with q = 11 reproduces the published m₉(2,11) and m₁₀(2,11) lists byte for byte (same SHA-256, `logs/q11_regression_enum.txt`), and the C search compiled with Q = 11 reproduces the m₁₀(2,11) node counts (`logs/q11_regression_c.txt`).
- **Pattern list.** `lacunary/check_list.py` expands ∏ ℓ_M^{t−1+e(M)} directly (without S) and checks membership in I^t for every listed pattern, compares 200,000 random compositions with the list, and checks closure under all 2184 elements of PGL(2,13). Done for (3,50) and (4,64) (`logs/check_list_*.txt`).
- **Positive controls.** `control/control_decoy.py` takes a known blocking set (four lines in general position plus two vertices of the diagonal triangle: a 52-point triple blocking set; three lines: a 39-point double blocking set), puts in every direction the orbit of the true excess vector under c → λc + b together with 11 random decoy orbits, and runs the same `run()` function, normalisation included. It returns exactly one solution, which is a genuine blocking set of the right size (`logs/controls.txt`).

## Limits

- The local lemma is the hand proof above, not a formal (Lean) proof.
- The searches are deterministic and are verified by re-running; no UNSAT certificate is produced.
- m₁₂(2,13) ∈ {145,146,147} reduces in the same way to excluding a 37-point double blocking set (863,877 patterns, 22 cases), but the first case alone was estimated at about 30 hours of Python time, so it was not attempted here.

## Reproduce

Requirements: Python 3 with numpy, and a C compiler.

```
cd lacunary && gcc -O2 -o enumg enumg.c
./enumg 13 3 50 allowed_t3_N50.txt          # about 4 min; ./enumg 13 4 64 x.txt gives the same file
python3 check_list.py allowed_t3_N50.txt 13 3 50
python3 check_list.py allowed_t3_N50.txt 13 4 64
cd ../srcA
python3 dfs.py ../lacunary/allowed_t3_N50.txt 13 3 50 --m 11 10 9 8 7      # about 35 min on one core
python3 dfs.py ../lacunary/allowed_t3_N50.txt 13 4 64 --m 12 11 10 9       # about 40 min (case 0: 38 min)
cd ../srcB && gcc -O2 -DQ=13 -o searchg searchg.c
sh run_cases.sh ./searchg ../lacunary/allowed_t3_N50.txt 3 50 11 10 9 8 7
sh run_cases.sh ./searchg ../lacunary/allowed_t3_N50.txt 4 64 12 11 10 9   # case 0 is the slow one; it was split
# into three runs with NPART=3 PART=0,1,2 ./searchg ../lacunary/allowed_t3_N50.txt 12 4 64 0 13 (about 40 min each)
cd ../control && python3 control_decoy.py t3 12 2 && python3 control_decoy.py t2 12 3
```

`CHECK.txt` holds the SHA-256 of every file.

## References

- S. Ball, Table of bounds on three dimensional linear codes or (n,r) arcs in PG(2,q), web.mat.upc.edu/simeon.michael.ball/codebounds.html (2026-12-14).
- R. Daskalov, examples for the lower bounds in PG(2,13) (linked from Ball's table).
- S. Ball, Multiple blocking sets and arcs in finite planes, J. London Math. Soc. 54 (1996) 581–593.
- M. Braun, On the automorphism group of putative (n,r)-arcs in PG(2,11) and PG(2,13), J. Combin. Math. Combin. Comput. 124 (2025); arXiv 2106.05908.
- S. Zhang, The largest 9-arc in the projective plane of order eleven, Zenodo doi 10.5281/zenodo.24887307 (2026) (Lemma 2.1).
- Earlier work in this series: m₉(2,11) = 89 and m₁₀(2,11) = 100 (same method).
