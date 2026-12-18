# Reordering the last squares

Thomas Prellberg, Queen Mary University of London, 18 December 2026. [Peel98a.pdf](Peel98a.pdf) gives the argument and diagrams. The three constructions B–D use the same exterior and scales as [Arifuddin's submission](https://github.com/teorth/optimizationproblems/pull/1137). Each of their masses exceeds the upper bound for the preceding row.

| Row | Schedule | Permitted height changes | Groups | Squares | Mass rounded down | Strict upper bound |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| A | Original | Increases only | 107 | 194 | 1.568116076893666 | 1.568116320148652 |
| B | Original | Increases and decreases | 107 | 194 | 1.568116436473392 | 1.568116827410665 |
| C | Reordered | Increases and decreases | 107 | 194 | 1.568117840881754 | 1.568118207490791 |
| D | C restricted to the survivors | Increases and decreases | 75 | 137 | **1.568118214279455** | 1.568118226932918 |

Each upper bound assumes the specified order, local sweep directions and support, the fixed exterior and scales, positive real heights on all active groups and the continuous angular test. The ceiling in D applies to this particular set of 75 groups. These bounds give no general ceiling for [Prellberg's Theorem 2](https://arxiv.org/abs/2612.12629v1).

The exact mass in D is $1644291124656293875561080348223251/1048576000000000000000000000000000$. The change from B to C moves 103 groups and changes 38 local directions. In C, 40 groups fall below the base, including 32 with heights below $10^{-5}$. Setting these 32 heights to zero costs $1.82565520206\times10^{-12}$ in mass before refitting. In D the relative order and directions of the other 75 groups are unchanged. Their refitted mass exceeds C's ceiling by more than $6.78\times10^{-9}$. The gap to D's own ceiling is below $1.27\times10^{-8}$. The proof on page one explains why freeing the order allows the omitted groups to be restored at arbitrarily small positive heights.

## Replay

Run these commands in the extracted Peel98a directory. Use Python 3.10 or later and a C++17 compiler with signed 128-bit integers and checked arithmetic builtins. The reference build used Apple Clang. No numerical libraries are required. The final argument 3 on the lower checks sets the worker count and can be reduced to 1.

```sh
python3 -I -B inputs.py
c++ -std=c++17 -O3 -ftrapv bounds.cpp -o bounds
c++ -std=c++17 -O3 -ftrapv deep.cpp -o deep
python3 -I -B verify.py signed8.json 3
python3 -I -B verify.py win.json 3
python3 -I -B deep.py trim.json 3
python3 -I -B dual/proof.py
python3 -I -B dual/proof.py --signed
python3 -I -B dual_new/proof.py --signed
python3 -I -B dual_new/proof_zero.py --signed
```

The seven checks must all report PASS. The first three test the constructions in B, C and D. The last four establish upper bounds in table order. All seven logs in this archive have been reproduced. The line and exterior upper bounds for B–D are 1.9998012703718211 and 0.9999999999999839186 respectively.

| Row | Lower check | Boxes including parents | Upper bound for the patch coefficient | Upper check | Weighted receivers |
| --- | --- | ---: | ---: | --- | ---: |
| A | [Arifuddin](https://github.com/Foundation-0/math0/tree/46ddfa8134799151ed3e362c7733efcd3458a4e8/teorth_c98a) | — | — | [dual](dual/nonnegative.log) | 84 |
| B | [signed8.json](logs/signed8-replay.log) | 2,051 | 0.9999999175141656515 | [dual](dual/signed.log) | 84 |
| C | [win.json](logs/replay.log) | 4,967 | 0.9999999258558397710 | [dual](dual_new/proof.log) | 74 |
| D | [trim.json](logs/trim.log) | 18,379 | 0.9999999975095453975 | [dual](dual_new/proofzero.log) | 69 |

The initial command downloads three pinned public inputs if absent and checks SHA-256 before use. For offline work put these files in the bundle root before running it.

* [Tiruviluamala's repository at 48557d0](https://github.com/theslyprofessor/no-three-in-line-c98a/tree/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df) supplies v96_c98a_record.dat and verify_c98a.py. The lower-bound checker imports this Python module for the table, geometry, line bounds, Machin bounds and inherited exterior calculation.
* [Arifuddin's repository at 46ddfa8](https://github.com/Foundation-0/math0/tree/46ddfa8134799151ed3e362c7733efcd3458a4e8/teorth_c98a) supplies certificate.json. The script makes a compact copy ar.json and checks its hash.

The eleven exterior angular maxima from [Alswek123](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/refinement.md) and [Kawane](https://doi.org/10.5281/zenodo.25248575) are inherited. The replay checks their scaling and does not recompute those eleven maxima. The exterior comes first, so removing the patch from its earlier sets can only help. The new angular and line calculations concern the three attached witnesses. The first row quotes the mass in #1137. See the separate checks below. No independent outside verification of the new results is claimed.

## Automated checks of the preceding constructions

The moving-edge checker also verifies the terminal patches in [Wright's #1119](https://github.com/teorth/optimizationproblems/pull/1119) and [Arifuddin's #1137](https://github.com/teorth/optimizationproblems/pull/1137). These checks were automated with OpenAI Codex. They use the submitted heights and directions and construct fresh subdivisions. The mass, limiting line bound and exterior scaling are checked as above. The exterior maxima are inherited. The box counts can differ from the submitters' counts.

| Input | Exact mass, rounded down | Boxes tested | Largest patch coefficient, rounded up |
| --- | ---: | ---: | ---: |
| [Devin Wright](logs/wright1119.log) | 1.568115642315932 | 1,107 | 0.9999996315802179599 |
| [Ahraz Arifuddin](logs/arifuddin1137.log) | 1.568116076893666 | 2,451 | 0.9999999870445703911 |

For Arifuddin, inputs.py already prepares ar.json. For Wright, extract only candidate.json from the [pinned archive](https://github.com/d3lefts/d3lefts/blob/7573062e87a1ffc93d0eda4b496ea5ffb09b6691/research/optimization-constants/2026-12-17/replays-j/98a.zip) as wright1119.json. Its SHA-256 must be f067cc2e0e8d4885081bc2c62ccdcc45a3951325b43ba7208771a3a76a66c00c. After the preparation and compilation above, run

```sh
python3 -I -B verify.py wright1119.json 3
python3 -I -B verify.py ar.json 3
```

## How the lower-bound checker works

The groups are listed in sweep order. Each row has the form $[i,j,a,b,e]$. The square has lower left corner $(32i+a,32j+b)/3072$ and side $1/3072$. Include its transpose when distinct. The height before the common scale $s$ is $1.00000073$ times the table height plus $e/10^5$. In the orientation array, codes 0 through 3 correspond to increasing $-x,x,-y,y$. The transpose exchanges the two coordinates. The controller checks the support against #1137, uses unit excesses only for the upstream geometry check, and checks the actual signed increments and final heights separately. The short-direction estimate uses the maximum positive excess over the whole enclosing block. Decreases can only help it.

The checker removes the patch from the base, restores completed groups at their final heights, and inserts the current group's moving prefix including its transpose where applicable. For each slope the negative corner terms use the branch selected at the centre of the receiver box, evaluated at the vertex with the moving edge still present. The majorant is convex and nonnegative. Its square integrates to a convex function of the receiver, so all four vertices suffice. See [the detailed argument](slow/README.md) and [Gu, sections 3 and 5](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/c9a9682a9bdf9cbc73a839953d35ef35eee84a81/no-three-in-line/PROOF.md).

In bounds.cpp coordinates have denominator $L=3072\cdot64$ and heights have denominator $U=10^{13}$. Rational slope breakpoints are sorted by exact cross products. On each interval the majorant has the form $(A+B/m)/(LU)$. Rounding both coefficients up to multiples of $2^{-40}$ increases this nonnegative expression for $m>0$. After squaring, round each of the three coefficients up to multiples of $2^{-48}$. The integration weights have denominator $F=2^{54}$. Round width and reciprocal difference upwards and use the lower logarithm for a negative mixed coefficient, the upper one otherwise. The pole coefficient must vanish next to zero.

For the logarithm, reduce the ratio $r$ by powers of two until $1\le r\le 2$. Put $t=(r-1)/(r+1)\le1/3$. Start with $v=\lfloor Ft\rfloor$ and iterate $v\gets\lfloor vt^2\rfloor$. The error in each scaled odd power is less than $9/8$ units. Dividing by the odd index and rounding down loses less than three units per term. Once $v=0$ the unscaled series tail in these units is less than $2/(1-1/9)$ before doubling. After $j$ terms, adding $6j+5$ units to the rounded lower estimate therefore gives an upper estimate for $F\log r$. The same procedure bounds $\log 2$.

The checker sums the integral upper bounds in units of $2^{-102}$ and compares them with $\lfloor 2^{102}\pi_{\rm lo}^2/(3s^2)\rfloor$. It uses checked products and sums for the large integers. Keep signed overflow trapping enabled. Each failed box is split into four. Reaching the subdivision limit without a proof fails the run. The driver checks that all active groups returned, the leaf counts agree and all three strict constraints hold.

The optional [serial Python implementation](slow/README.md) uses arbitrary-precision integers. Its included log is a **partial** cross-check of four groups, covering 132 boxes. The complete replays above use C++ for the patch integrals. The optional serial implementation covers B and C only.

In D, the zero list in trim.json gives zero-based group indices. The checker derives the same set from the exact heights in win.json. Each listed group has height exactly zero. This overrides its nominal fifth field, a placeholder that cancels the unscaled table entry before multiplying the base by lambda. The angular and mass computations use zero, including the full subtraction of the scaled base. For line loads the placeholder only increases the estimate. These squares remain outside the exterior. No receivers are tested in them.

The finer checker deep.cpp uses $L=3072\cdot 16384$. It computes the next odd power of $t$ by multiplying by $t$ twice, rounding down at each step. The error is below $(1+1/3)/(1-1/9)=3/2$ units, so the same three-unit allowance per divided term and the same tail bound apply.

## Upper bounds

The [dual argument](dual/README.md) is written for A and B. For C and D the corresponding scripts in dual_new pin the reordered win.json. Both use the absolute pre-scale heights as nonnegative variables. C uses every group. D omits the deleted groups from the test points, fixes their heights to zero, and takes the minimum of weighted coefficients over the 75 active coordinates. The formula for total mass subtracts the base mass of all 107 groups. The heights used to linearise the angular inequalities need not be feasible.

## Repeating the numerical search

The order search extends the backward peeling idea described by radon_spectrist in [rStation discussion 158](https://rstation.ai/r/no_three_in_line/posts/158) to four clock choices per group. At fixed heights the exact minimax rule is greedy. The discovery code alternates sampled versions of this step with linear programming. The joint optimisation is heuristic. Neither the floating-point search nor the plotting code is needed to verify the results.

Use NumPy and SciPy for this optional step. On macOS substitute -dynamiclib for -shared. Run from the bundle root after preparing inputs.

```sh
(cd order && c++ -std=c++17 -O3 -fPIC -shared slopes.cpp -o slopes.so && python3 search.py)
cd fit
c++ -std=c++17 -O3 -fPIC -shared move.cpp -o move.so
python3 opt.py ../ar.json initial 8 0.000004 7.65
python3 opt.py ../order/signed_best.json reordered 16 0.0000035 7.65
python3 zoom.py
python3 trim.py
```

The [order search](order/README.md) writes order/candidate.json. Its reference output is archived as order/signed_best.json and supplies the schedule for the second fit. The fits write fit/initial.json and fit/reordered.json. Small solver differences can change a fitted result. The D search uses target.json, a copy of dual_new/zero.json. Its initial zoom.json failed near an edge of group 69. The last step reduced the earlier group 62 by 566 units of 0.00001 and writes trim-candidate.json. The verified witnesses in the root are signed8.json, win.json and trim.json. Run python3 makefig.py there to regenerate maps.tex and pdflatex Peel98a.tex to build the note.

For the C and D dual searches, build true.cpp in dual_new using the compiler flags above with output true.so. Run python3 find_weights.py --signed and python3 find_zero.py --signed there. The archived inputs to the upper-bound checkers are signed.json and zero.json in that directory.

OpenAI Codex assisted with the argument, searches, verification code and note. The earlier order is from [Prellberg](https://github.com/teorth/optimizationproblems/pull/1116), retained by [Wright](https://github.com/teorth/optimizationproblems/pull/1119) and [Arifuddin](https://github.com/teorth/optimizationproblems/pull/1137).
