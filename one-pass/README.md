# A one-pass finish for the no-three-in-line sweep

Thomas Prellberg · 16 December 2026 · [Two-page note](OnePass98a.pdf) · [LaTeX](OnePass98a.tex) · [Download all files](../OnePass98a.zip)

The proposed lower bound for the liminf is 1849819204062653201/1179648000000000000 > 1.5681111688. It uses the published 96 by 96 table and continuous angular bounds before the final rectangle. All sites in the new rectangle have mass 1/n. Its narrower width allows a single sweep in order of increasing x+y.

## Reproduce the new calculation

In this directory run the following with Python 3.10 or later. Only the standard library is needed. The optional argument gives the number of worker processes and defaults to one.

    python3 -I -B -W error check.py 4

Compare the console output with replay.txt. The integer and rational checks are active even with assertions disabled. Inputs can be checked with shasum -a 256 -c SHA256SUMS.

The program pins both table digests, checks the support of the changes and the clock, recomputes the short-direction line loads, checks the capacity for all remaining directions and verifies the scaling of the old angular bounds. It proves 32 new bounds for the full angular integrals via 192 rectangles, 768 vertex evaluations and four slope charts per vertex. Each logarithm is bounded using a rational series. It then checks the 32 inequalities for the new sweep, the exact mass and the gain relative to Wright.

The new geometry was also checked with Kawane's second chord implementation using the same input and modified rectangle. Two negative tests on the supplied program rejected a decrease of the first strip bound from 996602 to 996601 and an increase of the excess height to 1.

## Scope

The six original angular maxima from Alswek123 and the five tail maxima from Kawane are inputs to check.py. The full angular sweeps were not rerun here. The proof uses their upper bounds together with the ordered-sweep theorem and the polygonal reduction. It does not require earlier polynomial or parity certificates for the terminal patch. I used OpenAI Codex to explore the geometry, develop the argument, write and test the checker and prepare the note. The new result awaits independent verification.

## Inputs and attribution

- Thomas Prellberg, [A discrete wavefront construction for the no-three-in-line problem](https://arxiv.org/abs/2612.12629v1), Theorem 2.
- Alswek123, [The 96 by 96 sweep](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/refinement.md). Original height and clock file [v96.dat](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/v96.dat) and [six-level transcript](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/angular96.txt).
- Alex Gu, [A lower bound for the no-three-in-line constant](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/c9a9682a9bdf9cbc73a839953d35ef35eee84a81/no-three-in-line/PROOF.md), especially sections 3 to 6. The full-chord convex bound and half-chord identity are Gu's.
- Reid Ryo Kawane, [tail optimisation and geometric verifier](https://doi.org/10.5281/zenodo.25248575), sections 2 to 5. The included v96_c98a_record.dat is the unmodified data file from the Kawane source bundle preserved in Wright's archive below, credited there under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The auxiliary before.txt lists the old upper-triangular entries (i, j, integer height) at the 157 changed pairs for checking the original input hash.
- Devin Wright, [Polynomial refinement of the final parity-wave patch](https://github.com/d3lefts/d3lefts/tree/06c132e95154ca670a46476efb9cfa8fd3897c1c/research/no-three-in-line/2026-12-15), for the previous bound and comparison. The nested archive kawane-source.zip has SHA-256 40981babd20eceb4f47e77527ae706db5159ce365f1dffc61cb973ef62b5bc8d.
- [Catalogue entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html). The catalogue entry is subject to change.
