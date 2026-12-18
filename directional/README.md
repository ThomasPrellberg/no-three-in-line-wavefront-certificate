# Sweeping the last squares

Thomas Prellberg, Queen Mary University of London, 18 December 2026. The two-page note is in [Sweep98a.pdf](Sweep98a.pdf). This work was prepared with OpenAI Codex. No independent outside verification is claimed.

The proposed lower bound for the asymptotic no-three-in-line density is

    C98 >= 1284600327457781631104340656853 / 819200000000000000000000000000
         = 1.568115634103737342...

It exceeds the [exact endpoint in Wright's #1037](https://github.com/d3lefts/d3lefts/blob/b8fcbf6630ff5df658d1625fca9444e6c167b18b/research/optimization-constants/2026-12-17/replays-g/98a.zip) by $2.076010988519\ldots\times 10^{-6}$. The common starting point is [Tiruviluamala's #1074](https://github.com/teorth/optimizationproblems/pull/1074). Keep all 194 squares and their order in 107 groups. Change only the height in each group and the order of sites within it. No extra subdivision of the density is needed.

## What changes the bound

| Experiment | Lower bound, truncated | Calculation |
| --- | ---: | --- |
| Multiply the first 28 integer excesses by 17/10 and the rest by 24/25, rounding down | 1.5681137895312 | check.py |
| Fit all 107 excesses, still charging each whole group at once | 1.5681152058923 | check.py lp32.json |
| Fit excesses with a coordinate sweep inside each group | 1.5681156341037 | checkstripe.py |

With the same exterior, global scale, support and order, charging each whole group at once limits the mass to **less than 1.568115524** for any nonnegative choice of the 107 excess heights. The proof on page 2 uses 92 tangent inequalities. This comparison allows arbitrary real heights for the excesses.

A [second argument](upper/README.md) allows the entire terminal density to vary and permits arbitrary orders in which the charged terminal mass tends to its total along a sequence of receivers. Provided the fixed exterior comes first, the continuous angular test limits this larger family to **less than 1.56824512**. Both upper bounds concern specific sufficient tests. Neither bounds the no-three-in-line constant from above.

## Reproduce the checks

Use Python 3.10 or later, with assertions enabled. Run the following in the directional directory or the Sweep98a directory extracted from the ZIP archive. The checks use the Python standard library. The first script downloads the three upstream files from [commit 48557d0](https://github.com/theslyprofessor/no-three-in-line-c98a/tree/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df) and checks their SHA-256 digests. It falls back to curl if needed. For offline use, place verify_c98a.py, patch_c98a.json and v96_c98a_record.dat from that commit next to inputs.py before running it. The checker imports the pinned upstream Python code.

    python3 -I -B inputs.py
    python3 -I -B checkstripe.py
    python3 -I -B dual.py
    python3 -I -B example.py

The main checker uses three workers by default. For a serial run use `python3 -I -B checkstripe.py stripe.json 1`. The reference run tested 2,091 boxes, including boxes that were subdivided. The largest accepted patch coefficient was below 0.999999716, in group 52. The scaled line bound was below 1.999802. All decisions in these checks use integer or rational enclosures. The timers have no role in the tests.

The six exterior angular maxima of Alswek123 and five of Kawane are inherited. The checker verifies the scaled inequalities for all eleven, giving a maximum below 0.999999999999984. This replay does not regenerate the original exterior sweeps. The derivation also uses Prellberg's Theorem 2 and Gu's polygonal reduction.

The additional checks reproduce the two simpler constructions and the more general upper bound.

    python3 -I -B check.py
    python3 -I -B check.py lp32.json
    python3 -I -B upper/cap.py

See logs/ and upper/result.txt for outputs. To verify the distributed files, run `shasum -a 256 -c SHA256SUMS` from this directory. Compiling Sweep98a.tex requires a TeX installation including newtx and TikZ.

## Reading the certificates

All indices start at zero. In stripe.json, [i,j,a,b,e] denotes a square of side 1/3072 with lower left corner (32i+a,32j+b)/3072 and excess e/100000 before applying the last global scale. Include its transpose when distinct. The orientation codes 0, 1, 2, 3 give increasing order of -x, x, -y, y respectively. On a distinct transpose exchange x and y. Each diagonal square receives one clock. For a test box, drop both the base height and the excess on the strip that comes strictly after that box and on the corresponding mirror strip. The box subdivision tightens the angular enclosure without changing the density.

In dual8.json each [k,u,v,z] gives a test point in group k at relative coordinates (u/8,v/8) and positive integer weight z. The tangent is taken at the heights in lp32.json. Boundary tests are limits from the interior. The dual checker implements its own slope integration and bounds logarithms by rational series. The example at the north-east corner of group 20 also serves as a negative control. Reversing the clock there and on its transpose makes the limiting coefficient exceed 1.0005554.

## Optional numerical search

These programs require NumPy, SciPy with HiGHS, and a C++17 compiler. Run inputs.py first. From experiments/ use the following commands, replacing -shared by -dynamiclib on macOS.

    c++ -std=c++17 -O3 -fPIC -shared stripe.cpp -o stripe.so
    python3 discover.py
    c++ -std=c++17 -O3 -fPIC -shared slope.cpp -o slope.so
    python3 plane.py
    python3 genprices.py

The first search chooses the direction with the smallest estimated worst corner risk in each group at the original heights. For fixed directions it iterates linear programmes, adding tangent inequalities at boxes that still fail the numerical test. The output is experiments/search-candidate.json. From the parent directory check it with `python3 -I -B checkstripe.py experiments/search-candidate.json`. The other two scripts search for whole-group heights and for dual weights at the archived lp32.json reference point. They write their candidates under experiments/. Results can vary with the numerical solver. Only the exact checks are used in the proof.

## Sources and credit

- Thomas Prellberg, [A discrete wavefront construction for the no-three-in-line problem](https://arxiv.org/abs/2612.12629v1), Theorem 2, and [rescaling](https://github.com/teorth/optimizationproblems/pull/1023).
- Alswek123, [96 by 96 sweep and six-level exterior bounds](https://github.com/Alswek123/no-three-in-line-ordered-sweeps/blob/6f3ba42d80ff699ed89c235f805bc44698fad0d1/refinement.md).
- Alex Gu, [polygonal reduction and convex angular enclosure](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/c9a9682a9bdf9cbc73a839953d35ef35eee84a81/no-three-in-line/PROOF.md), sections 3 and 5.
- Reid Ryo Kawane, [tail optimisation, revised table and five-level exterior bounds](https://doi.org/10.5281/zenodo.25248575).
- Nakul Tiruviluamala, [ordered terminal groups, later base subtraction and exact checker](https://github.com/theslyprofessor/no-three-in-line-c98a/tree/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df). Both lower-bound checkers call the unchanged upstream routines for line loads and angular enclosures.
- Devin Wright, [refinement of the last square](https://github.com/teorth/optimizationproblems/pull/1037), used for comparison.
