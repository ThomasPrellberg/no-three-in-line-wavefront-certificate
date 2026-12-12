# A wavefront certificate for the no-three-in-line problem

Thomas Prellberg · Queen Mary University of London · Updated 12 December 2026

Let $D(n)$ be the maximum number of points in the $n\times n$ integer grid with no three collinear. The [six-page note of 11 December](manuscript/Sweep.pdf) proves $\liminf_{n\to\infty} D(n)/n > 1.56010135$ using Theorem 2 of [*A discrete wavefront construction for the no-three-in-line problem*](https://arxiv.org/abs/2612.12629v1).

**Update, 12 December.** Will Kirschenman ([@willk30](https://github.com/willk30)) [completed the angular calculation](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) at $K=3.27347$ for all 802 representative cells. With the same density and clock, [rescaling as in Lemma 2 of the note](target/README.md) gives $\liminf_{n\to\infty} D(n)/n > 1.56400215$. My own run at this cutoff is still in progress.

![Fitted density on the 40 by 40 mesh and the clock correction, with solid fitted and dashed unwarped time-one fronts](manuscript/wavefront-fields.png)

## Original proof and certificate

| Material | Files |
| --- | --- |
| Note and figure | [PDF](manuscript/Sweep.pdf) · [LaTeX source](manuscript/Sweep.tex) · [plotting script](manuscript/figure.py) |
| Exact integer arrays | [40 × 40 cell densities](baseline/h.in), in units of $10^{-7}$ · [41 × 41 nodal corrections](baseline/t.in), in units of $10^{-8}$ |
| Verification | [Angular verifier](baseline/release.cpp) · [line and mass checks](baseline/lines.py) · [driver](baseline/verify.py) · [complete per-cell records](baseline/certificate.txt) |
| Archived supplement | [Download check.zip](https://raw.githubusercontent.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/3dadb9b0ef3a57fd300e274e4427040efda97e04/check.zip) · [browse the files](baseline/) |

The PDF also embeds the original `check.zip`. Its SHA-256 is `832c926fa9f05f42ef1d8f89e203a3ba346f615f1d4720e5339a9c199e65971c`.

### Reproduction

From a fresh clone, check the archived counts and exact line and mass arithmetic with

```sh
cd baseline
python3 verify.py --archive
```

To recompute the angular bounds on all 802 representative cells, run the following in the same directory, with Python 3.8 or later and GCC or Clang supporting signed 128-bit integers. Keep assertions enabled.

```sh
c++ -O3 -std=c++17 release.cpp -o release
python3 verify.py --jobs 4
```

The [verification instructions](baseline/README.md) describe sharding and resuming a calculation. To typeset the note, run `pdflatex Sweep.tex` twice in `manuscript/`. The supplied figure can be regenerated there with `python3 figure.py ../baseline wavefront-fields.pdf --preview wavefront-fields.png` (NumPy and Matplotlib).

## Independent computational verification

Will Kirschenman ([@willk30](https://github.com/willk30)) ran both verifiers from empty results directories at [commit `4484667`](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551). He also checked the line loads and scaling inequalities independently. His checks cover the computational part of the argument. The probabilistic theorem is a separate input.

| Angular cutoff | Boxes tested | Accepted leaves | Result |
| --- | ---: | ---: | --- |
| $3.28986$ | 32,161,866 | 24,121,600 | [Byte-for-byte match](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652722065) with `baseline/certificate.txt` |
| $3.27347$ | 342,858,098 | 257,143,774 | [All 802 cells passed](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) with zero unresolved area |

I have archived [Will's original ZIP](target/98a-15640-03a28c005c596dc5.zip) unchanged [with his permission](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652890361). The [instructions](target/README.md) explain how to check the records or repeat the calculation. The [pilot runs](pilot/) estimated the cost of the tighter check.

## Attribution

The square-root order is due to [radon_spectrist, rStation paper 133 v3](https://rstation.ai/problems/no_three_in_line/papers/133/v3). The piecewise-affine warp, triangular interpolation and signed-edge polygon method follow [agolkjaoi’s warped-wavefront supplement](https://github.com/agolkjaoi/no-three-in-line-lean/tree/da6e096827279219443ab771e2ad5797cf796a08/docs/paper/warped-wavefront). The numerical fit started from agolkjaoi’s published nodal correction and an earlier refit of the density. Both were then refitted on the finer mesh. The [upstream MIT notice](third-party/agolkjaoi-LICENSE.txt) is included.

Yiming Liu developed a [four-corner angular enclosure](https://github.com/CptDaviJones/no-three-in-line-wavefront-lean/blob/9994b01170125ae13791cacbfe3e40ae7e40b3a9/docs/four-corner-certificate.md) for the original six-by-six example. It offers another approach to angular verification. Both 40 × 40 calculations here use the polygon verifier described in the note.

I used OpenAI’s ChatGPT and Codex in fitting the arrays, developing and testing the verifier, and preparing the note.
