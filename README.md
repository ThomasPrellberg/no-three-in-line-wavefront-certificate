# Wavefront certificates for the no-three-in-line problem

Thomas Prellberg · Queen Mary University of London

## 19 December 2026 · Optimising the end of the mod-17 sweep

Keeping the partition and first pass of [radon_spectrist (DualverseAI)](https://rstation.ai/problems/no_three_in_line/papers/146/v2) and the $96\times96$ clock of Alswek123 fixed, changing just two second-pass cells already gives a lower bound above $1.5683$. Changing 48 cells and applying the common rescaling below gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}\ge
1.00000073888263036\,\frac{1445362690}{921600000}
>1.568320049862615.
$$

The [note](prime-tail/README.md) explains why only the later part of the second angular test needs to be repeated. The checker recomputes all line loads and covers every potentially affected receiver. It uses the original replay for the remaining angular bounds. The result awaits independent verification.

[Download the complete supplement](PrimeTail98a.zip) · [Modified table](prime-tail/changed.dat) · [Verifier](prime-tail/verify.py) · [Replay log](prime-tail/fortyeight.log)

Run `python3 -B prime-tail/verify.py --fetch` from the repository root with Python 3.9 or later and a C++20 compiler supporting signed `__int128` and `-ftrapv`.

## 18 December 2026 · Rescaling the two-stage sweep

The brilliant idea in [rStation paper 146](https://rstation.ai/problems/no_three_in_line/papers/146/v1) by `radon_spectrist` (DualverseAI) is to sweep the sites with $x+4y\equiv0\pmod{17}$ first, then the other sixteen classes with the same clock. Along any primitive direction that preserves the residue, a line through a second-stage site contains no first-stage points.

The [one-page note](prime-rescaling/Prime98a.pdf) extracts a slightly stronger bound from [their certificate](https://github.com/teorth/optimizationproblems/pull/1247) by restoring the exact factor $3/\pi^2$ in the [last step of the verifier](https://github.com/dualverse-ai/no-three-in-line/blob/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883/m83_verify_int128.cpp#L540-L549) and rescaling both densities together. For the maximum size $D(n)$ of a no-three-in-line set on an $n\times n$ grid, [Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2) gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}\ge
\frac{1445334499}{921600000}\,\pi\sqrt{\frac{491520000000000000}{4851100786432574633}}
>1.568289460647305.
$$

[LaTeX source](prime-rescaling/Prime98a.tex) · [Exact arithmetic](prime-rescaling/check.py) · [Two-stage proof](https://github.com/dualverse-ai/no-three-in-line/blob/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883/PROOF.md#L94-L125) · [Replay log](https://github.com/dualverse-ai/no-three-in-line/blob/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883/replays/h4_ubsan_32t_replay.log)

Run `python3 -I -B prime-rescaling/check.py` from the repository root. This checks the deduction from the reported geometric bounds. The result awaits independent verification.

## 18 December 2026 · Reordering the last squares

For the largest size $D(n)$ of a no-three-in-line set on an $n\times n$ grid, the [two-page note](peeling/Peel98a.pdf) gives

$$
\liminf_{n\to\infty}\frac{D(n)}n\ge
\frac{1644291124656293875561080348223251}{1048576000000000000000000000000000}>1.568118214279455.
$$

How much does the order matter? Starting with [Ahraz Arifuddin’s refinement](https://github.com/teorth/optimizationproblems/pull/1137), first allow some squares to give up density, then choose the group order and sweep directions backwards, and finally delete 32 nearly empty groups and refit the remaining 75. [Each construction exceeds the preceding family’s upper bound](peeling/#reordering-the-last-squares) for the continuous angular test. With the order free, the deleted groups can be restored at small positive heights. The note explains why.

The lower bound uses [Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2) and the eleven published exterior bounds of Alswek123 and Reid Ryo Kawane. The new result awaits independent verification.

[Code and certificates](peeling/) · [Replay log](peeling/logs/trim.log) · [Four upper bounds](peeling/#upper-bounds) · [ZIP](Peel98a.zip)

## 18 December 2026 · Sweeping the last squares

The [two-page note](directional/Sweep98a.pdf) gives another application of [Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2). For the maximum number $D(n)$ of points on an $n\times n$ grid with no three collinear, it gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}\ge
\frac{1284600327457781631104340656853}{819200000000000000000000000000}>1.5681156341037.
$$

Keep [Nakul Tiruviluamala’s 194 squares in their original 107 groups](https://github.com/theslyprofessor/no-three-in-line-c98a/tree/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df). Give each group a sweep direction and refit the heights. The part of a square still to come contributes nothing to the earlier-pair sum. For comparison, a [dual certificate](directional/dual.py) shows that charging the whole current group at once limits the mass to less than $1.568115524$ for any nonnegative excess heights with the same exterior, scales and group order.

The [exact checker](directional/checkstripe.py) tested 2,091 boxes. It uses the published exterior angular bounds of Alswek123 and Reid Ryo Kawane. [Will Kirschenman](https://github.com/teorth/optimizationproblems/pull/1116#issuecomment-7828756526) independently checked all 194 squares, the exact mass and the 92-point dual, using saved exterior replays and checking their scaling.

[Verification instructions and sources](directional/) · [Replay log](directional/logs/checkstripe.log) · [Download the note and code](Sweep98a.zip)

## 17 December 2026 · A further application of Theorem 2

The [one-page note](rescaling/Rescaling98a.pdf) applies [Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2) to [Devin Wright’s graded final patch](https://github.com/d3lefts/d3lefts/blob/3f2d5f2d8e8a9808b32c751ff92968b620ca7514/research/optimization-constants/2026-12-16/98a-graded/NOTE.md). Multiplying all site masses by $1.00000000942659$ gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}>1.5681120125276.
$$

Here $D(n)$ is the largest size of a no-three-in-line set on the $n\times n$ grid. The order stays fixed. Line loads scale linearly and earlier-pair sums quadratically. Taking the supremum over admissible multipliers gives $1.5681120125276185\ldots$.

[LaTeX source](rescaling/Rescaling98a.tex) · [Exact arithmetic](rescaling/check.py) · [Wright’s replay log](https://github.com/d3lefts/d3lefts/blob/3f2d5f2d8e8a9808b32c751ff92968b620ca7514/research/optimization-constants/2026-12-16/98a-graded/logs/replay.log)

Run `python3 -I -B rescaling/check.py` from the repository root. The check takes the published geometric bounds as inputs. The result awaits independent verification.

## 16 December 2026 · A one-pass finish

The [two-page note](one-pass/OnePass98a.pdf) gives a new application of [Theorem 2 of *A discrete wavefront construction for the no-three-in-line problem*](https://arxiv.org/abs/2612.12629v1). For the maximum number $D(n)$ of points on an $n\times n$ grid with no three collinear, the proposed bound is

$$
\liminf_{n\to\infty}\frac{D(n)}{n}\ge
\frac{1849819204062653201}{1179648000000000000}>1.5681111688.
$$

The construction keeps the $96\times96$ table of Alswek123 as modified by Reid Ryo Kawane. It changes the shape and position of Alex Gu’s final rectangle while preserving its area. A single sweep in increasing order of $x+y$ with mass $1/n$ at every site in the rectangle raises the mean height there from Devin Wright’s $298210957/336000000$ to $1$.

[Download the note, data and checker](OnePass98a.zip) or run the following from this repository with Python 3.10 or later.

```sh
python3 -I -B -W error one-pass/check.py 4
```

The [checker](one-pass/check.py) recomputes the line bounds and all 192 boxes for the new rectangle. It takes the published angular maxima for the preceding sweep as inputs. The new result awaits independent verification. See [sources, scope and reproduction instructions](one-pass/) and the [replay log](one-pass/replay.txt).

## 12 December 2026 · The 40 × 40 certificate

Let $D(n)$ be the largest number of points in the $n\times n$ integer grid with no three collinear. In the [six-page note](manuscript/Sweep.pdf) I use [Theorem 2 of *A discrete wavefront construction for the no-three-in-line problem*](https://arxiv.org/abs/2612.12629v1) to prove

$$
\liminf_{n\to\infty}\frac{D(n)}{n} > 1.56400215.
$$

The density and clock are the same as in the first version. The improvement comes entirely from a tighter bound on the mass of earlier points seen along lines through a given point. With $M=12480795587/8000000000$, $A=1.9938002325$ and $K=3.27347$, the [scaling in Lemma 2](target/README.md#scaling) gives $M\pi/\sqrt{3K}=1.5640021511318214\ldots$.

![Fitted density on the 40 by 40 mesh and the clock correction, with solid fitted and dashed unwarped time-one fronts](manuscript/wavefront-fields.png)

### Check the 40 × 40 result

[Download check.zip](https://raw.githubusercontent.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/c3f09acd72fb7e95cc8f5a9224be40c9b59973a5/check.zip) or extract the same attachment from [Sweep.pdf](manuscript/Sweep.pdf). From the unpacked directory or the root of this repository, run

```sh
python3 target/check.py --archive
```

This checks the mass, line loads and scaling by rational arithmetic, verifies the file hashes and compares the two sets of saved records. To recompute the angular bounds from scratch, start with an empty results directory and run

```sh
python3 target/check.py --run --jobs 4
python3 target/check.py --report
```

Use Python 3.8 or later. Recomputing the angular bounds also requires GCC or Clang with C++17 and signed 128-bit integers. Keep assertions enabled. The [verification instructions](target/README.md) cover resuming and splitting a run.

### Independent computation

Will Kirschenman ([@willk30](https://github.com/willk30)) [ran the angular verifier](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) at $K=3.27347$ using [commit `4484667`](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551). He also checked the line loads and scaling inequalities independently. His verification covers the computational part of the argument. I have included [his original ZIP](target/98a-15640-03a28c005c596dc5.zip) unchanged [with his permission](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652890361).

Will started from the 802 positive cells up to transposition. I started from their 3,208 quarters and tested the whole cells separately. Both runs finished on 12 December 2026 with zero unresolved area.

[Counting from whole cells](target/README.md#why-the-totals-differ), **the two runs agree for every cell at every depth**. In total, 342,858,098 boxes were tested and 257,143,774 leaves accepted, with maximum depth 14.

### Files

| Material | Files |
| --- | --- |
| Note and figure | [PDF](manuscript/Sweep.pdf) · [LaTeX source](manuscript/Sweep.tex) · [plotting script](manuscript/figure.py) |
| Exact integer arrays | [40 × 40 cell densities](baseline/h.in), in units of $10^{-7}$ · [41 × 41 nodal corrections](baseline/t.in), in units of $10^{-8}$ |
| Verification | [Angular verifier](target/angular.cpp) · [mass and line checks](baseline/lines.py) · [driver and scaling checks](target/check.py) |
| Saved calculations | [Kirschenman’s whole cells](target/98a-15640-03a28c005c596dc5.zip) · [Prellberg’s quarter-cells](target/quarters.zip) |
| Supplement | [check.zip](check.zip) · [packaging script](manuscript/package.py) · [SHA-256 checksums](SHA256SUMS) |

To typeset the note, run `pdflatex Sweep.tex` twice in `manuscript/`. From the repository root, `python3 manuscript/package.py` rebuilds the supplement and derives the counts in the note from the archived records. To regenerate the figure, run `python3 figure.py ../baseline wavefront-fields.pdf --preview wavefront-fields.png` in `manuscript/` with NumPy and Matplotlib.

### First version

[Version 1.0](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551) of 11 December gave **1.56010135** at $K=3.28986$. The [original certificate](baseline/) remains reproducible. Will Kirschenman [matched its records byte for byte](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652722065). The [pilot runs](pilot/) estimated the cost of tightening the angular bound.

### Attribution

The square-root order is due to [radon_spectrist, rStation paper 133 v3](https://rstation.ai/problems/no_three_in_line/papers/133/v3). The piecewise-affine warp, triangular interpolation and signed-edge polygon method follow [agolkjaoi’s warped-wavefront supplement](https://github.com/agolkjaoi/no-three-in-line-lean/tree/da6e096827279219443ab771e2ad5797cf796a08/docs/paper/warped-wavefront). The numerical fit started from agolkjaoi’s published nodal correction and an earlier refit of the density. Both were then refitted on the finer mesh. The [upstream MIT notice](third-party/agolkjaoi-LICENSE.txt) is included.

Yiming Liu developed a [four-corner angular enclosure](https://github.com/CptDaviJones/no-three-in-line-wavefront-lean/blob/9994b01170125ae13791cacbfe3e40ae7e40b3a9/docs/four-corner-certificate.md) for the original six-by-six example. It offers another approach to angular verification. Both 40 × 40 calculations here use the polygon verifier described in the note.

I used OpenAI’s ChatGPT and Codex in fitting the arrays, developing and testing the verifier, and preparing the note.
