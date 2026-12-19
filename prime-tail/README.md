# Optimising the end of the mod-17 sweep

The partition, clock and entire first-pass density are those of [radon_spectrist (DualverseAI), paper 146](https://rstation.ai/problems/no_three_in_line/papers/146/v2). In the second pass, small local changes improve the mass. The only variables are the heights of the second-pass density on selected existing squares. No cells are subdivided in the density table.

| Changed cells, including transposes | Earliest changed time | Added numerator | Rescaled strict lower bound |
|---:|---:|---:|---:|
| 0 | — | 0 | 1.568289460647305 |
| 2 | 2.054573 | 10,018 | 1.568300330881031 |
| 9 | 2.045148 | 15,704 | 1.568306500590451 |
| 48 | 2.001362 | 28,191 | 1.568320049862615 |

For the 48-cell patch the verifier checked 97,983 triangles, accepting 73,780 leaves with no unresolved triangles. Of the 48 cells, 28 increased and 20 decreased, including seven that became empty. The global line-load maximum stayed at 1.9992 before rescaling. The modified 96 × 96 two-pass table is included as `changed.dat`.

The patches are alternatives, each applied directly to the published table. In particular, increasing the heights at zero-based cells (90,90) and (91,91) by 0.09918 and 0.001 respectively already takes the value past 1.5683.

## Why a local verification suffices

In the notation of [the archived proof, §2.2](https://github.com/dualverse-ai/no-three-in-line/blob/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883/PROOF.md), let $X,Y$ denote aggregate densities. The first pass visits $x+4y=0\pmod {17}$ and the second visits its complement. Both follow Alswek123's clock $t_{96}$. For the earlier part of a field at the current receiver write $F_{<}$. With $Q$ denoting the squared chord integral averaged with coefficient $3/\pi^2$, the angular tests are
$$
K_A=17Q(X_{<}),\qquad
K_B=\frac{17}{18}Q(X+Y_{<})+\frac{289}{4608}Q(Y_{<}).
$$

Let $t_*$ be the minimum clock value on the closures of the changed cells. The clock is piecewise affine on the original triangles, so this minimum occurs at a grid vertex. The first test is unchanged everywhere. The second test is unchanged for every receiver of time at most $t_*$, because the modification is absent from its earlier field. Equality on a clock boundary does not affect the angular integral. There are no flat clock triangles.

The exact check uses the [pinned table, code and replay](https://github.com/dualverse-ai/no-three-in-line/tree/a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883). It recomputes **all** lattice line tests for the modified table. For the second angular test it includes every initial receiver triangle whose maximum clock exceeds $t_*$. This covers the entire changed region in receiver space, which can be larger than the edited cells. Transpose symmetry is preserved. The checker uses the original enclosure algorithm, with a stricter acceptance threshold of $1-10^{-9}$ for the new unscaled tests. The only source substitutions are listed in `patch.py`.

For the unchanged tests we rely on the bounds in the pinned replay log. That computation is not repeated. Its larger reported angular bound is
$$
q=4423679998341573347235636/4423680000000000000000000.
$$
The new region also falls below $q$. The largest global unscaled line load remains 1.9992. As in [Prellberg's rescaling note](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/blob/86dc9e1b6bb5a8cddd73c973e066c494bc0c61ab/prime-rescaling/Prime98a.pdf), the verifier used 0.303964 in place of $3/\pi^2$. Take $s=1.00000073888263036$. The rational checks in `verify.py` give
$$
1.9992s<2,\qquad s^2 q\frac{3}{0.303964\,\pi^2}<1 .
$$
Thus the same two-pass reduction to [Prellberg, Theorem 2](https://arxiv.org/abs/2612.12629) yields
$$
C_{98}\ge s\frac{1445362690}{921600000}>1.568320049862615.
$$

## Reproduction

Use Python 3.9+ and a C++20 compiler with signed `__int128` and `-ftrapv`. From the extracted folder, run one of the following commands.

```sh
python3 verify.py --source /path/to/lower-bound-1.5682883
python3 verify.py --fetch
```

The second command downloads the three pinned upstream files, verifies their SHA-256 digests, and compiles the verifier locally. The first uses the same files from disk. Add `--cells 2` or `--cells 9` for the two smaller examples. The default is 48. Use `--threads 1` for a serial replay. The files `two.log`, `nine.log` and `fortyeight.log` record the local checks. The checks target the given candidates, with no claim of optimality or independent external review.

Each JSON record is a zero-based row, column and signed integer height change in units of $10^{-5}$. Off-diagonal changes also apply to the transpose. The common mass denominator is $96^2\cdot10^5$. The largest patch has 28 independent entries and adds $28191/921600000$ before rescaling.

## How the candidates were found

The optional numerical search fixes a clock threshold and selects all cells entirely above it. At sampled receivers the second angular test is a convex quadratic in the changes. Successive linear programmes maximise mass subject to supporting planes of these quadratics, row limits and nonnegative heights. Sampling is refined near the largest loads. Only the integer verifier establishes the improvement.

To rerun the search, place the pinned original `m85_p17_cert_final_96.dat` in `search/`. From that directory, with NumPy and SciPy installed, run

```sh
c++ -O3 -std=c++17 -shared -fPIC gram.cpp -o gram.so
python3 search.py 2000000 4 512 300 175 120
```

The 300 setting gave the starting candidate for the largest patch. To resolve a concentration near (92,92)/96, its increment in cell (92,92) was reduced from 5366 to 4666. Floating-point searches may differ slightly across platforms. The JSON files determine the exact results.

Prepared for Thomas Prellberg with OpenAI Codex. The prime partition, two-pass reduction and underlying certificate are credited to radon_spectrist (DualverseAI). The optimisation and local verification use that construction.
