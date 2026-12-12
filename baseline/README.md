# Version 1.0 · 11 December 2026 · 1.56010135

This directory preserves the first calculation at $K=3.28986$.
The [current certificate](../target/README.md) for **1.56400215** uses the
same `h.in`, `t.in` and `lines.py` with the tighter cutoff $K=3.27347$.
For the current calculation run `python3 target/check.py --archive` from
the repository root.

The only external mathematical input is Theorem 2 of T. Prellberg,
A discrete wavefront construction for the no-three-in-line problem
([arXiv:2612.12629v1](https://arxiv.org/abs/2612.12629v1)). See [the original note](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/blob/4484667001fc1735b639f91b60df1b3fec708551/manuscript/Sweep.pdf) for the proof,
including the passage from this continuous calculation to the lattice.

## Reproducing version 1.0

Run the following from this directory or from a fresh extraction of [the original check.zip](https://raw.githubusercontent.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/4484667001fc1735b639f91b60df1b3fec708551/check.zip),
with Python 3.8 or later and a GCC or Clang C++17 compiler supporting
signed __int128. Use a 64-bit platform. No third-party Python package
is required. Assertions are part of the checks. Do not use -DNDEBUG
or python -O. Keep the input files and source byte-for-byte unchanged.

    python3 lines.py
    c++ -O3 -std=c++17 release.cpp -o release
    python3 verify.py --jobs 4

The last command is the expensive one. It runs the angular bounds on
all 802 positive cells up to transposition. A complete fresh calculation
must end with ANGULAR PASS. The directory results/ holds one file per
completed cell. The same command resumes after interruption, trusting
the files already there after structural checks. Start with an empty
results directory for an independent replay. Use --report to check
progress. For K disjoint shards give --count K --shard i for each
0 <= i < K. Collect all resulting text files into a common results/
directory, then run python3 verify.py --report. The cell work varies
widely. The driver checks the SHA-256 hashes of release.cpp, h.in
and t.in. It assumes that the executable was built from this source.

    python3 verify.py --archive

This quick check reads certificate.txt, without calling the C++ code.
It verifies the exact mass, directions and scaling arithmetic, the list
of cells, the subdivision counts, full area and absence of undecided
leaves. Only a fresh replay checks the angular enclosures themselves.

## Data and records

h.in is a symmetric 40 by 40 array with denominator 10^7. t.in is the
symmetric 41 by 41 array of nodal corrections with denominator 10^8.
The first index is the x index, increasing from zero. lines.py checks
the arrays and proves the finite line and scaling inequalities by
rational arithmetic. The C++ program uses the names M, A, H, S for
the side in integer units, units per cell, density denominator and
clock denominator respectively. These are local program names.

Each line of certificate.txt is the output of ./release X Y 65536,
ordered by (i,j) with i <= j, X = 65536 i and Y = 65536 j. It gives
X, Y, side, accepted area, undecided area, a decimal diagnostic of
the largest accepted enclosure, and tested/accepted counts at each
successive depth starting at zero. The decimal is never used in
the decision. The data are aggregate logs, not individual leaf bounds.
A complete replay writes replayed.txt and compares every integer field
against certificate.txt when the latter is present.
The last digits of the diagnostic can depend on the compiler.

## Optional checks

    c++ -O2 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all audit.cpp -o audit
    ./audit

audit.cpp tests horizontal edge accumulation against direct evaluation
and compares the abbreviated generation of edges with explicit clipping
and cancellation on 73 uniform grids. It reuses some of the verifier's
functions. This is a diagnostic, not a second proof. A warning about
the renamed, unused main function in this optional harness is harmless.
audit.log records a run. No sanitizer is needed for the main verifier.

## Typesetting the original note

In a checkout of [v1.0](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551), run `pdflatex Sweep.tex` twice in `manuscript/`. This embeds
the original supplement, whose SHA-256 is
`832c926fa9f05f42ef1d8f89e203a3ba346f615f1d4720e5339a9c199e65971c`.
