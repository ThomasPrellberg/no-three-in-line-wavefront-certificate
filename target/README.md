# Target coefficient 1.564

**Status: the complete angular calculation is outstanding.** This directory runs the fixed 40 by 40 example at the stricter bound K = 327347/100000. It uses the baseline table, clock and geometric enclosure. The only change in angular.cpp relative to ../baseline/release.cpp is the acceptance numerator 328986 → 327347. Every accepted region encloses the continuum of roots and directions as in the baseline proof.

Write M = 12480795587/8000000000 and A = 797520093/400000000. The target c = 391/250 satisfies cA < 2M and 3Kc² < π²M². The Python driver verifies these two inequalities by rational arithmetic, using the baseline proof's rational lower bound for π. Hence a complete angular pass and Theorem 2 of [Prellberg (2026)](https://arxiv.org/abs/2612.12629) give a coefficient strictly greater than c by uniform rescaling with slack. Successful tests on a subset of the roots establish only local coverage.

## Reproduction

Use Python 3.8+ and a GCC or Clang C++17 compiler supporting signed 128-bit integers. The driver checks the source and input hashes, then recompiles the angular program in a temporary directory per run. The CXX environment variable can select the compiler. Run commands from this directory or invoke check.py by its path. Set --out to the same results root for shards, or merge their target-specific record directories before reporting.

    python3 check.py --smoke
    python3 check.py --run --jobs 4
    python3 check.py --report

The smoke checks the rational prerequisites and covers one deliberately easy positive cell; it saves no coverage records. The global report exits with status 2 until all 802 representative positive cells have been covered, 0 on complete coverage. A successful worker or shard can exit 0 before a full proof has been obtained. Hardware errors, unresolved leaves or broken assertions in workers cause that tile to fail. A completed run produces independent records atomically; restart with the same arguments.

For an HPC array of 64 tasks on a shared filesystem, set each task's --shard to its zero-based index:

    python3 check.py --run --count 64 --shard 0 --jobs 1 --out /path/to/results

Each task uses the same sorted task list and takes its index modulo 64 before checking for completed work. If one cell becomes the bottleneck, stop that job and process its dyadic subtiles in a separate job array. For example:

    python3 check.py --run --cell 34,38 --split-depth 3 --count 16 --shard 0 --out /path/to/results

Run shards 0 through 15. This covers the cell by 64 equal squares. A coarse tile certified earlier also covers its descendants. Conversely, certification of all four children covers their parent. The global report checks that recursion for all 802 cells; overlapping parent/child records cannot double the covered area. The table and clock are invariant under x/y transposition, so a successful check of the upper half of the positive cells suffices with the diagonal cells checked in full.

## Certificate records

Records are small JSON files under `runs/K327347-<digest>/` (or the root selected by --out). The digest binds the target threshold, coefficient, both input hashes, source hash and exact line-checker hash. A record gives this digest, the tile [x,y,side] in ticks, the exact worker output and the measured elapsed seconds. The worker output gives x, y, side, accepted and unresolved areas, a rounded upper estimate for diagnostics, and tested/accepted counts by depth. The driver checks zero unresolved area, the per-depth quadrisection identities and complete coverage. It trusts cached geometric calculations as supplied. Independent replay starts with an empty --out directory. The 1.5601 archived records belong to the baseline only.
