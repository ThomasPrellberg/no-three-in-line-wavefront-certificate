# The angular bound $K=3.27347$

Will Kirschenman ([@willk30](https://github.com/willk30)) [reported a complete run on 12 December 2026](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) using [commit `4484667`](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551). All 802 representative cells passed, with 342,858,098 boxes tested, 257,143,774 accepted leaves, maximum depth 14 and zero unresolved area.

## Rescaling

The density, clock and polygon enclosure are those of the [original note](../manuscript/Sweep.pdf). The only change from [`release.cpp`](../baseline/release.cpp) to [`angular.cpp`](angular.cpp) is the acceptance numerator, from 328986 to 327347. With $M=12480795587/8000000000$, $A=797520093/400000000$ and $K=327347/100000$, Lemma 2 gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}
\ge M\min\left\lbrace\frac{2}{A},\frac{\pi}{\sqrt{3K}}\right\rbrace
=\frac{M\pi}{\sqrt{3K}}
=1.5640021511318214\ldots
$$

The original driver checks $c=1.5640$. The extra digits follow from the same cutoff. To check $c=1.56400215$ using the rational bounds `lo` and `hi` for $\pi$ in [`lines.py`](../baseline/lines.py), run this from the repository root.

```sh
(cd baseline && python3 - <<'PY'
from fractions import Fraction as F
from lines import A, M, lo, hi
K, c = F('3.27347'), F('1.56400215')
assert hi**2 * A**2 < 12*K
assert c*A < 2*M and 3*K*c**2 < lo**2 * M**2
print('Scaling inequalities passed for', float(c))
PY
)
```

## Check the archived replay

Will Kirschenman's [original ZIP](98a-15640-03a28c005c596dc5.zip) is archived unchanged [with his permission](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652890361). It contains the 802 whole-cell records, the integer counts, the line check and the comparison script. Its SHA-256 is `b17d56310b1886c9267dc10b07ec4fd6c5ec34dea0c2db786117576f55127139`.

From the repository root, use a separate directory to keep the replay apart from any fresh run.

```sh
replay=$(mktemp -d)
python3 -m zipfile -e target/98a-15640-03a28c005c596dc5.zip "$replay"
(cd "$replay" && shasum -a 256 -c SHA256SUMS)
python3 target/check.py --out "$replay/records" --report
```

The report checks the records for consistency and complete coverage. A fresh run recomputes the geometry. Direct comparison of the integer counts requires the same initial partition of each cell.

## Fresh calculation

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
