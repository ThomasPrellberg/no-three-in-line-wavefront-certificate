# Checking the bound 1.56400215

Run the commands below from the repository root or from the directory in which you unpacked `check.zip`. Use Python 3.8 or later with assertions enabled. The Python code uses only the standard library.

## Check the saved calculation

```sh
python3 target/check.py --archive
```

Will Kirschenman ([@willk30](https://github.com/willk30)) [completed the angular calculation](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) on 12 December 2026 using [commit `4484667`](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551). All 802 representative cells passed, with 342,858,098 boxes tested, 257,143,774 accepted leaves, maximum depth 14 and zero unresolved area.

His [original ZIP](98a-15640-03a28c005c596dc5.zip) is included unchanged [with his permission](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652890361). Its SHA-256 is `b17d56310b1886c9267dc10b07ec4fd6c5ec34dea0c2db786117576f55127139`. The archive contains the 802 whole-cell records, the integer counts, his line check and a comparison script.

The command verifies the hashes of the inputs, angular code and ZIP. It checks the mass, line loads and scaling by rational arithmetic, accounts for every positive cell up to transposition and checks the subdivision counts and covered area at each cell against the saved records. It reads the ZIP without executing its scripts. Recomputing the angular enclosures requires a fresh run.

## Scaling

The same density and clock give $M=12480795587/8000000000$ and $A=797520093/400000000$. The only change to the C++ verifier from the first calculation is the acceptance numerator, from 328986 to 327347. With $K=327347/100000$, Lemma 2 gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}
\ge M\min\left\lbrace\frac{2}{A},\frac{\pi}{\sqrt{3K}}\right\rbrace
=\frac{M\pi}{\sqrt{3K}}
=1.5640021511318214\ldots
$$

The driver uses the rational lower and upper bounds on $\pi$ in [`lines.py`](../baseline/lines.py) to check $\pi^2 A^2 < 12K$, $cA < 2M$ and $3Kc^2 < \pi^2 M^2$ for $c=1.56400215$. The first inequality identifies the angular constraint as the limiting one.

The original driver checked $c=1.5640$. The extra digits follow from the same $K$. The run identifier still includes the original goal $391/250$ so that the archived records and any work in progress remain usable. The arrays, line checker and angular verifier are unchanged from `4484667`.

## Recompute the angular bounds

Use GCC or Clang with C++17 and signed 128-bit integer support. The driver compiles [`angular.cpp`](angular.cpp) in a temporary directory. Set `CXX` to choose a compiler. Keep assertions enabled.

```sh
python3 target/check.py --smoke
python3 target/check.py --run --jobs 4
python3 target/check.py --report
```

The optional smoke test checks one easy cell and saves no records. The full run writes a JSON file for each completed tile under `target/runs/K327347-03a28c005c596dc5/`. Repeat the command to resume. For an independent replay start with an empty results directory. Use `--out /path/to/results` on both the run and report commands to change the results root.

Each record contains the run identifier, the tile coordinates and side length in integer units, the worker output and elapsed time. The output includes accepted and unresolved areas and counts of tested and accepted boxes at each depth. The rounded peak is diagnostic only. Only compare raw counts between runs with the same initial partition.

## Parallel runs

For 64 tasks with a shared results directory, use `--shard` values 0 through 63. For example, the first task runs

```sh
python3 target/check.py --run --count 64 --shard 0 --jobs 1 --out /path/to/results
```

To split a slow cell into 64 equal squares, stop the job processing it and run the following with shard indices 0 through 15.

```sh
python3 target/check.py --run --cell 34,38 --split-depth 3 --count 16 --shard 0 --out /path/to/results
```

Each task uses the same sorted list and assigns tiles before checking for completed work. A completed parent covers its descendants and all four children together cover their parent. The global report counts each cell once. A shard can succeed before the calculation is complete. Run `python3 target/check.py --report --out /path/to/results` to check all 802 cells. It exits with status 2 for incomplete coverage and 0 for complete coverage.
