# Checking the bound 1.56400215

Run the commands below from the repository root or from the directory in which you unpacked `check.zip`. Use Python 3.8 or later with assertions enabled. The Python code uses only the standard library.

## Compare the two runs

```sh
python3 target/check.py --archive
```

Both runs covered all 802 positive cells up to transposition, with zero unresolved area. Both used the arrays and angular verifier at [commit `4484667`](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/4484667001fc1735b639f91b60df1b3fec708551).

| Run | Starting boxes | Boxes tested | Leaves accepted |
| --- | ---: | ---: | ---: |
| Will Kirschenman ([@willk30](https://github.com/willk30)) | 802 whole cells | 342,858,098 | 257,143,774 |
| Thomas Prellberg | 3,208 quarter-cells | 342,857,528 | 257,143,948 |

Will Kirschenman [reported his independent computation](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652042327) on 12 December 2026. He also checked the line loads and scaling inequalities independently. His verification covers the computational part of the argument.

His [original ZIP](98a-15640-03a28c005c596dc5.zip) is included unchanged [with his permission](https://github.com/teorth/optimizationproblems/pull/704#issuecomment-7652890361). Its SHA-256 is `b17d56310b1886c9267dc10b07ec4fd6c5ec34dea0c2db786117576f55127139`. The archive contains the 802 whole-cell records, the integer counts, his line check and a comparison script.

I completed [my run](quarters.zip) on 12 December at 20:48 UTC using four workers and `--split-depth 1`. The file `quarters.jsonl` concatenates the original JSON records in cell order, with the four children of each cell in the order used by the verifier. The ZIP also contains the original `final-report.txt` and the results of testing all 802 whole cells separately in `roots.txt`.

### Why the totals differ

Of the 802 whole cells, 58 pass immediately and 744 require subdivision. My run also tested the 232 quarters of those 58 cells. All 232 passed on the first test. To count boxes as in the whole-cell run, add the 802 initial tests and omit those 232 quarters. For the leaves, replace the same 232 quarters by the 58 whole cells. For the other 744 cells, add the four sets of counts at each depth, taking the whole cell as depth zero.

The counts then agree for **every cell at every depth**, with maximum depth 14. The resulting `counts.txt` has SHA-256 `e5993730a566339edc1c7facbac3a0fe389105b3dd94c0cce5e59b7e0fea9121`.

The `--archive` command checks both ZIP hashes, the input and verifier hashes, the exact inequalities, the area and subdivision counts in every record, and the agreement above. It reads the archives without executing their scripts. To repeat just the 802 initial tests with the C++ verifier and compare the decisions, run

```sh
python3 target/check.py --roots
```

For a fresh calculation of all angular enclosures, follow the instructions below.

## Scaling

The same density and clock give $M=12480795587/8000000000$ and $A=797520093/400000000$. The only change to the C++ verifier from the first calculation is the acceptance numerator, from 328986 to 327347. With $K=327347/100000$, Lemma 2 gives

$$
\liminf_{n\to\infty}\frac{D(n)}{n}
\ge M\min\left\lbrace\frac{2}{A},\frac{\pi}{\sqrt{3K}}\right\rbrace
=\frac{M\pi}{\sqrt{3K}}
=1.5640021511318214\ldots
$$

The driver uses the rational lower and upper bounds on $\pi$ in [`lines.py`](../baseline/lines.py) to check $\pi^2 A^2 < 12K$, $cA < 2M$ and $3Kc^2 < \pi^2 M^2$ for $c=1.56400215$. The first inequality identifies the angular constraint as the limiting one.

The original driver checked $c=1.5640$, as recorded in my final report. The extra digits follow from the same $K$. The driver retains the original goal $391/250$ in the run identifier so that it can read both sets of records. The arrays, line checker and angular verifier are unchanged from `4484667`.

## Recompute the angular bounds

Use GCC or Clang with C++17 and signed 128-bit integer support. The driver compiles [`angular.cpp`](angular.cpp) in a temporary directory. Set `CXX` to choose a compiler. Keep assertions enabled.

```sh
python3 target/check.py --smoke
python3 target/check.py --run --jobs 4
python3 target/check.py --report
```

The optional smoke test checks one easy cell and saves no records. The full run above starts from whole cells. To reproduce my partition, add `--split-depth 1` to the `--run` command. Use a separate empty results directory for each fresh calculation.

The driver writes a JSON file for each completed tile under `target/runs/K327347-03a28c005c596dc5/`. Repeat the command to resume. Use `--out /path/to/results` on both the run and report commands to change the results root.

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
