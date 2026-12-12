# Pilot estimates for the two angular calculations

These experiments estimated the computational cost before the full run.
The [completed calculation](../target/README.md) at $K=3.27347$ tested
342,858,098 boxes and gives the bound **1.56400215**.

From the package root, compile the diagnostic against the original verifier and run beside the frozen inputs.

    c++ -O3 -std=c++17 pilot/paths.cpp -o /tmp/ntil-sweep-paths
    (cd baseline && /tmp/ntil-sweep-paths)

The code draws one uniform point (in dyadic integer ticks) in each of the 802 positive cells, then follows the box containing it, down to acceptance or the minimum size. A node at depth l is sampled with probability 4^-l. Multiplying its cost by 4^l gives an unbiased estimator of node count across the full tree, and a timing estimate at the sampled execution speed. The same paths test both cutoffs. The recorded 64 repetitions use a fixed PRNG seed; CPU timings will vary. All propagation uses the existing C++ enclosure. Fine spatial sampling weights give occasional samples large influence.

The original cutoff of 3.28986 averaged 32.57 million box visits (the completed certificate has 32.16 million). For angular cutoff 3.27347 the estimates averaged 361.77 million visits and 80.97 serial CPU-hours. The standard errors across the 64 repetitions are 8.12 million and 3.60 hours. Per-repetition CPU estimates ranged from 39.9 to 172.4 hours. This measures the original unsplit traversal on the test host; parallel scheduling, CPU type, and cache conditions affect a production run. Sampling cannot certify absence of a missed region.

For the local bottleneck pilot, run the ordinary compiled target checker interactively beside the inputs by piping lines of the form X Y SIDE NBINS DEPTH. The point tested here is (2279567,2496130) in units of 1/(40*65536). A 512-tick square surrounding it closed at the target; single enclosing squares of side 32 and 16 gave upper estimates 3.273883538217 and 3.273139796418. These point-specific measurements do not replace any of the required full-domain records.

To reproduce the complete 512-tick neighbourhood above, from the repository root:

    c++ -O3 -std=c++17 target/angular.cpp -o /tmp/ntil-target
    (cd baseline && /tmp/ntil-target 2279424 2496000 512)

The returned accepted area is 262144 with zero unresolved. Its 1,024 leaves, each of side 16 ticks, give a peak enclosure 3.273148952567 (printed for diagnostics). A larger targeted check used 1,611 distinct 16-tick neighbourhoods of existing fit points. 1,586 passed immediately, and the other 25 closed after subdivision. The following commands rerun their geometric tests, using the coordinates in the supplied logs.

    (cd baseline && awk '{print $1,$2,$3,$4,$5}' ../pilot/fitted-sites16.txt | /tmp/ntil-target)
    (cd baseline && awk '{print $1,$2,$3}' ../pilot/fitted-remaining.txt | while read -r x y d; do /tmp/ntil-target "$x" "$y" "$d" || exit 1; done)

The [verification driver](../target/check.py) computes coverage independently of these diagnostics.
