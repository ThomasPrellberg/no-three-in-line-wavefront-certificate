# Choosing an order and clocks

This optional floating-point search suggests the order and directions for the subsequent height fit. Its rounded heights are **not a certificate**.

Run `python3 -I -B inputs.py` in the bundle root first. It checks and prepares the pinned inputs. Then run the commands below from the order directory. Use NumPy and SciPy with HiGHS. The original run used NumPy 2.1.3 and SciPy 1.15.3 on Apple silicon.

    c++ -std=c++17 -O3 -fPIC -shared slopes.cpp -o slopes.so
    python3 search.py

On macOS replace `-shared` with `-dynamiclib`. The script writes `candidate.json` in the current directory. The random seed is 7. Small floating-point differences can change choices between nearly tied candidates.

## Why one set of tangents works for many orders

For a receiving group, direction and site, regard the earlier chord as an affine function of 107 total heights. A coordinate is the full height of an earlier group, zero for a later one and the height on the swept prefix of the current group. The exterior is fixed. At the heights and order of [#1137](https://github.com/teorth/optimizationproblems/pull/1137), compute the tangent of the convex squared chord integral for all four local sweep directions at a 5 by 5 set of sample points in each representative square. Keep the derivative even for groups currently assigned zero because they come later. Changing the order is now as simple as changing which coordinates to set to zero. These tangent inequalities are necessary in exact arithmetic, but insufficient for certification.

At fixed heights, put last whichever remaining group and direction minimise the maximum tangent violation over its sample points. Remove this group, subtract its column times its height from every remaining score and repeat. This backward rule solves the finite minimax ordering problem for these tangents in exact arithmetic. Indeed, in any order one group must be last. The chosen group placed last does at least as well as that one. Removing it from the past of the other groups can only decrease their scores, since the chord and each added contribution are nonnegative. Apply induction to the remaining groups.

With order and clocks fixed, maximise mass subject to the sampled tangent inequalities by linear programming. The search allows a negative excess relative to the scaled base density but imposes a positive lower bound on every total height. Alternate the two steps, restarting from different heights. The reference run found its best order in restart 17 (zero based), changing 38 clocks and moving 103 groups from their original positions. Refit heights and verify the full boxes separately before drawing any conclusion about the no-three-in-line constant.
