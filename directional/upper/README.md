# A bound for the terminal patch alone

Keep the exterior density and the terminal support of [Tiruviluamala's 107-group construction](https://github.com/theslyprofessor/no-three-in-line-c98a/tree/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df), also used in [Wright's refinement](https://github.com/teorth/optimizationproblems/pull/1037). Then every finish satisfying the ordinary continuous earlier-chord test has total mass **less than 1.56824512**, even if the entire terminal density is freely reallocated and reordered. No line-load constraint is needed for this upper bound.

This is a bound on one family of sufficient certificates. Allowing the patch to extend outside its present support, changing the exterior, or replacing the continuous angular test could give larger values.

## Terminal mass inequality

Write $P$ for the union of the 194 coarse squares of side $1/3072$, and $B$ for the scaled base table with all these squares set to zero. The exterior table is multiplied by $A=1.00000073\times 1.00000000942659$. It has mass $M_B=1.56810069054104929\ldots$ after removing the squares. All densities are nonnegative and integrable. Let $F_p$ be the part of the terminal density that the test charges at a receiving point $p$, typically the part preceding $p$. The only order assumption required is that all exterior mass precedes all terminal mass and the mass of $F_p$ approaches the total terminal mass along some sequence of receiving points. This holds for every tie-free measurable sweep of an integrable density, and for a set of ordered groups if the test includes the entire receiving group.

Work in the four slope charts, using swaps and reflections to represent a line through $p$ by $p+r(1,m)$ with $0<m<1$. In the following chart integrals, distances are measured in the unit square. For density $f$ put $H_p(f)=\int f(p+r(1,m))\,dr$ in that chart. Write $\langle\cdot\rangle$ for the sum of the four slope integrals over $0<m<1$. Squared arclength and the angular Jacobian cancel, so the test is
$$
 \big\langle (H_p(B)+H_p(F_p))^2\big\rangle\le \pi^2/3.
$$
In each square $Q$ of $P$ let $C=H_{\mathrm{centre}(Q)}(B)$, depending on the chart and slope. Choose $\kappa_Q>0$ so that $2C\ge\kappa_Q |r|$ whenever $p\in Q$ and $p+r(1,m)\in P$. The area Jacobian for $(r,m)$ is $|r|$, giving
$$
 \langle 2C H_p(F_p)\rangle\ge\kappa_Q\int F_p.
$$
Taking the tangent to the square at $C$ gives
$$
 \pi^2/3\ \ge\ \langle 2C H_p(B)-C^2\rangle+\kappa_Q\int F_p
 \ \ge\ D_Q+\kappa_Q\int F_p.
$$
Here $D_Q$ is a computable lower bound over $p\in Q$. Taking points arbitrarily late in the sweep now gives
$$
 M\le M_B+\max_Q\frac{(355/113)^2/3-D_Q}{\kappa_Q}
       <1.56824512.
$$

## Certificate

Run `python3 cap.py` with `v96_c98a_record.dat` and `patch_c98a.json` in the parent folder. The two inputs are from the pinned repository above. Their hashes are checked. The patch is used only for its support. All decisions use exact integers or fractions. The approximate decimals in the terminal output are for convenience.

Coordinates are in units $1/S$ with $S=6144$. Each small square has even vertex coordinates and odd centre coordinates. In a slope chart a cell with integer height $h$ contributes signed corners $-h,+h,+h,-h$ in lexicographic order to
$$
 H_p(B)=\frac A{10^5 S}\sum_{x,y}c_{xy}\,[x-p_x+(p_y-y)/m]_+.
$$
This follows by integrating the indicator of a rectangle in the principal coordinate. Under reflection the signs reverse. Symmetry of the table and of the selected squares permits swapping the pivot coordinates in the other two charts.

For a **lower** bound retain each negative coefficient exactly, replacing each positive hinge by its active affine branch at the centre or by zero if inactive there. This reverses the upper-enclosure construction in [Gu’s §5](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/c9a9682a9bdf9cbc73a839953d35ef35eee84a81/no-three-in-line/PROOF.md). The result is concave in the pivot. Multiplication by $2C\ge0$, subtraction of $C^2$, and integration preserve concavity, so a lower bound at all four vertices suffices. Split the slope interval at changes of branch of the centre and vertex hinges. Endpoints are rationals with denominators at most $6144$. Thus sorting by $\lfloor 2^{32}m\rfloor$ preserves order among distinct endpoints. On an interval, after removing the common scale $A/(10^5 S)$, the centre and the lower bound are $a+b/m$ and $u+v/m$. The integral is a sum of rational terms and $2(av+bu-ab)\log(m_1/m_0)$. Use the first six terms of the odd series for $\operatorname{arctanh}((m_1-m_0)/(m_1+m_0))$ with geometric remainder for negative coefficients, rounding every term down. On intervals adjacent to zero the checker verifies $b=v=0$.

For the distance estimate write $i,j$ for the zero-based subcell indices in the original orientation after any swap. Put $W=\max_{(t,w)\in P}(|i-t|+1)$ and $L=\max_{(t,w)\in P}(|i-j-t+w|+2)$, where the maximum runs over subcell indices. Then $|r|\le 2W/S$. In reflected charts the difference of the original two coordinates changes by $(1+m)r$, so also $|r|\le 2L/(S(1+m))$. Use the minimum of $a+b/m$ on each slope interval, attained at an endpoint, and the left endpoint for $1+m$. The best of the two distance bounds gives a lower bound for $2C/|r|$. Take the minimum over intervals and charts, with integer rounding down before multiplying by $A/10^5$, to obtain $\kappa_Q$.

By transposition it suffices to check 107 squares. The largest mass bound occurs for the square with indices $(2911,2913)$, or its transpose. The exact outputs there are
$$
 D_Q=1230818581611846144\left(\frac A{10^5 S}\right)^2,\qquad
 \kappa_Q=20292777\frac A{10^5}.
$$
