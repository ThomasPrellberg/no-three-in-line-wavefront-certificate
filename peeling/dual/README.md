# Upper bounds for the 107 fixed clocks

Fix the exterior density, scales, 194 squares, order of the 107 groups and the directional clocks in [Arifuddin's construction](https://github.com/Foundation-0/math0/tree/46ddfa8134799151ed3e362c7733efcd3458a4e8/teorth_c98a), inherited from [Prellberg's sweep](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/f5f2d29f87bae765af7a29034f4604774667ece4/directional). Give each group a constant real height, shared with its transpose when distinct. Let $b_j=\lambda\rho_j$ be the pre-scale base height in group $j$ and $x_j$ its excess. Use $\lambda=1.00000073$, $s=1.00000000942659$. The final height is $s(b_j+x_j)$.

The continuous earlier-chord test alone implies the following strict bounds. They use the true moving prefixes, independently of how the receiving boxes are subdivided in a verifier. Each certificate uses 84 weighted test points.

| Allowed heights | Sum of excesses, counting mirrors | Total mass |
| --- | ---: | ---: |
| $x_j\ge 0$ | $<93.5634421$ | $<1.568116320148652$ |
| $b_j+x_j>0$ | $<98.3505670$ | $<1.568116827410665$ |

The second row permits signed excesses. A square of zero total height could evade the corresponding receiver constraints. The second bound applies to positive heights and their feasible limits, or when the same angular tests are explicitly imposed on the zero-height squares. Neither bound assumes the line-load inequalities or sets a ceiling on Theorem 2 in general.

## Proof

Set $u_j=x_j$ for the first row and $u_j=b_j+x_j$ for the second. In both cases $u_j\ge0$. For a receiver $p$ in group $k$, include the completed exterior, every group before $k$, and exactly the part of group $k$ up to local time $t_k(p)$, including the simultaneous transposed portion. Everything later is absent. For fixed $p$ this prescription is independent of the heights. Consequently the earlier arclength chord $H_p(u)$ as a function of angle is affine in $u$. With the factor $s$ outside the chord, write

$$
J_p(u)=\int_0^\pi H_p(u;\theta)^2\,d\theta,\qquad K=\frac{\pi^2}{3s^2}.
$$

The bound $J_p(u)\le K$ extends by a limit from interior receivers to any boundary point approached within the given square. The moving rectangle endpoints vary continuously. Except for lines parallel to edges, their chord lengths vary continuously too. Dominated convergence applies since the heights are finite on finitely many rectangles.

At the reference vector $v$, put $a_{pj}=\partial_jJ_p(v)$ and $c_p=K-J_p(v)+a_p\cdot v$. Squaring a real affine function is convex, so $a_p\cdot u\le c_p$ is necessary. No feasibility of $v$ is required. For positive weights $z_p$ and multiplicities $w_j=1$ or $2$ set $m=\min_j\sum_p z_pa_{pj}/w_j$. The checker proves $m>0$ and uses

$$
\sum_j w_j u_j\le \frac{\sum_p z_pc_p}{m}.
$$

Subtract $\sum_j w_j b_j$ in the signed case to recover the excess sum $E$. In either case the full mass is

$$
M=s\left(\lambda\frac{1445165795}{921600000}+\frac E{3072^2}\right).
$$

## Exact replay

Run both commands inside this directory with Python 3.10 or later.

```sh
python3 -I -B proof.py
python3 -I -B proof.py --signed
```

The checker authenticates the files ar.json and v96_c98a_record.dat in the parent directory. Only the geometry and orientations are read from ar.json. The local samples in nonnegative.json and signed.json are of the form $[k,i,j,z]$, with zero-based group index $k$, fractional position $(i/8192,j/8192)$ in the representative square and positive integer weight $z$. The field ref is the reference vector of excesses in units of $10^{-10}$. The signed case adds the base heights before using this vector in the tangent inequality.

The checker adapts [the earlier dual calculation](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/blob/f5f2d29f87bae765af7a29034f4604774667ece4/directional/dual.py). For each sample it removes the exact future strip from both the density and its derivative in the receiving group. Four reflected or swapped slope charts cover the angles. The arclength factor squared cancels the angular Jacobian, leaving products of functions of the form $a+b/m$ with slope $0<m<1$. Breakpoints are rational. Each has denominator at most $L=3072\cdot8192$, so sorting by the floor of $2^{56}m$ preserves strict order since $L^2<2^{56}$. Integrals use rational arithmetic and bounds on $\log r$ by the odd series for $2\operatorname{arctanh}((r-1)/(r+1))$ after reducing $r$ to $[1,2]$. The code encloses each integral with integers in units of $10^{-34}$ in its working coordinates, rounding each term outwards. It rounds the weighted tangent coefficients down and the right sides up, using nonnegativity of $u$ and $v$. The strict inequality follows from a strict upper bound for $\pi$ and the final rational comparison.

The optional floating-point search uses NumPy, SciPy and a C++17 compiler. Build the routine with the following command, substituting -dynamiclib for -shared on macOS.

```sh
c++ -std=c++17 -O3 -fPIC -shared true.cpp -o true.so
python3 find_weights.py
python3 find_weights.py --signed
```

It starts from quarter-side sample points and refines near receivers carrying positive dual weight. The candidate files are separate from the archived inputs to the proof. The search plays no role in verification.
