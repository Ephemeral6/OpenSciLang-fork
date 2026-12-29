---
statement: For the residual marginals with normalized weights p and q, let m, n and t be the row, column and total projected on a fixed vector. The construction gives a projected cell of qm+pn−pqt.
method_name: Single-cell quadratic form for the residual joint spectrum
method_description: Multiply the row projection by q and the column projection by p, add them and subtract pq times the total projection.
---

# Both variance limits admit full two-dimensional spectra in five pipe flows, so directional compatibility leaves the interval intact

## Method

Using just two zero-mode covariance bounds, the [spectral-gap study](../entries/pipe-spectrum-mean.md) gave 7.93953–7.97118 for the Y998 axial variance grid peak. Does the interval remain this wide if a single two-dimensional spectrum must reproduce both one-dimensional spectra mode by mode? Two individually valid spectra need not admit a joint one. I construct both endpoints, even with zero power at the intersection of the two zero modes. This existence result concerns second moments at each radius separately.

**Inputs and scope.** Using the previous [integrity checks and source inventory](../files/pipe-spectrum-mean/sources.csv), I reread [Yao and Hussain, Zenodo 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. I used `Pipe_Re*_energy_spectra.h5` and `PIPE_Re*_RMS.dat` in `Retau_*.zip` for `180, 550, 1K, 2K, 5K` respectively. I matched the [authors' catalog](https://openturbulence.github.io/incompressible-pipe-flow.html) and [Yao et al., JFM 956 A18, table 1](https://doi.org/10.1017/jfm.2022.1013) despite the conflict about compressibility between the archive title and description. With radius $R$, $Re_\tau=u_\tau R/\nu$ is 181, 549, 998, 2001, 5197. With the diameter, $Re_b=2RU_b/\nu$ is 5300, 19000, 37700, 83000, 240000.

I used the 205 radial points in $5\le y^+\le40$ from `RMS`, aligning radii in reverse order with the spectra. Column 6 gives axial variance without taking a square root. It only sets comparison peaks and locations for additional expansion checks. I did not use column 7. I report grid maxima and quadratic vertices from each maximum and its two neighbors at unequal spacings. Ties permit any highest node. No growth-law fitting or holdouts. I knew the previous peaks. I recorded the direct criterion and objective locally, designed the decomposition after the criterion proved insufficient and added the peak intervals post hoc.

**Two marginals.** At each radius, form real symmetric $2\times2$ matrices from `Err`, `Erz` and `Ezz`, keeping `Ett` as a separate scalar. Call azimuthal `_kt` term $i$ by $M_i$. For axial `_kz` term $j$ multiply by
$$
\beta=\frac{2n}{\pi^2(n-1)},\qquad n=\text{Nz},
$$
and denote the result by $N_j$. Both are divided by squared spectral `u_tau` and include zero, using the previous relative conversion. Here $M,N$ are modal contributions, with no further spacing factor. We seek positive semidefinite cells $G_{ij}$ with row sums $M_i$ and column sums $N_j$.

For $rr,rz,\theta\theta$ adjust only $N_0$ to match totals. The largest absolute change is below $1.42\times10^{-15}$. The remaining gaps $D=\sum_i M_{i,zz}-\sum_j N_{j,zz}$ are positive throughout. As before, allow only subtraction of $D+s$ from $M_{0,zz}$ and $s$ from $N_{0,zz}$, with $s\ge0$. First remove $D$, then set
$$
C(P)=P_{zz}-P_{rz}^2/P_{rr},\qquad s_*=\min\{C(M_0),C(N_0)\}.
$$
Positive semidefiniteness of the two zero modes requires $s\le s_*$. The azimuthal term is always tighter here. Hence the upper total variance is the axial sum, and the lower is exactly $\sum_{i>0} M_{i,zz}+M_{0,rz}^2/M_{0,rr}$, independent of $\beta$. Below I verify all modes after the endpoint subtractions.

**Joint construction.** Denote the common total by $T$. Start with a direct test. Choose $a_i,b_j\ge0$ for the rows and columns so that
$$
M_i\succeq a_iT,\quad N_j\succeq b_jT,\quad
A=\sum_i a_i>0,\quad B=\sum_j b_j>0,\quad A+B\ge1.
$$
Require $a_0=b_0=0$. Set $p_i=a_i/A,\ q_j=b_j/B$ and take
$$
G_{ij}=q_jM_i+p_iN_j-p_iq_jT.
$$
Summing recovers the marginals, with $G_{00}=0$. Rewriting the right side as
$$
q_j(M_i-a_iT)+p_i(N_j-b_jT)+(A+B-1)p_iq_jT
$$
proves positive semidefiniteness cell by cell. After transforming the total to the identity, the largest available coefficients are the individual minimum eigenvalues. This relates to the sufficient condition of [Filippov, Heinosaari and Leppäjärvi, p. 6, Corollary 1](https://arxiv.org/pdf/1609.08416#page=6). I use just the matrix criterion and impose zero weights on the zero bins.

When the direct test is insufficient, first extract the same pair of rank-one matrices from the two directions. For $T=\begin{pmatrix}r&c\\c&z\end{pmatrix}$ write
$$
L=\begin{pmatrix}r-c^2/z&0\\0&0\end{pmatrix},\qquad K=T-L.
$$
Here $r$ denotes a matrix element. For each of $F=L,K$ choose nonnegative $u_{iF},v_{jF}$ with the same sum $g$ for each direction and each part, and zero coefficients at index zero. Place in each cell
$$
\sum_{F=L,K}\frac{u_{iF}v_{jF}}{g}F.
$$
The rows and columns contribute exactly the designated shares. The residual total is $(1-g)T$. Apply the direct criterion to the residual matrices and add the two parts.

Choose weights in a basis taking $L,K$ simultaneously to the two coordinate projections. In each nonzero mode subtract only from the larger diagonal, stopping at equal diagonals or a vanishing determinant, whichever comes first. Two directions and two parts give four available totals. Take $4/5$ of their minimum for $g$. In units of $1/J,\ J=2^{46}$ round the available amounts and $g$ down and allocate by integer differences of rescaled cumulative amounts. Round down the maximum available residual weights at the same resolution. Check both diagonals and the determinant after every subtraction as well as the total weight condition. These choices need not be optimal.

Place $\theta\theta$ separately on a third diagonal with zero cross terms to the other components, as the one-dimensional spectral files do not give these two terms. Let the scalar row and column marginals be $x_i,y_j$ with total $t$. All samples satisfy $x_0+y_0\le t$. Distribute $x_0$ in row zero proportionally to nonzero column masses, and $y_0$ in column zero proportionally to nonzero row masses. Use the product of the remaining marginals divided by the remaining total elsewhere. If that total vanishes, leave the remaining cells zero.

**Precision and continuous intervals.** Regard binary floating inputs as exact dyadic rationals. Using 20 terms and the next term of each alternating series in $\pi=16\arctan(1/5)-4\arctan(1/239)$, bracket $\beta$ and round outwards to adjacent multiples of $10^{-16}$. Check $s=0,s_*$ at each multiplier by integer arithmetic. The zero-bin adjustments are affine in $\beta$, as is the active $C(M_0)$. Interpolating the constructions thus covers the true multiplier, and convex combinations fill the variance interval. More generally, if the corner may contain axial power $h\ge0$ alone, the exact feasible region is $s,h\ge0,\ s+h\le s_*$. Removing the corner proves necessity. Constructing a zero corner at $s+h$ and then restoring $h$ proves sufficiency.

## Evidence

**Computation.** There are 4 endpoint tests per location. The direct criterion misses 432, which by itself does not establish incompatibility. After removing the rank-one parts all 820 pass. The minimum in the table is the smallest residual $A+B$, with threshold 1. At the five profile grid peaks I additionally expanded the corresponding 20 full two-dimensional tables. All 84410368 radial and axial covariance blocks were positive semidefinite and every row and column sum matched exactly. Other radii use the factored proof above. The difference $C(N_0)-C(M_0)$ always exceeds 0.03316. Peaks are rounded to six decimal places.

| $Re_\tau$ | Points | Direct misses / total | Minimum | Candidate peaks | Grid peak | Three-point peak |
|---:|---:|---:|---:|---:|---:|---:|
| 181 | 42 | 54 / 168 | 1.1914 | 5 | 7.159743–7.236180 | 7.159743–7.243680 |
| 549 | 31 | 36 / 124 | 1.1992 | 2 | 7.555289–7.591245 | 7.555542–7.600292 |
| 998 | 34 | 46 / 136 | 1.1679 | 3 | 7.939528–7.971182 | 7.939528–7.974589 |
| 2001 | 46 | 88 / 184 | 1.1152 | 3 | 8.498873–8.526921 | 8.498873–8.530461 |
| 5197 | 52 | 208 / 208 | 1.0572 | 3 | 9.093342–9.119311 | 9.093342–9.121857 |

![Worst test scores and feasible peak ranges relative to the profile grid peak in each case](../files/pipe-joint-spectra/joint.png)

**Why is one interpolation of each endpoint curve insufficient?** I use the [previous peak convention](../entries/pipe-y5197-drift.md). For bounds $[l_i,h_i]$ at each radius set $m=\max_i l_i$. Enumerate candidates with $h_j\ge m$, all interior. The center height $t\in[m,h_j]$ caps the left and right heights $u,v$ within their respective intervals. Let $a,b$ be the positive left and right spacings and $d=t-u,\ e=t-v$. The vertex height is
$$
P=t+\frac{(b^2d-a^2e)^2}{4ab(a+b)(bd+ae)}.
$$
For a flat triple use $t$. With fixed neighbors, raising the center can only raise the local maximum since the central interpolation basis is nonnegative on the segment. When lowering the center, clip neighbors that exceed it to its level. During clipping the expression is piecewise linear and nondecreasing in the center. Thus it suffices to minimize at $t=m$ and maximize at $t=h_j$. At fixed center the peak is a supremum of interpolated heights on the segment, convex in its neighbors, so a maximum occurs at a rectangle corner. If $b^2d$ and $a^2e$ can coincide the minimum equals the center. Otherwise minimize the larger and maximize the smaller, as the signs of the partial derivatives show. The two multipliers give nested boxes, with resulting extrema differing by less than $10^{-12}$.

At Y998, for example, extracting peaks from only the two endpoint curves gives 7.940130–7.971697, missing both ends. A high center and left neighbor combined with a low right neighbor can give a higher vertex. Column 6 has a three-point peak within the corresponding limits for all five cases, although 181 still exceeds pointwise upper bounds at 14 locations.

**Controls and reproduction.** Two families of rank-one projections in different bases can each be valid yet lack a joint spectrum. For coordinate axes and axes rotated through $45^\circ$, the range of each joint cell must lie in the intersection of two distinct lines, hence be zero. Conversely, identical coordinate projections can be matched diagonally while the program's sufficient test can still fail. These cases and a feasible nondiagonal small example appear in `coupling.py`, which generates individual cells. `certify.py` writes `series.csv`, `intervals.csv` and `certificates.csv` with archive checksums, rational pointwise bounds, integer weight totals and zero-mode adjustments. `expand.py` separately expands with a common denominator and counts cells in `expanded.csv`. `peaks.py` includes a small exhaustive integer test and a known vertex. `peaks.csv` gives extrema, indices and attaining triples. `plot.py` draws `joint.png`. `claim.json` only replays the projected residual-cell formula. A rerun reproduced the three main certificate tables and the peak table byte for byte. Use Python 3.12, NumPy and h5py plus Pillow and Matplotlib fonts to plot. Run from the attachment directory.

```sh
python -B ../pipe-spectrum-mean/fetch_y.py raw
python -B certify.py raw out
python -B peaks.py out
python -B expand.py raw out 180 550 1K 2K 5K
python -B plot.py out joint.png
```

## Uncertainties

Modes are binned by absolute indices with only real covariance required per cell. At a fixed radius one can realize such moments with unit-rms cosines of independent random phases and random amplitudes of the corresponding covariances, using a random constant at the origin. This gives no divergence-free field across radii and imposes no phase dynamics, imaginary parts or radial smoothness. Exactness applies to the model after the specified conversion and zero-mode adjustments. The two original floating totals have small discrepancies. Postprocessing provenance, sampling independence, resolution and the physical limit remain unverified. These are feasible ranges under the stated constraints, without probabilistic coverage.

## Open problems

The [public velocity surface study](../entries/pipe-y998-fields.md) separates within-frame and between-frame power. Obtaining both directional spectra, temporal variance of surface means and several two-dimensional bands over the same window could directly constrain $h$ and specific joint cells. Would both endpoints remain feasible after imposing continuity across neighboring radii?
