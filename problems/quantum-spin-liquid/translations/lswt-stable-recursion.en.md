---
statement: Given a previous bound b and a local residual bound r, the stated norm factors give a one-step error bound in transformed coordinates.
method_name: One-step error bound for two recurrences
method_description: Multiply b by (1−3/(2n)+k/n²) and add r times j.
---

# Removing an apparent singularity in spin-wave recurrences gives checked double-precision coefficients through order 131072

## Method

In the [original recurrence](../entries/lswt-exact-recurrence.md) even one rounding error can excite an error series of radius $1-\sqrt3/2$ although the true series have radius $1/2$. I give two alternatives requiring only floating point and fixed-length history. Integer residuals and verifiable propagation bounds then check every order actually generated in this run.

**Physical scope.** I use the [original integral](../entries/lswt-half-expansion.md), [early coefficients](../entries/lswt-finite-brackets.md), [positive sum](../entries/lswt-log-constant.md) and [convergence study](../entries/lswt-convergence.md). The square lattice is infinite at zero temperature and field with lattice spacing and $\hbar$ equal to 1. From each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$ with half the Pauli matrices for $S=1/2$. For order $(\pi,\pi)$ rotate the opposing local axes by $\pi$ about $x$, use $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$ and retain quadratic terms through $O(S)$ of the Holstein–Primakoff expansion. No finite boundaries, sector projection or size extrapolation enter.

Consider the linear spin-wave magnetization loss per site $\delta_N$. Put $z=1/2-g,\ L=\log(4/z)$. The earlier normalized Brillouin-zone integral gives for $0<z<1/2$

$$
\pi^2\delta_N=\sum_{n\ge0} z^n(A_n L^2+B_nL+C_n+\pi^2 D_n).
$$

The target is each column divided by $2^n$. Having seen the original instability and [endpoint cancellation](../entries/lswt-circle-asymptotics.md), I planned to remove the apparent singularity and compare with exact coefficients. A failed operator identity, violated bound or failure to reproduce the exact solution from the initial data would require rechecking.

**Two left multiples.** Let $\theta=z\,d/dz$, let $\mathcal L$ be the earlier fourth-order operator and set $p=4z^2-8z+1$. For $l=3,4$ write $\mathcal R_l=\sum_{j=0}^l z^j Q_j(\theta)$ with subscript giving the maximum lag. Rows in each group start at $j=0$ and give coefficients of $Q_j$ from the first through highest power. All constant terms vanish.

$$
\begin{array}{c|rrrrrr}
3&1&2&3&4&5&6\\\hline
0&0&0&-7&16&-12&3\\
1&-2&-1&7&2&-9&-3\\
2&2&12&2&-40&-42&-12\\
3&152&500&628&376&108&12
\end{array}
\qquad
\begin{array}{c|rrrrr}
4&1&2&3&4&5\\\hline
0&0&0&4&-7&3\\
1&2&1&1&-13&-3\\
2&8&8&-22&-36&-12\\
3&108&280&256&100&12\\
4&-16&-40&-32&-8&0
\end{array}
$$

At the smaller root $a$ of $p$, the earlier compatibility condition for an analytic solution with right side $f$ is $f'(a)=(6+8\sqrt3/3)f(a)$. After multiplication by $3a$ the right-hand coefficient is $4+2a$, with the same relation at the conjugate root. This suggests the first elimination. I then restricted the lag to three and tried a sixth-order operator from low-order coefficients. Direct expansion with $\theta z^j=z^j(\theta+j)$ verifies

$$
\begin{aligned}
p\mathcal R_4&=(3\theta-4-2z)\mathcal L,\\
p^2\mathcal R_3&=\big[3p\theta^2-3(2z-3)(10z-1)\theta+76z^2-92z+7\big]\mathcal L .
\end{aligned}
$$

Thus the original solutions satisfy both equations. Both groups have positive $Q_0(n)$ for $n\ge2$, making all later coefficients unique from the original initial data. No new solutions are identified with the physical integral.

**Floating-point steps.** Let $a_n,b_n,c_n,d_n$ be $A_n,B_n,C_n,D_n$ respectively divided by $2^n$. The two initial rows are $(1/2,0,0,-1/4)$ and $(1/2,-1/2,-1/2,1/8)$. Starting at $n=2$ sum over $1\le j\le\min(l,n)$ and set

$$
u_j(n)=-\frac{Q_j(n-j)}{2^j Q_0(n)},\qquad
\begin{pmatrix}a_n\\ b_n\\ c_n\end{pmatrix}
=\sum_j\begin{pmatrix}
u_j&0&0\\
-2u'_j&u_j&0\\
u''_j&-u'_j&u_j
\end{pmatrix}
\begin{pmatrix}a_{n-j}\\ b_{n-j}\\ c_{n-j}\end{pmatrix},\qquad d_n=a_n/4.
$$

Derivatives in real $n$ arise by applying $u_j(n-\partial_L)$ to the quadratic. In practice set $t=1/n$ and multiply all polynomials by $t^{\deg Q_0}$. Expand as polynomials of $t$ in advance and evaluate values and derivatives by Horner's rule. For quotient $f(t)$ we have $u'=-t^2 f',\ u''=2t^3 f'+t^4 f''$. This avoids forming the exponentially growing original quantities.

**Propagation bound.** Store $l$ terms per column, newest first. Let $M_n$ have first row $(u_1,\ldots,u_l)$, subdiagonal entries equal to 1 and zeros elsewhere. Replacing $u,u',u''$ by $M_n,M_n',M_n''$ in the triangular matrix above gives the transition of the three histories since the derivative matrices can have nonzero entries only on the first row.

Write $M_n=M_0^*+M_1^*/n+O(n^{-2})$. The respective first rows are

$$
\begin{array}{c|l|l}
l&M_0^*&M_1^*\\\hline
3&(1/2,1,-1/2)&(1/2,-9/2,5/2)\\
4&(1/2,1,-1/2,0)&(5/6,-14/3,13/6,1/6)
\end{array}
$$

The eigenvalues of $M_0^*$ are $1,-1,1/2$, with an extra 0 for four lags. Write $\Lambda$ for the corresponding diagonal matrix. Let the columns of $V$ be $(\lambda^{l-1},\ldots,\lambda,1)^T$. Define

$$
H=V^{-1}M_1^*V,\quad
J_{ii}=0,\quad J_{ij}=H_{ij}/(\lambda_j-\lambda_i)\ (i\ne j),\quad
S_n=V(I+J/n).
$$

The first-order off-diagonal terms of $S_n^{-1} M_n S_{n-1}$ vanish. The diagonal corrections are $(-3/2,5/2,-1/2)$ with an extra $1/3$ for four lags. Both derivative terms start at $O(n^{-2})$. Premultiply each history by $S_n^{-1}$ and take the maximum absolute value over all three sets of coordinates. For $n\ge65$ the maximum row sum norm of the transition is bounded by

$$
q_n=1-\frac{3}{2n}+\frac{K}{n^2}.
$$

The following bounds round upward. $E$ bounds $\|S_n^{-1}e_1\|_\infty$ where $e_1$ is the first unit vector. $B$ bounds $\|S_{64}^{-1}\|_\infty$ and $D$ bounds $\|e_1^T S_n\|_1$.

| Lags | $K$ | $E$ | $B$ | $D$ |
|---|---:|---:|---:|---:|
| 3 | 48 | 2 | 3 | 3 |
| 4 | 98 | 3 | 7 | 3 |

**Finite verification.** Set $T_i=S_n^{-1} M_n^{(i)} S_{n-1}$. From $T_0$ subtract $\Lambda+\operatorname{diag}(H)/n$, whose norm is at most $1-3/(2n)$. Concatenate the remainder, $2T_1$ and $T_2$ horizontally and multiply by $n^2$. Each entry simplifies to a rational function of $s=n-64$. Each denominator has coefficients of one sign without zeros, and numerators have no higher degree. Thus the largest absolute ratio of coefficients of like degree bounds that entry. Take the maximum row sum of the bounds to get $K$. The same procedure gives the three other bounds. Homogeneous propagation from order $m$ to $n$ is therefore $O((m/n)^{3/2})$ by $1+x\le\exp(x)$ and summability of inverse squares. This analyzes the propagation of errors. Actual local errors are measured below.

## Evidence

**A posteriori check.** `forward.py` yields the four columns without external libraries. `proof.py` verifies both operator identities, diagonalization and rational inequalities using symbolic polynomials, producing `constants.csv`. The actual coefficient run uses [binary64 arithmetic](https://docs.oracle.com/cd/E19957-01/806-3568/ncg_goldberg.html). `enclose.py` reads the constants and records `certified.csv`.

1. Compare against the original exact recurrence through order 64. Initialize the transformed error bound $b$ by multiplying the maximum error in the last $l$ steps by $B$. Read floating-point results back as integer ratios and check that every value in the run is exactly representable in units of $2^{-192}$.
2. From order 65 treat the current and preceding $l$ floating-point rows as exact numbers and insert them in the equation, including the current term. In the triangular form above replace $u_j$ by $2^{-j}Q_j(n-j)$ and sum from $j=0$. Premultiplying the residual by the inverse current triangular block gives the local output error relative to an exact update of the same rounded history. Round its maximum absolute value upward in the same units to get $r$. The common denominator used is $2^l Q_0(n)^3$.
3. Set $b\leftarrow\lceil q_n b\rceil+Er$. Absolute errors in all three outputs are bounded by $Db$ units. By the triangle inequality divide this bound by the observed absolute value less the bound. This denominator was always positive. At positive orders the fourth column shares the first column's relative error. Exact values through order 2048 were also checked individually and all errors were inside the bounds.

| Maximum lag | Approximate peak observed relative error through order 2048 | Relative bound through order 131072 | Single change ratio at order 2048 |
|---|---:|---:|---:|
| 3 | 1.69e-14 | 4.40e-10 | 0.886825 |
| 4 | 8.47e-15 | 6.89e-10 | 0.893648 |

The table uses all positive orders, excluding zero-valued entries at order zero. The last column adds 1 only to unscaled $C_2$ and then proceeds exactly. It reports the magnitude of the change in $C_n$ divided by the correct $|C_n|$. At order 160 the original five-lag ratio was already about 7.71e82.

![Observed relative errors at sampled orders on the left. Cumulative a posteriori bounds through the indicated orders on the right.](../files/lswt-stable-recursion/stable.png)

**Controls and limitations.** `compare.py` uses all three recurrences with rational arithmetic through order 128, with identical results. It runs the three- and four-lag versions in double precision to order 2048 and the original five-lag version only to order 160. `comparison.csv` gives samples and single perturbations, and `worst.csv` gives maxima over the full run per column. The original recurrence uses the same scaling and Horner scheme here, so its roundoff differs from the earlier implementation. Scaling alone still fails. By order 64 the original first column's relative error is about 4.16e15.

Even accurate columns do not guarantee relative accuracy after cancellation. With $\ell=\log8$ evaluate $a_n\ell^2+b_n\ell+c_n+d_n\pi^2$ in the implemented order. Reference values use exact coefficients with 80 terms and a geometric tail for $\ell=6\sum_{k\ge0}3^{-2k-1}/(2k+1)$, and adjacent 64 and 65 term sums for each arctangent in $\pi=16\arctan(1/5)-4\arctan(1/239)$. In `cancellation.csv`, relative errors after combining at order 2048 are about 5.45e-8 and 1.47e-8 for three and four lags respectively. Even rounding exact coefficients individually to double precision and then combining gives 5.02e-10. The endpoint study gives orders $n^{-3/2}$ and $n^{-7/2}$ for the columns and combination respectively, so a further factor of $n^2$ in amplification is possible.

Python 3.12.3 with SymPy 1.13.1 for symbolic checks. `plot.py` uses Pillow 10.2.0 and Matplotlib fonts to draw `stable.png`. Two runs reproduced 5 byte-identical tables and the figure. `claim.json` replays only the one-step bound arithmetic and detects 10/10 manual and automatic faults.

```sh
python -B proof.py out
python -B compare.py out
python -B enclose.py out out
python -B plot.py out stable.png
```

## Uncertainties

The a posteriori bounds cover these outputs. A different evaluation order or precision needs fresh residuals. The proof controls homogeneous propagation and this run for individual columns. It does not guarantee relative accuracy for arbitrary combinations, unlimited orders, overflow or underflow. The symbolic and integer programs have no formal verification. Improving the numerical method leaves the physical limits of the semiclassical approximation unchanged and cannot determine the actual phase.

## Open problems

Can the frozen-log combination be propagated directly while preserving endpoint cancellation, avoiding subtraction of four larger terms?
