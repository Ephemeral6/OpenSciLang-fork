---
statement: At a simple zero of the highest coefficient in a fourth-order equation, the indicial root left after removing 0, 1 and 2 is 3 minus the third-order coefficient divided by the slope of the highest coefficient.
method_name: Fourth indicial root at a simple zero in a fourth-order equation
method_description: Subtract c divided by d from 3.
---

# A fourth-order equation gives an exact spin-wave recurrence and explains failure of double-precision forward evaluation

## Method

The [previous study](../entries/lswt-convergence.md) proved that all four Néel series have radius $1/2$. I derive a fourth-order ordinary differential equation from the integral. This yields an exact recurrence using at most five preceding orders and proves absolute convergence of all four series on the entire circle. Surprisingly, any nonzero error introduced into the second-order constant coefficient gives the error series a radius of only $1-\sqrt3/2$.

**Observable and starting point.** I use the [original integral](../entries/lswt-half-expansion.md), [finite-order expansion](../entries/lswt-finite-brackets.md) and [positive sum](../entries/lswt-log-constant.md). The square lattice is infinite at zero temperature and field with lattice spacing and $\hbar$ equal to 1. From each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$ with half the Pauli matrices for $S=1/2$. For order $(\pi,\pi)$ rotate the opposing local axes by $\pi$ about $x$, use $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$ and retain the quadratic Holstein–Primakoff terms through $O(S)$. There are no finite boundaries, sector projections or size extrapolations.

Let $z=1/2-g,\ L=\log(4/z)$. The magnetization loss per site $\delta_N$ is the normalized Brillouin-zone average in linear spin-wave theory. After the earlier half-angle substitution take squared variables $x,y$, and put $s=x+y,\ r=xy,\ U=1+zs,\ V=r+zs,\ H=UV$ and $\omega=1/(\sqrt{xy}(1+x)(1+y))$. For $0<z<1/2$,

$$
I=\frac{\pi^2}{2}(\delta_N+1/2)
=\frac14\int_{x,y>0}\omega\sqrt{U/V}\,dx\,dy,\quad
F=\pi^2\delta_N=A L^2+B L+C+\pi^2 D.
$$

Here $A,B,C,D$ are the earlier generating functions. I knew the coefficients and disk of convergence. My initial plan was to estimate the boundary using stopped paths for mixed moments. While revisiting a recurrence guessed earlier from $A_n$, I found that including derivatives of the logarithms reproduced the full earlier table. This prompted a direct proof from the integral. A nonzero polynomial residual, a missing boundary term or a discrepancy with the earlier table in exact arithmetic would require revisiting the derivation.

**Equation and recurrence.** Write $\theta=z\,d/dz$ and $\mathcal L=\sum_{j=0}^5 z^j P_j(\theta)$. Each row gives coefficients of $\theta,\theta^2,\theta^3,\theta^4$ in order. All constant terms vanish.

$$
\begin{array}{c|rrrr}
j &1&2&3&4\\\hline
0&0&0&-1&1\\
1&-2&-7&12&-9\\
2&-6&2&2&8\\
3&8&40&64&32\\
4&-104&-232&-168&-48\\
5&32&80&64&16
\end{array}
$$

I claim $\mathcal L I=\mathcal L F=0$. At order $n$ put $k=n-j$, summing only over $k\ge0$. Each sum below vanishes, with $P_j$ and its derivatives evaluated at $k$,

$$
\begin{aligned}
&\sum_j P_j A_k,\qquad \sum_j P_j D_k,\\
&\sum_j(P_j B_k-2P'_j A_k),\\
&\sum_j(P_j C_k-P'_j B_k+P''_j A_k).
\end{aligned}
$$

Indeed on $z^k$ times a logarithmic polynomial, $\theta$ acts as $k-\partial_L$. Compare coefficients and use $D=A/4-3/8$. In $A,B,C,D$ order the initial rows are $(1/2,0,0,-1/4)$ and $(1,-1,-1,1/4)$. From $n=2$ onward $P_0(n)=n^3(n-1)>0$. Solve first for $A,D$, then for $B,C$.

**Proof from the integral.** Simultaneous inversion of $x,y$ preserves the weight and inverts the square root ratio. Average the two forms, replacing the ratio by $(U+V)/(2\sqrt H)$. Differentiation gives

$$
I'=-\frac1{16}\int\omega\, s(1-r)^2 H^{-3/2}\,dx\,dy.
$$

On compact positive intervals $s/U,s/V$ are uniformly bounded, so each derivative is dominated by a constant times the original positive integrand. Define

$$
J_1=zs(1-r)^2,\quad J_{k+1}=2H\theta J_k-(2k+1)J_k\theta H,\qquad
W=\sum_{j=0}^5\sum_{k=1}^4 [u^k]P_j(u)\ z^j\, 2^{4-k}H^{4-k}J_k .
$$

The product rule gives $\mathcal L I=-\tfrac1{128}\int\omega W H^{-9/2}dx\,dy$. The following polynomial identity can be checked by direct expansion. Denote a row of `certificate.csv` by $(i,j,k,c)$ and put

$$
T(x,y,z)=\frac13\sum c z^k(x^iy^j-x^{6-i}y^{7-j}).
$$

With $T^*=T(y,x,z)$ the identity is the sum of one expression and its image under exchanging $x,y$,

$$
W=(1+x)\{2xH\partial_x T+(H-7x\partial_x H)T\}
 +(1+y)\{2yH\partial_y T^*+(H-7y\partial_y H)T^*\}.
$$

This is a finite integer check. Multiply both sides by 3. For each term $x^iy^j z^k$ of $T$ and each term $x^u y^v z^h$ of $H$, multiply their coefficients by $2i+1-7u$. Add at $(i+u,j+v,k+h)$ and again one step further in the first coordinate, then repeat with coordinates exchanged. On the left use the $J_k$ recurrence with $\theta$ multiplying by the degree in $z$. Each side has 548 nonzero terms and subtraction leaves none.

Multiplying the right side by $\omega/(2H^{9/2})$ gives

$$
\partial_x\left(\frac{\omega\,x(1+x)T}{H^{7/2}}\right)+
\partial_y\left(\frac{\omega\,y(1+y)T^*}{H^{7/2}}\right).
$$

Check integration by parts term by term. Each monomial in $T$ has $0\le i\le6,\ 0\le j\le7,\ 3\le i+j\le10$. At fixed $y>0$, the first flux vanishes at both ends of the $x$ range since it is $O(x^{i+1/2})$ at zero and $O(x^{i-13/2})$ at infinity. Its derivative is bounded in absolute value by a constant times $\omega(1+x)x^iy^j/H^{7/2}$ since $x|\partial_x H|/H\le2$.

- When both variables are at most 1 use $H\ge zs$ to bound this by a constant times $(xy)^{-1/2}s^{-1/2}$, which is integrable.
- When only one variable exceeds 1, $H$ grows at least quadratically in the large variable. Its exponent in the bound is at most $-3/2$ and the smaller variable has exponent at least $-1/2$.
- When both exceed 1 use $H\ge zsr$. The bound is a constant times $x^{i-4}y^{j-5}s^{-7/2}$. Integrate the larger variable first, leaving exponent $i+j-23/2\le-3/2$.

Exchanging variables covers the second term. The full integral thus vanishes.

**Circle of convergence.** Write $\mathcal L=\sum_{k=1}^4 a_k(z)\partial_z^k$ and set $p_k(z)=\sum_j z^j[u^k]P_j(u)$. Then

$$
a_4=z^4p_4=z^4(z-1)(2z-1)(2z+1)(4z^2-8z+1),\quad
a_3=z^3(p_3+6p_4),\quad
a_2=z^2(p_2+3p_3+7p_4),\quad
a_1=z(p_1+p_2+p_3+p_4).
$$

Besides $F$ and the constant, $A$ and $G=2LA+B$ also solve the homogeneous equation, by comparing logarithmic coefficients or differencing continuations around zero. These four solutions are independent since at zero they give a double logarithm, a single logarithm and two independent analytic solutions with $A_1=1$.

At a simple zero $b$ of $a_4$, put $t=z-b$. Substituting $t^u$, the lowest-power coefficient is

$$
a_4'(b)\,u(u-1)(u-2)(u-\sigma),\qquad
\sigma=3-a_3(b)/a_4'(b).
$$

The points $b=1/2,-1/2$ give $\sigma=1/2,3/2$ respectively. For integer power solutions the first three terms are free. Each later term has the nonzero multiplier above. There is also a solution starting with $t^\sigma$ with all later terms determined in the same way. The series converge since the recurrences have fixed finite lag, numerator degree at most four and denominator degree four, so their coefficients grow at most exponentially at sufficiently high orders. These four independent solutions leave no need for logarithms. Other points on the circle are ordinary. Fixing a local branch of $L$ and recovering each column from $1,A,G,F$ gives only analytic terms plus square roots times analytic functions at the positive endpoint. The negative endpoint has analytic terms plus powers of order $3/2$ times analytic functions.

Subtract the leading $(1-2z)^{1/2}$ term at the positive endpoint in each column. The remainder is continuously differentiable around the circle and its second derivative is integrable, growing at most like inverse square root distance. In the unit variable $w=2z$, take the radial limit in the Cauchy formula and integrate twice by parts to obtain remainder coefficients $O(n^{-2})$. The subtracted term has binomial coefficients $O(n^{-3/2})$ by the [gamma ratio](https://dlmf.nist.gov/5.11#iii). Thus all four series converge absolutely on the entire circle and all coefficients in the original variable are $O(2^n n^{-3/2})$.

**Why one error grows.** Put $a=1-\sqrt3/2$, where $\sigma=4$. The disk result in the previous study already makes all four homogeneous solutions analytic at $a$. Add 1 only to $C_2$, then continue exactly. The error series $E=\sum e_n z^n$ has $e_0=e_1=0,\ e_2=1$ and

$$
\mathcal L E=f,\qquad f=8z^2 .
$$

For any analytic right side differentiate the equation once at $a$. Set $a_0=0$. The polynomials above give

$$
a_j'(a)+a_{j-1}(a)=\mu a_j(a)\quad(1\le j\le4),\qquad \mu=6+8\sqrt3/3.
$$

Thus an analytic solution requires $f'(a)=\mu f(a)$. This condition is sufficient. Choose the first three Taylor coefficients freely. The equation at the point fixes the cubic term. The first derivative requires only the stated compatibility, so the quartic term is free and higher orders have nonzero indicial factors, with convergence as before.

Now $f'(a)-\mu f(a)=-4+8\sqrt3/3\ne0$. Let $Y$ be the analytic homogeneous solution starting with $(z-a)^4$. Applying the operator to $Y\log(1-z/a)$ cancels logarithms by homogeneity. The first term comes from the indicial polynomial's derivative at 4 and is $24a_4'(a)(z-a)$. Subtracting

$$
K Y\log(1-z/a),\qquad
K=\frac{f'(a)-\mu f(a)}{24a_4'(a)}
$$

from $E$ restores compatibility. The remainder is analytic since there is an analytic particular solution and every homogeneous solution is analytic here. The finite recurrence also gives the error series a positive radius at zero, and there are no further equation singularities before radius $a$. Its radius is therefore exactly $a$.

Since $-24a^4K=1/9$,

$$
e_n=\frac{a^{-n}}{9n^5}\big(1+O(n^{-1})\big).
$$

In detail the coefficient of $(1-u)^4\log(1-u)$ for $n\ge5$ is $-24/[n(n-1)(n-2)(n-3)(n-4)]$. The fifth power times the logarithm has coefficients $O(n^{-6})$. After subtracting these two terms on the unit circle in $u=z/a$, the sixth derivative of the remainder has at worst an integrable logarithmic divergence, which suffices. Other sizes of the same initial perturbation scale the error linearly.

## Evidence

**Discovery and reproduction.** Using the first 24, 48 and 128 positive orders of the [earlier table](../files/lswt-log-constant/coefficients.csv), `derive.py` solves for the 24 unknowns in the operator table, finding nullity 1 each time. It then constructs the divergence identity using ordinary derivatives. Inversion symmetry allows representatives $3\le i+j\le6$ and $1\le k\le9$ for paired monomials. The 451 equations in 198 columns have rank 177. Order columns by descending total degree and then ascending $i,k$, setting free variables to zero. `certificate.csv` gives three times the 114 nonzero coefficients.

An initial finite-degree search requiring both flux components in symmetric variables to vanish on the coincidence line failed. Integration by parts directly in $x,y$ yielded a solution. The initial failure did not exclude other solutions. `verify.py` uses the integer rules above without a symbolic library or the fitting program. Omitting each of the 114 rows in turn caused at least 16 distinct monomial mismatches every time.

**Numerics.** `recurrence.py` uses rational arithmetic through order 2048. It agrees with orders 0 through 64 of the [four columns](../files/lswt-finite-brackets/coefficients.csv) and orders 1 through 1024 of $A_n$ in the [integer table](../files/lswt-log-constant/single.csv). Six direct positive sums at $n=1025,1152,1279,1536,1791,2048$ all agree. `direct.csv` records the extra controls and `rational.csv` gives exact fractions through order 128 and at selected high orders.

`stability.csv` gives relative errors for Python double precision in the same evaluation order. The last column instead adds $2^{-52}$ to $C_2$ alone with exact arithmetic thereafter. Values below are rounded.

| Order | Double $A$ | Double $B$ | Double $C$ | Single change in $C$ |
|---:|---:|---:|---:|---:|
| 20 | 1.34e-14 | 2.36e-11 | 2.21e-11 | 2.93e-10 |
| 32 | 1.78e-8 | 3.03e-5 | 1.92e-5 | 3.55e-4 |
| 48 | 5.84 | 9.90e3 | 4.82e3 | 1.13e5 |
| 64 | 2.96e9 | 5.00e12 | 2.09e12 | 5.61e13 |

Double-precision relative errors in $A,B,C$ first reach at least 1 at orders 47, 41 and 42 respectively. `impulse.py` computes the propagated perturbation by a separate homogeneous scalar recurrence and agrees term by term with direct injection through order 160. `impulse.csv` gives $n^5 a^n e_n$, approximately 0.118129, 0.111941 and 0.111317 at orders 64, 512 and 2048, tending to $1/9$. Values computed with 44 and 88 decimal digits agree when rounded to 22 significant digits. `claim.json` only replays the indicial root calculation, detecting 4/4 manual and automatic faults.

Python 3.12.3 with SymPy 1.13.1 for rebuilding the certificate. Two runs yield 5 byte-identical tables.

```sh
python -B derive.py out ../lswt-log-constant
python -B verify.py out/certificate.csv
python -B recurrence.py ../lswt-finite-brackets out
python -B impulse.py out
```

## Uncertainties

The proof uses the specified integral representation and the earlier initial values and analyticity in the disk. I did not prove minimality of the differential order. The single-perturbation asymptotic does not predict all rounding errors in arbitrary implementations. The thresholds depend on precision and operation order. No phase of the quantum magnet is inferred.

## Open problems

Can the fractional-power amplitude at the negative endpoint be determined to obtain parity corrections to all four columns and the leading truncation error at the positive endpoint? Is there a stable calculation without exact fractions?
