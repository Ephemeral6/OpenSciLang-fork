---
statement: If the nonanalytic parts at both endpoints are the same multiplier h times A, the first correction after removing the common leading factor depends on parity, the value of h and its derivative.
method_name: First parity correction from both endpoints
method_description: Multiply y by 1/2 minus p/4 and then subtract 3d/2.
---

# Parity in the spin-wave expansion, the negative endpoint amplitude and two leading truncation errors

## Method

The [previous study](../entries/lswt-exact-recurrence.md) asked for the fractional-power amplitude at the negative endpoint. I determine it from the upper bank of the original integral along the negative real axis and derive the first parity correction to four coefficient sequences. Freezing the logarithm gives two different tail rates at the positive endpoint. Retaining too many terms of the local solutions can degrade a low-order partial sum.

**Scope.** Use the [original integral](../entries/lswt-half-expansion.md) and [finite-order expansion](../entries/lswt-finite-brackets.md). The square lattice is infinite at zero temperature and field with lattice spacing and $\hbar$ equal to 1. At each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$ with half the Pauli matrices at $S=1/2$. For order $(\pi,\pi)$ rotate the opposing local axes by $\pi$ about $x$, take $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$ and retain the quadratic Holstein–Primakoff terms through $O(S)$. There are no finite boundaries, sector projections or size extrapolations.

Write $z=1/2-g,\ w=2z,\ L=\log(4/z)$. The normalized Brillouin-zone average gives the loss of magnetization per site $\delta_N$. By the [convergence study](../entries/lswt-convergence.md) and its follow-up, for $0<z<1/2$ with $z$ the argument of the four generating functions,

$$
F=\pi^2\delta_N=A L^2+B L+C+\pi^2 D=2I-\pi^2/2,\qquad G=2LA+B,\qquad D=A/4-3/8.
$$

The functions $A,G,F,1$ solve the same fourth-order equation. The only possible singularities on the circle are $w=1,-1$. At each point there is only one independent nonanalytic local solution, with exponents $1/2,3/2$ respectively and no logarithms. Near the positive endpoint $G,F$ are analytic. I knew the earlier coefficients, the positive endpoint values and the trend of coefficient ratios through order 64. Before computing I chose 8 truncation orders, comparing no correction, only the positive endpoint, and both endpoints. I did not assume corrections would always help.

**Coefficient result.** Let $\ell=\log8,\ c_0=2\sqrt2/\pi^{3/2}$. For the columns $X=A,B,C,D$ respectively set

$$
h_X(u)=1,\quad -2u,\quad u^2-\pi^2/4,\quad 1/4,
$$

Then as $n\to\infty$,

$$
\frac{X_n}{2^n c_0 n^{-3/2}}
=h_X(\ell)+\frac{(1/2-(-1)^n/4)h_X(\ell)-3 h'_X(\ell)/2}{n}+O(n^{-2}).
$$

**First, separate the two amplitudes from the positive sum.** Let $K$ have a binomial distribution with parameters $n,1/2$, and put $S_n=n-2K,\ d_k=\binom{2k}k/4^k$. The [positive sum](../entries/lswt-log-constant.md) gives

$$
2^{-n}A_n=\mathbb E\left[\frac{|S_n|}n d_Kd_{n-K}\right].
$$

For $|S_n|\le n/2$ the [gamma ratio expansion](https://dlmf.nist.gov/5.11#iii) gives $d_k=(\pi k)^{-1/2}(1-1/(8k)+O(k^{-2}))$, hence

$$
d_Kd_{n-K}=\frac2{\pi n}
\left[1+\frac{S_n^2}{2n^2}-\frac1{2n}
+O\left(n^{-2}+S_n^4/n^4\right)\right].
$$

The probability outside this region is at most $2\exp(-n/8)$ by $\mathbb E\exp(uS_n)=(\cosh u)^n\le\exp(nu^2/2)$, which also gives $\mathbb E|S_n|^5=O(n^{5/2})$. Summing adjacent binomial differences gives $\mathbb E|S_n|=nd_{\lfloor n/2\rfloor}$. Further, $\mathbb E|S_n|^3=(2n-\mathbf1_{n\ {\rm odd}})\mathbb E|S_n|$ follows by induction from zero using equal steps of size 1 in both directions. The first absolute moment increases by $\Pr(S_n=0)$ and the third by $3\mathbb E|S_n|+\Pr(S_n=0)$. Substituting gives the stated correction for $A$.

Put $t_+=1-w,\ t_-=1+w$. Below $\sim_s$ means equality up to an analytic function at the indicated point. For nonintegral $\nu$,

$$
[w^n]\,(1-w)^\nu=\frac{\Gamma(n-\nu)}{\Gamma(-\nu)\Gamma(n+1)}
=\frac{n^{-\nu-1}}{\Gamma(-\nu)}
\left(1+\frac{\nu(\nu+1)}{2n}+O(n^{-2})\right).
$$

The negative endpoint contributes the extra factor $(-1)^n$. Termwise matching is valid because both endpoints have convergent half-integer expansions. After sufficiently many terms are subtracted, derivatives up to any prescribed finite order are integrable on the circle, allowing the earlier integration-by-parts bound. Match the leading term, then the constant and alternating parts at the next order, to obtain

$$
A\sim_s -\frac{4\sqrt2}\pi\,t_+^{1/2}(1-t_+/12+O(t_+^2)),\qquad
A\sim_s -\frac{2\sqrt2}{3\pi}\,t_-^{3/2}(1+O(t_-)).
$$

**Second, determine the other columns from the upper bank of the negative axis.** In the previous integral set $x=\exp(u+v),\ y=\exp(u-v)$ and average the original and simultaneously inverted $x,y$ forms. Write $b=\cosh v,\ c=-wb$ to obtain

$$
I=\frac14\int_{\mathbb R^2}
\frac{\cosh u-c}{\sqrt{e^{-u}-c}\sqrt{e^u-c}}\frac{du\,dv}{\cosh u+b}.
$$

The two roots are positive at $w>0$ and continued separately in the upper half-plane. For boundary values at real negative arguments near $w=-1$ we can pass to the limit under the integral. Indeed each square root ratio before averaging has modulus at most 1 plus the square root of the corresponding absolute ratio at the real parameter, since the same imaginary part was added on top and below. For bounded $v$ only inverse square roots near $u=\pm\log c$ and exponentially decaying tails need control. For large $|v|$ use symmetry to take $u\ge0,\ p=u-\log c$. When $c\ge2$ a bound is a constant times

$$
\frac{1+|e^p-1|^{1/2}+|e^p-1|^{-1/2}}{c(1+e^p)}
$$

Its integral over $p\ge-\log c$ is $O((1+\log c)/c)$, integrable in $v$. This also gives the required local control for continuation.

Write $t=1+w$, so $c=(1-t)b$. Only $|u|<|\log c|$ contributes to the real part, since the radicands outside have opposite signs. If both are negative inside, the product of roots is negative too. Substituting $\sinh(u/2)=|c-1|y/(2\sqrt c)$ gives

$$
\begin{aligned}
\Re F^+&=\frac12\int_{\mathbb R}|c-1|\,J(c,b)\,dv-\frac{\pi^2}2,\\
J(c,b)&=\frac1{\sqrt c}\int_{-1}^1
\frac{1-(c-1)y^2/(2c)}
{(1+b+2dy^2)\sqrt{1+dy^2}\sqrt{1-y^2}}\,dy,\quad
d=\frac{(c-1)^2}{4c}.
\end{aligned}
$$

Replacing the absolute value by $c-1$ gives a function analytic near $t=0$. For bounded $b$ use continuity and compactness. For sufficiently large $b$, on a small complex neighborhood $\Re d$ is positive and comparable to $b$, giving $J=O(b^{-3/2})$ uniformly. Thus for $t<0$ the real part equals this analytic function. For $t>0$ add

$$
\Delta(t)=\int_{c<1}(1-c)J(c,b)\,dv
=\frac{2\sqrt2\pi}3\,t^{3/2}+O(t^{5/2}).
$$

Indeed after $\sinh(v/2)=q\sqrt{t/(2(1-t))}$ we have $-1<q<1,\ c=1-t+tq^2,\ dv=\sqrt{2t}\,dq/\sqrt{1-t+tq^2/2}$. Taking $J(1,1)=\pi/2$ and integrating $1-q^2$ gives the leading term.

Write the leading nonanalytic term of $F^+$ as $K t^{3/2}$. From $t>0$ through the upper half-plane to $t<0$ it becomes $-iK|t|^{3/2}$. Analyticity of the real part on the negative side gives $\Im K=0$, while $\Delta$ on the positive side gives $K=2\sqrt2\pi/3$. Comparison with $A$ and uniqueness of the nonanalytic local direction now show that the entire combination $F^++\pi^2 A$ is analytic there.

Now $L=\ell_--i\pi,\ \ell_-=\log(-4/z)$. Comparing real and imaginary parts gives analyticity of both $B+2\ell_- A$ and $C-(\ell_-^2-\pi^2/4)A$ at the negative endpoint. The positive endpoint result already holds with $\ell_+=L$. Thus the same function $h_X$ times $A$ describes the nonanalytic part at either endpoint, with $\ell_\pm=\ell-\log(1-t_\pm)$. The first change in the multiplier at the positive endpoint contributes $-3h'_X(\ell)/2$ since $\Gamma(-1/2)/\Gamma(-3/2)=-3/2$. Combining this with the first step proves the coefficient formula.

**Third, errors in partial sums at the positive endpoint.** Freeze the logarithm at $\ell$ and expand only

$$
G_* = B+2\ell A,\qquad F_*=\ell^2 A+\ell B+C+\pi^2D
$$

in $w$. Their values at $w=1$ equal those of $G,F$ respectively. The substitution is valid for values at this point only. By the preceding steps the nonanalytic multipliers are $2\log(1-t_\pm)$ and $\log^2(1-t_\pm)$. Hence the positive endpoint exponents rise to $3/2,5/2$ and the negative ones to $5/2,7/2$ respectively. The leading $[w^n]$ terms are $3c_0 n^{-5/2}$ and $(15/4)c_0 n^{-7/2}$. Write $R_N$ for the value less the partial sum through order $N$. Thus

$$
R_N(G_*)\sim 2c_0 N^{-3/2},\qquad R_N(F_*)\sim (3/2)c_0 N^{-5/2}.
$$

Generate both half-integer series for $A$ from the previous equation. Specifically set $b=\pm1/2,\ t=1-z/b$ and replace $\theta$ by $(t-1)\partial_t$. After specifying exponent $\sigma$ and the leading term, divide at each order by the appropriate indicial factor. Multiply by the logarithmic factors above and take the first $k$ nonanalytic terms at each endpoint. For each $a(1-\epsilon w)^\nu$, add to the original partial sum

$$
a\left[(1-\epsilon)^\nu-\sum_{j=0}^N(-\epsilon)^j\binom\nu j\right],\qquad\epsilon=1,-1.
$$

This uses a finite set of terms without evaluating the entire negative endpoint local series at the opposite end. For fixed $k$ the first remaining half-integer powers give corrected errors $O(N^{-3/2-k})$ and $O(N^{-5/2-k})$ respectively. Monotonic improvement with $k$ at fixed $N$ is not guaranteed.

## Evidence

**Checking the negative endpoint.** `branches.py` produces `local.csv` with the first 13 nonanalytic terms of $A,G_*,F_*$ at each endpoint after factoring out $\sqrt2/\pi$. Independently `cut.py` expands the integral for $\Delta/(\pi\sqrt2\,t^{3/2})$. Set $X=q^2,\ Y=y^2$. After substitution the rational and root factors give

$$
\frac{(2c-(c-1)Y)(1-t)}
{(2c(1-t+c)+(1-t)(c-1)^2Y)\sqrt{(1-t+tX/2)(c+(c-1)^2Y/4)}},\quad c=1-t+tX.
$$

For radicand $H$ use $2Hf'+H'f=0$ to get coefficients of $f=1/\sqrt H$. Integrate $X^iY^j$ by replacing it with $4d_j/((2i+1)(2i+3))$, including the weight $1-q^2$. All 13 terms in `cut.csv` match the negated tabulated coefficients of $A$ at the negative endpoint. The first three are $2/3,19/30,303/560$. Reversing the sign fails every comparison.

**High orders and tails.** `endpoint.py` uses the previous rational recurrence. The original selection was $N=16,32,64,128,256,512,1024,2048$. After inspecting the results I added the preceding order at each point to check odd indices too. `coefficients.csv` tests the correction after subtracting the leading term and multiplying by $n$ in the coefficient formula. For instance $A$ gives 0.750627 and 0.250749 at orders 2047 and 2048, approaching 0.75 and 0.25 respectively. `tails.csv` calculates errors against $G(1/2)=\Gamma(1/4)^4/(4\pi^2),\ F(1/2)=\pi(G(1/2)-\pi)/2$. At $N=2048$ the ratios of actual errors to their leading terms for $G_*,F_*$ are 0.999878 and 0.999797.

`corrected.csv` covers $k=1,2,3,5,9,13$ with `last` equal to $k-1$. Approximate absolute errors at $k=13$ are as follows.

| Column | $N$ | Raw | Positive only | Both |
|---|---:|---:|---:|---:|
| $F_*$ | 15 | 8.63e-4 | 8.06e-3 | 1.65e-1 |
| $F_*$ | 16 | 7.37e-4 | 7.11e-4 | 5.29e-3 |
| $F_*$ | 64 | 2.31e-5 | 3.94e-9 | 9.74e-17 |
| $G_*$ | 64 | 1.98e-3 | 1.46e-7 | 1.49e-16 |
| $F_*$ | 2048 | 4.01e-9 | 6.97e-16 | 9.04e-41 |

The first two rows are the only tested cases where the correction from both endpoints is worse than the raw sum. Even with both endpoints at $N=16$, the error for $F_*$ with $k=5$ is about 3.21e-6, better than with $k=13$. `plot.py` produces `corrections.png` for three original orders.

![Errors after keeping several terms at each endpoint for different truncation orders. Zero means no correction. The vertical scale is logarithmic.](../files/lswt-circle-asymptotics/corrections.png)

Python 3.12.3, SymPy 1.13.1, python-flint 0.9.0 (FLINT 3.6.0), Pillow 10.2.0 and Matplotlib fonts for plotting. Compute rational coefficients and binomial partial sums exactly and then use 384-bit and 640-bit ball arithmetic. All 480 final interval comparisons overlap. Two runs produced 5 byte-identical tables and the same figure. `claim.json` only replays arithmetic for the first parity correction, detecting 9/9 manual and automatic errors.

```sh
python -B branches.py out
python -B cut.py out out
python -B endpoint.py out
python -B plot.py out corrections.png
```

## Uncertainties

The amplitudes rely on the earlier differential equation and local solution structure. The asymptotic errors do not provide explicit bounds for arbitrary finite orders. Direct enclosures of errors in the tables are possible here because the endpoint values are known. Numerical results still depend on FLINT and the code, without formal verification. The negative endpoint concerns analytic continuation and gives no phase prediction on the other side.

## Open problems

Without knowing the endpoint value in advance, can a computable error bound select the number of terms per endpoint and reject corrections that increase error at low orders?
