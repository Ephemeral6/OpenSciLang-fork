---
statement: For a positive order n, the number s of binary ones and the number v of trailing ones determine the exact 2-adic valuation of the integer Z_n.
method_name: Binary valuation of the spin-wave coefficients
method_description: Multiply s minus one by three and add the larger of v minus one and zero.
---

# The 2-adic valuation conjecture for spin-wave log coefficients holds, and both normalized sequences have the same least period

## Method

The [previous study](../entries/lswt-log-constant.md) derived a positive sum from the square-lattice spin-wave integral, proved integrality and parity, and conjectured exactly how many factors of 2 occur at each positive order. I prove the conjecture and give a short sum to compute residues.

**Scope.** Use the [original integral](../entries/lswt-half-expansion.md) and the [order-by-order remainder bound](../entries/lswt-finite-brackets.md). The square lattice is infinite at zero temperature and field, with lattice spacing and $\hbar$ set to 1. From each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$, with half the Pauli matrices at $S=1/2$. For order $(\pi,\pi)$ rotate the opposing local axes by $\pi$ about $x$, use $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$, and keep the quadratic Holstein–Primakoff terms through $O(S)$. There are no finite boundaries, sector projections or size extrapolations.

Let $e=1/2-g>0$ and $L=\ln(4/e)$. The magnetization loss per site is $\delta_N=\tfrac12(\langle A/\sqrt{A^2-B^2}\rangle-1)$, with $A=1-g+g\cos k_x\cos k_y$ and $B=(\cos k_x+\cos k_y)/2$, averaged with normalized measure on $[-\pi,\pi]^2$. Let $A_n$ denote the coefficient of $e^nL^2$ in $\pi^2\delta_N$. I use the previous coefficient formula, controlled to every finite order, without fresh quadrature.

**Result.** Write $q_j=\binom{2j}j$ and let $s_2(n)$ count digits equal to 1 in binary. For nonzero integers $v_2$ counts factors of 2, and for rationals it subtracts the denominator count from the numerator count. For every $n\ge1$,

$$
Z_n=4^{n-1}A_n=\frac12\sum_{k<n/2,\ k\ge0}\frac{n-2k}{n}\binom nk q_k q_{n-k},
\qquad
v_2(Z_n)=3(s_2(n)-1)+\max(0,v_2(n+1)-1).
$$

Further define

$$
E(m)=\frac{8Z_{2m}}{q_{2m}q_m^2}\quad(m\ge1),\qquad
O(m)=\frac{2Z_{2m+1}}{(m+1)q_{2m+1}q_m^2}\quad(m\ge0).
$$

Both have odd denominators and equal 1 modulo 4. Their least positive period modulo $2^b$, in the index $m$, is 1 for $b=1,2$ and exactly $2^{b-1}$ for $b\ge3$. For example modulo 8, $E(1),\ldots,E(4)$ give $1,1,5,1$ and $O(0),\ldots,O(3)$ give $1,5,5,5$. I had seen the previous checks through order 1024 and examined small-modulus residues during the derivation. The tests were not blind.

**From a half sum to a full sum.** Let $m=\lfloor n/2\rfloor,\ c=n-1-m$. Use $(u)_j$ for a rising factorial and $p_t(x)=\prod_{i=0}^{t-1}(x-i)$ for a falling factorial. An empty product is 1. Put $w_j=(1/2)_j/(1/2-n)_j$. Apply [Pfaff–Saalschütz](https://dlmf.nist.gov/16.4.E3) with terminating parameter $-k$, other upper parameters $k-n,1/2$ and lower parameters $1,1/2-n$. This gives

$$
\sum_{j=0}^k\binom kj\binom{n-k}j w_j
=\frac{(1+n-k)_k(1/2)_k}{(1)_k(1/2+n-k)_k}
=\frac{q_kq_{n-k}}{q_n}.
$$

Substitute in $Z_n$ and exchange sums. At fixed $j$ put $r=n-2j,\ l=k-j$. The product of three binomials becomes $\binom n{2j}q_j\binom rl$. Use

$$
\frac{r-2l}{r}\binom rl=\binom{r-1}l-\binom{r-1}{l-1}
$$

to telescope over $0\le l<r/2$, with a negative lower index giving zero. The remainder is $\binom{r-1}{m-j}$ by symmetry in the even case. Including $r/n$ and the preceding factors gives $\binom{n-1}m\binom mj\binom cj$. Thus

$$
Z_n=\frac{q_n}{2}\binom{n-1}m^2 H_n,\qquad
H_n=\frac{\sum_{j=0}^c\binom mj\binom cj w_j}{\binom{n-1}m}.
$$

Consequently $E(m)=H_{2m},\ O(m)=H_{2m+1}/(m+1)$. Apply [Chu–Vandermonde](https://dlmf.nist.gov/15.4.E24) to write

$$
w_j=\sum_{t=0}^j(-1)^t\binom jt\frac{(-n)_t}{(1/2-n)_t}.
$$

Replace $\binom mj\binom jt$ by $\binom mt\binom{m-t}{j-t}$ and take the ordinary binomial convolution in $j$. After dividing by $\binom{n-1}m$, the weighted mean of $\binom jt$ is $p_t(m)p_t(c)/(t!p_t(n-1))$. Using $p_t(n)/p_t(n-1)=n/(n-t)$ gives

$$
H_n=\sum_{t=0}^c\frac{(-2)^t}{t!}
\frac{p_t(m)p_t(c)\,n}{(n-t)\prod_{i=0}^{t-1}(2n-1-2i)}.
$$

**Cancellation and extension.** Substitute $(n,m,c)=(2x,x,x-1)$ and $(2x+1,x,x)$ in term $t$ of the last expression, denoting the results by $U_t(x),V_t(x)$ respectively. Cancel before evaluating. The terms of order zero are 1. For $t\ge1$, if $n-t$ has even coefficients, write it as $2(x-u)$. For $U_t$ we have $u=t/2$. Cancel the factor in $p_t(x-1)$ and take the 2 from the numerator $2x$. For $V_t$ we have $u=(t-1)/2$. Cancel a factor in one copy of $p_t(x)$ at the cost of an extra factor 2. The remaining linear denominator factors all reduce to the constant 1 modulo 2. Terms extended beyond $t>c$ still vanish at the required integer points. If a zero factor cancels, the other falling factorial still vanishes.

Work modulo powers of two in the ring of rationals with odd denominators. Denominators of rational functions are also taken to reduce identically to 1 modulo 2, allowing evaluation and divided differences at integers. Since $v_2(t!)=\sum_{j\ge1}\lfloor t/2^j\rfloor=t-s_2(t)$, at least $s_2(t)$ explicit factors of 2 remain after cancellation except for $V_t$ at odd $t$, which has one fewer. Hence $E(m)$ is a unit. The odd sequence still requires an explanation of division by $m+1$.

**The extra factor from finite polynomials.** At $x=-1$,

$$
V_t(-1)=\frac{2^t t!}{(t+1)(2t+1)!!}
=\frac{4^{t+1}}{2(t+1)^2q_{t+1}}.
$$

Let $P_N(z)=\sum_{t=0}^{N-1}V_t(-1)z^{t+1}$. This is the degree $N$ truncation of $P(z)=(\arcsin\sqrt z)^2$. Direct differentiation gives $2z(1-z)P''+(1-2z)P'=1$, with zero constant term for the solution, giving the displayed coefficients by recurrence. The double angle formula near real zero yields $P(4z(1-z))=4P(z)$. Thus

$$
P_N(4z(1-z))-4P_N(z)
$$

has zero coefficients through degree $N$. Higher coefficients come only from odd-denominator multiples of $4^k z^k(1-z)^k$ where $2k\ge N+1$, so all are divisible by $2^{N+1}$. Substituting $z=1$ only in this polynomial gives $P_N(1)\equiv0\pmod{2^{N-1}}$. This uses no real or 2-adic limit of an infinite series at 1.

Put $R_t(x)=(V_t(x)-V_t(-1))/(x+1)$. On clearing denominators the numerator contains $x+1$. At any desired precision and for finitely many indices we can take a common sufficiently large $N>m$ so that

$$
O(m)=\sum_{t=0}^{N-1}R_t(m)+\frac{P_N(1)}{m+1}
\equiv\sum_{t=0}^{N-1}R_t(m)\pmod{2^{N-1-v_2(m+1)}}.
$$

We have $R_0=0,\ R_1(x)=-(6x+1)/(3(4x+1))$. From $t=2$ onward at least one explicit factor of 2 in $V_t$ survives taking this divided difference. Thus $O(m)$ is also a unit. The factorial formula gives $v_2(q_j)=s_2(j)$. Substituting in the definitions of $E,O$ proves the conjecture, with extra factor count $v_2(m+1)=v_2(n+1)-1$ for odd orders.

**Least period.** For an even positive step $h$ put $D_hF(x)=(F(x+h)-F(x))/h$. For the above functions with denominators identically 1 modulo 2, clearing denominators and cancelling $h$ makes $D_hF$ modulo 2 the formal derivative of the reduced polynomial. To compute divided differences of $E,O$ modulo 4, first use a common truncation so large that both endpoint remainders are divisible by $2^{2+v_2(h)}$.

The table lists every term that can contribute to values or divided differences modulo 4. Each row is a congruence of rational functions after cancellation and is valid inside divided differences. The term $U_1$ already contains a factor 4.

| Term | Modulo 4 |
|---|---|
| $U_0$ | $1$ |
| $U_2$ | $2x^3(x+1)$ |
| $R_1$ | $1+2x$ |
| $R_2$ | $2x^2(x+1)$ |
| $R_3$ | $2x^4$ |

For example $U_2=2x^2(x-1)(x-2)/((4x-1)(4x-3))$. Modulo 2, $V_2/2,\ V_3/2$ become $x^2(x+1)^2,\ x^4(x+1)$ respectively, giving the corresponding two divided differences. The term $U_3$ already contains a factor 4. For $t\ge4$ the numerators of $U_t/2,\ V_t/2$ modulo 2 are both divisible by $x^3(x+1)^3$. Across two runs each of $t$ consecutive integer offsets, each parity occurs at least four times in total, and at most one factor cancels. Hence $R_t/2$ still contains $x^2(x+1)^2$. These polynomials and their first derivatives vanish at both residues, so omitted terms contribute neither to integer values nor to even-step divided differences modulo 4.

Adding the entries gives $E(m)\equiv O(m)\equiv1\pmod4$ and

$$
D_h E(m)\equiv 2m,\qquad D_h O(m)\equiv 2(m+1)\pmod4
$$

on their respective domains. Thus for $b\ge3$ the step $h=2^{b-1}$ is a period. At half this step choose odd $m$ for $E$ and even $m$ for $O$. The difference then has valuation exactly $b-1$, precluding this period. The positive difference of two periods is a period, so the least period divides any known period. For a power of 2, ruling out half the period rules out every shorter period. For $b\ge3$, restricting to those odd or even indices within one period, every pairwise difference has a valuation exceeding that of the index difference by 1. Thus each restricted sequence visits all residue classes equal to 1 modulo 4 exactly once.

**Short sum.** Modulo $2^b$ only terms $0\le t<2b$ of $U_t$ for $E$ and $R_t$ for $O$ are needed. Indeed $U_t(m)$ has at least $t$ factors of 2 since it retains a full factor $p_t(m)$ divisible by $t!$. For $R_t$, remove the explicit factors of 2 above from $V_t$ and write the result as $p_t(x)Q_t(x)$. In the divided difference relative to $-1$, one term contains $p_t(m)$ and the other $Q_t(-1)$. The latter retains all factors of 2 from $t!$ for even $t$ and loses at most $v_2((t+1)/2)$ of them for odd $t$ due to the cancelled linear factor. In total $R_t(m)$ has at least $t-v_2(t+1)\ge\lfloor t/2\rfloor$ factors of 2. This first uses a large truncation to remove the remainder and then discards these high terms.

## Evidence

Some direct controls are $Z_1=1,\ Z_2=3,\ Z_3=16$. The third order has 4 factors of 2. Omitting the correction gives only 3. At $n=4095$ there are 12 digits equal to 1 in binary and the valuation is 44. The next order $n=4096$ produces an odd integer. Extension to order zero fails since $A_0=1/2$ gives $Z_0=1/8$.

- `orders.py` uses an integer recurrence for adjacent terms of the original positive sum through order 4096, checking each division for a remainder. The integers computed for `orders.csv` agree individually with the first 1024 orders of the [earlier table](../files/lswt-log-constant/single.csv). The first 192 orders also agree with exact fractions from both transformations. Every valuation matches and removing the correction gives 1024 errors. The residues modulo 4096 from direct normalization (`full`) and from just 24 terms (`short`) agree throughout.
- `periods.csv` checks $1\le b\le11$ with 2048 entries per column. For $3\le b\le11$ it also checks failure of half the period and coverage of residues after restricting parity. All 1047552 same-parity index pairs per column satisfy the even-step formula. At $b=11$ each column has 1024 comparisons at the predicted period without a discrepancy. A half-period shift yields 768 mismatches in each column. `partial.csv` gives valuations of $P_N(1)$ for $1\le N\le256$, all at least $N-1$.
- `algebra.py` independently cancels common factors by integer polynomial gcd. `rational.csv` spans 128 terms across the two columns at $1\le t\le64$, checking odd denominators, low-term congruences and high-term cancellation. `duplication.csv` directly composes 66 truncated polynomials, testing low-degree vanishing and high-degree divisibility at $N=1,\ldots,64,128,256$. `claim.json` replays the valuation arithmetic with binary counts supplied, detecting 8/8 manual and automatic faults.

Python 3.12.3 with SymPy 1.13.1 for symbolic checks. The two runs produced 5 byte-identical tables.

```sh
python -B orders.py ../lswt-log-constant out
python -B algebra.py out
```

## Uncertainties

The valuation and period proofs apply to the specified positive sum. Its identification with spin-wave coefficients relies on the cited integral expansion, which I have not independently reverified here. The programs perform finite checks without formal verification of the proof. This result does not determine a phase of the quantum magnet.

## Open problems

Do the two other series, for the single logarithm and the rational constant term, also converge in $|e|<1/2$? If a nearer singularity occurs, can its origin be found in the integral?
