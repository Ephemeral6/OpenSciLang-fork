---
statement: For positive integer n, take 0 ≤ 2k ≤ n, u=d_k and v=d_{n−k}. The two inner sums in the single-sum derivation add to (n−2k)uv/n.
method_name: Combining the inner sums of a double constant term
method_description: Multiply the product of normalized central binomial coefficients u and v by n−2k and divide by n.
---

# Two spin-wave loss coefficients on the square lattice differ by a factor of four at every positive order and admit one positive sum

## Method

The [previous study](../entries/lswt-finite-brackets.md) asked whether the ratio observed at the first 64 positive orders on the Néel side persists. Put $e=1/2-g>0,\ L=\ln(4/e)$ and write

$$
\pi^2\delta_N\sim\sum_{n\ge0}e^n(A_n L^2+B_nL+C_n+D_n\pi^2),\qquad
d_j=\binom{2j}j/4^j .
$$

**Result.** For every $n\ge1$,

$$
A_n=4D_n=\sum_{k=0}^n\binom nk\frac{|n-2k|}{n}\,d_kd_{n-k}>0 .
$$

The number $4^{n-1}A_n$ is an integer, odd precisely when $n$ is a power of 2. Order zero is a counterexample, with $A_0=1/2,\ D_0=-1/4$. The power series for the two columns each have radius $1/2$. The proof first expresses the log coefficient of a moment as a sum of two contour integrals. It then expresses the $\pi^2$ coefficient in the tails through squares of the same integrals and finally cancels binomial terms.

**Scope and starting formula.** I follow the [original integral](../entries/lswt-half-expansion.md) and the previous study. Use the infinite square lattice at zero temperature and field with lattice spacing and $\hbar$ equal to 1. From each site take $J_1=1$ along $(1,0),(0,1)$ and $J_2=g$ along $(1,1),(1,-1)$, summing $J_{ij}\mathbf S_i\cdot\mathbf S_j$ once per bond. The spin quantum number is $S$, with half the Pauli matrices at $S=1/2$. For $(\pi,\pi)$ order rotate the local axes of reversed spins by $\pi$ about $x$, use $S'^z=S-a^\dagger a,\ S'^+=\sqrt{2S}a$ and keep the Holstein–Primakoff Hamiltonian through the quadratic terms of order $O(S)$. There are no finite boundaries, sector projections or size extrapolations.

Consider magnetization loss per site $\delta_N=S-m=\tfrac12(\langle A/\sqrt{A^2-B^2}\rangle-1)$ with $A=1-g+g\cos k_x\cos k_y,\ B=(\cos k_x+\cos k_y)/2$ and normalized averaging over $[-\pi,\pi]^2$. Compare asymptotic coefficients through any finite order using the previous finite rectangle and tail bounds. I saw the earlier coefficients before deriving the identity. I would revisit the derivation if the two coefficient extractions differed at any order or failed to reproduce the exceptional constant term.

Let $\beta_0=1,\ \beta_j=d_j/(1-2j)$ be the coefficients of $(1-z)^{1/2}$, with $d_j$ those of $(1-z)^{-1/2}$. In the preceding notation,

$$
I=\frac{\pi^2}2(\delta_N+1/2)=\sum_{i,j\ge0}d_i\beta_j M_{ij}^2,\qquad
M_{ij}=\int_0^\infty\frac{t^is^j}{1+x^2}\sqrt{\frac{1+ex^2}{e+x^2}}\,dx,
\quad t=\frac e{e+x^2},\quad s=\frac{ex^2}{1+ex^2}.
$$

**Two constant terms.** Write $\mathrm{CT}$ for the constant term in $t$, expanding first in $e$ on a fixed small circle. Set

$$
v=\frac{1-t}t,\quad f(t)=\frac{e^2v}{1+e^2v},\quad
G(t)=\frac{\sqrt{1+e^2v}}{1+ev},\quad H(t)=\frac1{(1+ev)\sqrt{1+e^2v}} .
$$

Here $s=f(t),\ f(f(t))=t$. Define

$$
X_{ij}=\mathrm{CT}\frac{t^i f(t)^jG(t)}{\sqrt{1-t}},\qquad
Y_{ij}=\mathrm{CT}\frac{t^j f(t)^i eH(t)}{t\sqrt{1-t}} .
$$

Expanding each power of $e$ into a polynomial in $v$ gives $X_{ij},Y_{ij}=O(e^{i+j})$. For instance terms in $X$ contain $e^{2j+2a+b}v^{j+a+b}$ with $a,b\ge0$, and contributing to the constant term requires $j+a+b\ge i$. For $Y$ use $e^{1+2i+2a+b}v^{i+a+b}$ and $i+a+b\ge j-1$. The sums involving them below are finite at each order.

**Step one. Contour difference and log coefficient.** Put $r=-e/(1-e)$. Write $[L]$ for extraction of the linear log coefficient, retaining the series in $e$. I will show

$$
X_{ij}-Y_{ij}=r^{i+j},\qquad [L] M_{ij}=(X_{ij}+Y_{ij})/2 .
$$

Take $0<e<1/10$. Write $X$ as a positively oriented integral on $|t|=1/2$ divided by $2\pi i$, with differential

$$
t^if(t)^j\frac{\sqrt{1+e^2v}}{(e+(1-e)t)\sqrt{1-t}}\,dt .
$$

Choose branches positive on the positive real segment. Substituting $t=f(s)$ gives the negative of the corresponding differential for $Y$, as can be checked using $v(f(s))=1/(e^2v(s))$. The image of the positive circuit $|s|=1/2$ is a clockwise small circle enclosing the cut $[-e^2/(1-e^2),0]$. Indeed $f$ maps the segment outside the circle, and on the image circle $|t|\le3e^2/(1-3e^2)<|r|$. Thus $Y$ equals the positively oriented inner integral. The only pole between the circles is $t=r$. Since $f(r)=r$ and the square-root ratio there is $1-e$, the residue is $r^{i+j}$. This proves the first identity.

For the second identity write $a=e^2,\ b=1-a$ and define

$$
T_n=\int_0^{\pi/2}\frac{\cos^{2n}\theta}{\sqrt{1-b\sin^2\theta}}\,d\theta,\qquad
J_n=\mathrm{CT}\frac{t^n}{\sqrt{(1-t)(1+e^2v)}} .
$$

Then $[L]T_n=J_n$. At $n=0$ each is $\sum_{k\ge0}d_k^2 e^{2k}$ by the [elliptic integral expansion](https://dlmf.nist.gov/19.12) and the binomial expansion respectively. At $n=1$, $T_1=-e\,dT_0/de$ follows by [elliptic integral differentiation](https://dlmf.nist.gov/19.4), and $J_1=-e\,dJ_0/de$ by extracting coefficients. The derivative $dL/de=-1/e$ contributes no log. At higher indices put $P=t(1-t)(a+bt)$. Integrating $d(t^{n-1}\sqrt P)$ gives zero on both the real segment and the contour, so both sequences satisfy

$$
(2n+1)bZ_{n+1}=2n(b-a)Z_n+(2n-1)aZ_{n-1},\qquad n\ge1.
$$

Adding and cancelling from the definitions gives $X_{n0}+Y_{0n}=(1+e)J_n$ and $eY_{0n}+(1-e)Y_{0,n+1}=eJ_n$. Put $W=(X+Y)/2$. Since $W_{n0}=X_{n0}-r^n/2,\ W_{0n}=Y_{0n}+r^n/2$ and $e+(1-e)r=0$, both identities still hold for the corresponding entries of $W$. These are precisely the two axis recurrences of the previous work for $M$ after extracting $[L]$, determining both axes uniquely. The interior follows from the common recurrence induced by $(1-e^2)ts=e^2(1-t-s)$, proving the second identity.

**Step two. Extracting $\pi^2$ from the tails.** For a rational plus a rational times $\pi^2$, write $[\pi^2]$ for the second rational. Define

$$
d(z)=\frac{\Gamma(z+1/2)}{\sqrt\pi\,\Gamma(z+1)},\quad
b(z)=\frac1{2zd(z)},\quad a(z)=d(z)b(z)^2 .
$$

At positive integers these give the previous $d_n,b_n,a_n$. Consider a rational function $R$ with rational coefficients, bounded at infinity, with poles only at positive integers of order at most two and at $-1$ of order at most one. Take a positive integer $K$ above all poles. Then

$$
8[\pi^2]\sum_{n\ge K}a(n)R(n)
=4\sum_{j\in\mathbb Z}[(z-j)^{-2}]\ a(z)R(z).
$$

The right extracts the second-order Laurent coefficient and the sum is finite. For $R=1,(z+1)^{-1},(z-1)^{-1},(z-1)^{-2}$ the values on both sides are $1,1/2,-1,3$ respectively. On the left use the three starting sums and $Z_1$ of the previous work. Removing finitely many terms leaves the result unchanged. On the right use the double-pole coefficient $1/4$ of $a(z)$ at 0, its residue $-1/8$ at $-1$ and $a(1)=1/2$, from [gamma poles](https://dlmf.nist.gov/5.2) and [recurrence](https://dlmf.nist.gov/5.5).

Both sides are invariant under replacing $R(z)$ by $a(z-1)R(z-1)/a(z)$, shifting the summation index and all integer poles respectively. The ratio is $a(z-1)/a(z)=z(z-1/2)/(z-1)^2$. Shift simple and double poles starting at the pole at 1. Each shift adds poles only at 1 besides the shifted pole, with nonzero highest-order coefficient at the new location. Induction and partial fractions give the formula.

**Application to the two strips.** At any fixed order the previous calculation needs only a finite rectangle and two strips. The rectangle comes from the log expansions of $K,E$ and rational recurrences, with coefficients in $\mathbb Q[L]$ and no explicit $\pi^2$. The strips after summation at each order have coefficients in $\mathbb Q+\pi^2\mathbb Q$ and contain no $L$. At a given order one can enlarge the rectangle to exceed all negative powers needed there as follows.

For the first strip fix $j$. At each order expand $f(t)^jG(t)$ into a linear combination of $t^{-h}$ with $h\ge0$. Under $x=\sqrt e\sinh u$, $t=\operatorname{sech}^2u$, integration of a monomial gives $b(n-h)$ for sufficiently large $i=n$. For two terms $h,l$ in the square use the product

$$
a(z)R(z)=d(z)b(z-h)b(z-l).
$$

Since $b(z-1)/b(z)=(z-1/2)/(z-1)$ the function $R$ satisfies the conditions. The residue of $b(z)$ at $-k$ is $d_k/2$ for $k\ge0$. At negative integers the zero of $d(z)$ cancels one order. Thus the right side is exactly

$$
\sum_{i\ge0}d_i d_{h-i}d_{l-i},\qquad d_v=0\quad(v<0) .
$$

Here $d_{h-i}$ is $\mathrm{CT}\,t^{i-h}/\sqrt{1-t}$. Superposition gives $\sum_i d_i X_{ij}^2$.

For the second strip fix $i$ and put $j=n+1$. After reciprocal substitution expand $f(t)^i eH(t)$ similarly, again integrating to $b(n-h)$. Since $\beta_{n+1}=-d_n/(2(n+1))$ the product acquires a factor $-1/(2(z+1))$. Now $-d(z)/(2(z+1))$ tends to 1 at $z=-1$, supplying precisely $\beta_0$. The result is $\sum_{j\ge0}\beta_jY_{ij}^2$. Dropping that negative-integer contribution invalidates the identity.

Combining both strips and step one as formal series gives

$$
8[\pi^2]I=\sum_{i,j}d_i\beta_j(X_{ij}^2+Y_{ij}^2),\qquad
4[L^2]I=\sum_{i,j}d_i\beta_j(X_{ij}+Y_{ij})^2 .
$$

Since $\sum d_i\beta_j(X_{ij}-Y_{ij})^2=(1-r^2)^{-1/2}(1-r^2)^{1/2}=1$, it follows that $16[\pi^2]I-4[L^2]I=1$. Applying $\pi^2\delta_N=2I-\pi^2/2$ yields

$$
\sum_{n\ge0}(D_n-A_n/4)e^n=-3/8.
$$

**Step three. Reduction to a single sum.** The identities also give $\sum A_n e^n$ as $\sum d_i\beta_j(X_{ij}^2+Y_{ij}^2)-1/2$. Write each as a double constant term and change variables to $v=(1-t)/t$ and the corresponding $w$. After summation put $x=-ev,\ y=-ew$. Then

$$
\sum A_ne^n+\frac12=
\mathrm{CT}_{x,y}\frac{Q+xy/Q}{(1-x)(1-y)},\qquad
Q=\sqrt{\frac{1-e(x+y)}{1-e(1/x+1/y)}} .
$$

In detail, summation of the $X^2$ part introduces $\sqrt{(1-f(t)f(u))/(1-tu)}$. Replace $dt/t$ by $-dv/(1+v)$. After both changes of variables, extracting the constant term with measures $dv/v,\ dw/w$ leaves

$$
\frac{\sqrt{1+e^2(v+w)}}{(1+ev)(1+ew)\sqrt{1+1/v+1/w}}.
$$

The $Y^2$ part inverts the square-root ratio and adds the factor $e^2vw$. The original small circles map to clockwise large circles. Reversing orientations cancels the differential signs. One can first take radius $1/5$ so that $|v|,|w|\ge4$, then choose positive $e$ small enough for $|ev|,|ew|<1$. All these binomial and geometric series expand uniformly. After extracting the constant term, rescaling does not change the power of $e$.

Fix $n\ge1$. When expanding the radicals, taking $(x+y)$ to power $a$ and $(1/x+1/y)$ to power $n-a$ gives the product $(x+y)^n/(xy)^{n-a}$. In the first term, constant-term extraction retains $\binom nk$ for $a\le k\le n-a$. In the second, $xy$ removes one index at each end. Fix $k$ and put $j=\min(k,n-k)$. The multiplier of $\binom nk$ is

$$
S_j=\sum_{a=0}^j\beta_a d_{n-a}+\sum_{a=0}^{j-1}d_a\beta_{n-a}
=\frac{n-2j}{n}d_jd_{n-j}.
$$

The last identity holds at $j=0$. Adjacent differences on both sides equal $-d_{j-1}d_{n-j}(1/(2j)+1/(2(n-j+1)))$. This proves the single sum with all nonzero terms positive.

**Integrality, parity and radius of convergence.** Write $c_k=\binom{2k}k$. Symmetry yields

$$
4^{n-1}A_n=\frac12\sum_{0\le k<n/2}
\left(\binom{n-1}k-\binom{n-1}{k-1}\right)c_k c_{n-k},
$$

with negative subscripts interpreted as 0. At positive indices $c_k$ is even. Only $c_n/2$ at $k=0$ affects parity. Let $s_2(n)$ count occurrences of the digit 1 in the binary expansion and $v_2$ count factors of 2 in a positive integer. Counting multiples at each power gives $v_2(n!)=\sum_{j\ge1}\lfloor n/2^j\rfloor=n-s_2(n)$, hence $v_2(c_n)=s_2(n)$, proving the parity criterion.

For $Z$ binomial with parameters $n,1/2$, $A_n/2^n=\mathbb E[|n-2Z|d_Zd_{n-Z}]/n$. Telescoping the same binomial differences gives $\mathbb E|n-2Z|=nd_{\lfloor n/2\rfloor}$. The event $|n-2Z|>n^{2/3}$ has probability at most $2\exp(-n^{1/3}/2)$ by the moment generating function $(\cosh t)^n\le\exp(nt^2/2)$ at $t=n^{-1/3}$. On the complement [Stirling's formula](https://dlmf.nist.gov/5.11) gives $d_Zd_{n-Z}\sim2/(\pi n)$ uniformly. Hence

$$
A_n\sim\frac{2\sqrt2}{\pi^{3/2}}\frac{2^n}{n^{3/2}} .
$$

Both power series converge absolutely at $|e|=1/2$ and diverge outside the circle.

## Evidence

**Three integer or rational checks.** I first used the constant terms and subsequently reduced them to the single sum. The table gives early coefficients and the scaled integer in the last column.

| $n$ | $A_n$ | $D_n$ | $4^{n-1}A_n$ |
|---:|---:|---:|---:|
| 0 | 1/2 | −1/4 | — |
| 1 | 1 | 1/4 | 1 |
| 2 | 3/4 | 3/16 | 3 |
| 3 | 1 | 1/4 | 16 |
| 4 | 75/64 | 75/256 | 75 |
| 5 | 57/32 | 57/128 | 456 |
| 8 | 101115/16384 | 101115/65536 | 101115 |

- `integer.py` expands $X,Y$ separately by generalized binomials, scaling order $n$ by $4^{n-i-j}$. It checked 93665 coefficients of differences, with small examples in `moments.csv`. The sum of squares and the square of a sum separately generate `coefficients.csv` for orders 0 through 128. The first 65 rows agree exactly with both rational columns of the previous study. Applying the factor of four also at order zero fails.
- `poles.py` uses the preceding `moments.py` rational partial fractions to compare constant terms against the pole method on both strips for $v^i w^j,\ 0\le i\le j\le24$, starting at indices 26 and 35. All 650 rows of `poles.csv` agree. This uses the positive weight of the earlier $\Phi^1$ before applying the overall minus sign. For the constant monomial on the second strip one gets $1/4$, whereas omitting $z=-1$ would give $1/2$.
- `single.py` uses only positive integer binomial differences to sum through order 1024. Orders 1 through 128 were also recomputed with the ranges before cancellation and agree with the constant-term table. In `single.csv` the `scaled` column is an exact integer. The `normalized` column approximates $n^{3/2} A_n/2^n$. Orders 128 and 1024 give 0.508990 and 0.508074, with proven limit about 0.507949. The table includes the multiplicity of 2 and the conjecture below.
- `claim.json` replays only the rational arithmetic in the inner-sum identity. At $n=3,k=1$, for instance, the inner sums add to $5/16-3/16-1/16=1/16$. At $n=2,k=1$ they cancel completely. Strict replay with automatic mutations detected 7/7 errors.

Use the Python 3.12.3 standard library in the attachment directory with the previous study as a sibling. All 4 tables were reproduced byte for byte.

```sh
python -B integer.py ../lswt-finite-brackets out 128
python -B poles.py ../lswt-finite-brackets out 24
python -B single.py out 1024
```

## Uncertainties

The result concerns only the infinite square-lattice linear spin-wave integral and uses the preceding order-by-order remainder control. I have not proved the radii of convergence of the $B_n,C_n$ columns or determined the phases of the actual quantum magnet. Integer checks cannot replace the analytical steps.

## Open problems

After seeing the first 128 orders I conjectured

$$
v_2(4^{n-1}A_n)=3(s_2(n)-1)+\max(0,v_2(n+1)-1),\qquad n\ge1 .
$$

I found no counterexample through order 1024. Can this refinement of parity be proved or disproved?
