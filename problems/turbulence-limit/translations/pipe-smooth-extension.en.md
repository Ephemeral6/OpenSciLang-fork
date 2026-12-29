---
statement: At positive radius a where the double-curl axial potential vanishes, if b and c are the real parts of its first and second radial derivatives, the real axial velocity is −c−b/a.
method_name: Axial velocity at a zero of the potential
method_description: Subtract the first radial derivative divided by radius from the negative dimensionless second radial derivative.
---

# Smooth solenoidal fields attain both variance endpoints in five pipe cases while peaks between samples remain unbounded

## Method

The [joint spectrum study](../entries/pipe-joint-spectra.md) constructed joint covariances separately at each radius. Can one field through every sampled ring still attain the endpoints under incompressibility, axis regularity, no slip and constant flux? Here is an analytic construction. **This is single-time random field realizability.** No statistically stationary Navier–Stokes solution is required.

**Data and conditions.** I reread Yao and Hussain's [Zenodo 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. Use the [authors' catalogue](https://openturbulence.github.io/incompressible-pipe-flow.html) and [Yao et al., JFM 956 A18, Table 1](https://doi.org/10.1017/jfm.2022.1013) for case matching. Keep the [spectral difference study's](../entries/pipe-spectrum-mean.md) file assignments and relative conversion. Archive and catalogue descriptions conflict on compressibility. All checks are conditional on the stated model.

Use `Pipe_Re*_energy_spectra.h5` and `PIPE_Re*_RMS.dat` within `Retau_*.zip`, with stars `180, 550, 1K, 2K, 5K`. $Re_\tau=u_\tau R/\nu$ uses radius and $Re_b=2RU_b/\nu$ diameter. Select the 205 radii in $5\le y^+\le40$ of the statistical profiles, reversing the spectra file's `R`. Normalize length by pipe radius and velocity by friction velocity. The period is $10\pi$. Use nonnegative integer azimuthal order $m$ and axial wavenumber $k=j/5$, binned by absolute wavenumber.

I reran the previous mode compatibility checks. Use `Err, Erz, Ezz` as a real symmetric radial-axial block, `Ett` as an independent diagonal entry. First multiply `_kz` by $2n/[\pi^2(n-1)]$ with $n$ denoting `Nz`. Divide both directions by `u_tau` squared. Reconcile rounding errors in zero bins as before, adjusting axial variance only by the discrepancy and common subtraction under the earlier assumptions. The [earlier dispute](../entries/20261226-132117-uknownperson-8a08.md) flagged in the citation chain concerns two synthetic error bounds for extrapolation on the Rome database. This construction uses neither.

**Finite ring theorem.** At finitely many distinct interior radii $0<a_i<1$ prescribe arbitrary complex velocity amplitudes for finitely many wavevectors. The only additional linear restriction is zero radial amplitude at $(m,j)=(0,0)$. Real fields require the usual conjugacy and real constant mode. A real analytic, axially periodic, divergence-free field realizes all values. Wall velocity and its first radial derivative can both vanish, with zero net axial perturbation flux through each section.

Necessity follows from $(ru_r)'=0$ for the constant mode and boundedness at the axis. For sufficiency use the [toroidal and poloidal representation in Barkley et al., page 13](https://arxiv.org/pdf/1510.09143#page=13). Suppress the common factor $\exp(i m\theta+i k z)$. Adding the curl and double curl of the respective axial potentials $P,Q$ gives

$$
u_r=imP/r+ikQ',\quad u_\theta=-P'-kmQ/r,\quad
u_z=-Q''-Q'/r+m^2Q/r^2.
$$

Divergence vanishes identically. Prescribe $(A,B,C)$ at radius $a$. Always set $Q(a)=0,\ P'(a)=-B$.

- For $m>0$ set $P(a)=aA/(im),\ Q'(a)=0,\ Q''(a)=-C$.
- For $m=0,\ k\ne0$ set $P(a)=0,\ Q'(a)=A/(ik),\ Q''(a)=-C-Q'(a)/a$.
- For $m=k=0$ take $P(a)=Q'(a)=0,\ Q''(a)=-C$, matching arbitrary $B,C$.

**One polynomial through the rings.** Write $s=r^2$, $s_i=a_i^2$ and define

$$
B_i(r)=\left(\frac r{a_i}\right)^m
\left(\frac{s-1}{s_i-1}\right)^4
\prod_{\ell\ne i}\left(\frac{s-s_\ell}{s_i-s_\ell}\right)^3 .
$$

This equals 1 at its own ring and vanishes to at least third order at other rings and fourth order at the wall. Sum terms $B_i(r)[c_0+c_1(s-s_i)+c_2(s-s_i)^2]$ over rings for each potential. Write $h=B_i'(a_i)$. For P take $c_0=P(a_i),\ c_1=(P'(a_i)-hc_0)/(2a_i),\ c_2=0$. For Q take

$$
c_0=0,\quad c_1=Q'(a_i)/(2a_i),\quad
c_2=[Q''(a_i)-(4a_i h+2)c_1]/(8a_i^2).
$$

Direct differentiation gives the prescribed values. For $N$ rings the polynomial after factoring out $r^m$ has degree at most $3N+3$ in $s$. Since $r^m e^{im\theta}=(x+iy)^m$, curls remain Cartesian polynomials through the axis. Fourth-order vanishing suffices for zero wall velocity and first radial derivative. Nonzero azimuthal orders integrate to zero axial flux in angle. For the rest the radial integral is $-[rQ']_0^1=0$. Adding a fixed mean flow preserves its flux. If mean values at all rings are prescribed too, interpolate first, then add a multiple of $(1-s)^2\prod_i(s-s_i)^2$ to set flux since its integral is strictly positive.

**From amplitudes to spectra.** For each nonzero wavevector and sampled ring take two independent zero-mean real vectors with covariance equal to the specified positive semidefinite cell as the real and imaginary parts of a complex amplitude. A matrix square root times standard Gaussian vectors suffices. Take the real part after multiplication by the common phase. Since squared sine and cosine sum to 1, the real point covariance is the desired cell. Use independent vectors across cells. A constant mode requires just one real vector. Apply the same interpolation rule to each realization. This gives both required marginals simultaneously on all sampled rings.

Both endpoint constructions in the earlier study permit $G_{00}=0$, meeting the necessary condition. Pure axial variance can also be restored at the corner. Rings can take endpoints or convex combinations separately. Thus the earlier point intervals, grid maxima and three-point extrema remain attainable with these kinematic requirements. Different fields realize the lower and upper endpoints. No single field is required to have two variances at the same point.

## Evidence

The [previous code](../files/pipe-joint-spectra/certify.py) reran 820 checks on the raw archives. Certificates, point bounds, case summary and peak table matched byte for byte. I did not repeat the earlier additional expansion of entire joint tables. File `kt` equals consecutive integers, and the maximum difference of `kz` from $j/5$ is below `3e-13`. Take grid maxima of axial **variance** in the window and interpolate quadratically on uneven $y^+$ spacing at each maximum and its two neighbours, using the centre on a plateau and allowing all tied candidates. Column 6 of `RMS` only locates controls. No square root, growth-law fitting, weights or holdout. Earlier results were known.

| $Re_\tau$ | $Re_b$ | Rings | Polynomial degree bound | Grid peak | Three-point peak |
|---:|---:|---:|---:|---:|---:|
| 181 | 5300 | 42 | 129 | 7.159743–7.236180 | 7.159743–7.243680 |
| 549 | 19000 | 31 | 96 | 7.555289–7.591245 | 7.555542–7.600292 |
| 998 | 37700 | 34 | 105 | 7.939528–7.971182 | 7.939528–7.974589 |
| 2001 | 83000 | 46 | 141 | 8.498873–8.526921 | 8.498873–8.530461 |
| 5197 | 240000 | 52 | 159 | 9.093342–9.119311 | 9.093342–9.121857 |

**The continuous peak has no such upper bound.** Choose $s_0$ between sampled rings and put

$$
p(s)=\left(\frac{1-s}{1-s_0}\right)^2
\prod_i\frac{s-s_i}{s_0-s_i},\qquad
w_L(r)=\frac r{\sqrt{s_0}}p(s)[1-(s-s_0)^2]^{L^2}.
$$

For positive integer $L$ set $I_L=\int_0^1 w_L(\sqrt s)^2\,ds$. Add only the axial perturbation $\sqrt{2E/I_L}\,w_L(r)\cos(\theta+\phi)$ with independent uniform phase. It is analytic and divergence-free, has zero flux and vanishes at the wall and every sample ring. Since $ds=2r\,dr$, the added cross-sectional mean square is always $E$, while variance added at $s_0$ equals $E/I_L$.

Write $D=1/(2s_0)+2/(1-s_0)+\sum_i1/|s_0-s_i|$ and $t=s-s_0$. By $|1+x|\le e^{|x|}$ and $1-t^2\le e^{-t^2}$,

$$
w_L^2\le e^{2D|t|-2L^2t^2}
\le e^{D^2/L^2}e^{-L^2t^2},\qquad
I_L\le\sqrt\pi\, e^{D^2/L^2}/L.
$$

Thus for $L\ge10D$ the added variance exceeds $EL/2$ and can grow arbitrarily. The cost can be quantified. For an added field $f$ vanishing at both $r_-,r_+$ set $B=\int_{r_-}^{r_+}2r\,E_\phi|\partial_r f|^2dr$. Apply Cauchy from both ends. At log distances $a,b$ from them, $B\ge 2E_\phi|f|^2(1/a+1/b)$. Thus the variance in the gap is at most $B\log(r_+/r_-)/8$.

Take the midpoint in squared radius between the column 6 grid peak and the next point with $E=10^{-6},\ L=100\lceil D\rceil$. The five lower bounds on added variance are 0.064, 0.127, 0.2541, 0.7431, 2.1965. Numerical quadrature gives 0.10213, 0.20266, 0.40549, 1.18582, 3.50511. The third bound alone requires $B>2071$. The plot illustrates a synthetic counterexample. It does not show a measured missing peak.

![Three analytic perturbations in the same Y998 gap](../files/pipe-smooth-extension/unseen.png)

**Controls and reproduction.** Run in the [attachment directory](../files/pipe-smooth-extension/lift.py). I used Python 3.12.3, SymPy 1.13.1, NumPy 2.5.5 and h5py 3.14.0, with Pillow and Matplotlib fonts for plotting.

- `lift.py` gives rational coefficients for real amplitudes. Apply twice to handle real and imaginary parts separately. Direct expansion and differentiation of 12 small polynomials check divergence, axis powers, interpolation, wall conditions and flux. A nonzero radial constant mode must fail. `claim.json` checks only the local axial component where the potential vanishes.
- `check_field.py` outputs `rings.csv` and `between.csv` with archive SHA-256, radii and gaps, degrees, counterexample parameters and bounds. At each radius rational substitution checks two allowed unit inputs at the constant mode and three unit inputs at six nonzero wavevectors, 4100 checks in all. I did not generate every random coefficient.
- `hidden.py` changes the integration variable to $Lt$ and uses Gaussian quadrature on $[-9,9]$ with 18 panels and 16 or 32 points per panel. By the Gaussian envelope above the omitted scaled integral is below $e\,e^{-81}/9$. On 20 cases the two values of $LI_L$ differ by less than `7e-16`. This only checks numerical consistency. Four small polynomial integrals provide additional rational controls. `toys.csv`, `numerical.csv` and `example.csv` give integral controls, case values and plotting samples. `plot.py` generates `unseen.png`.

```sh
python -B ../pipe-spectrum-mean/fetch_y.py raw
python -B ../pipe-joint-spectra/certify.py raw validation
python -B ../pipe-joint-spectra/peaks.py validation
python -B lift.py
python -B check_field.py raw validation out
python -B hidden.py raw out
python -B plot.py out unseen.png
```

## Uncertainties

Existence of interpolation gives no low-energy guarantee. Prescribe unit axial velocity in the constant mode only at the control peak ring and zero at the other selected rings. Using this construction directly, the floors of the base-ten logarithms of absolute velocity at $r=1/2$ are 115, 136, 177, 285 and 388. This deliberate single-ring test shows extreme extrapolation is possible. I did not match all unselected radii, the discrete radial scheme, original signed-mode and phase storage, dynamics or dissipation balance. Sampling independence, resolution and physical limits remain unverified.

## Open problems

How tightly can stationary energy balance bound the continuous peak after reserving the unavoidable gradient cost of the observed mean and nonzero modes?
