---
statement: In the principal arctangent convention, with positive projected sign and positive sight-line component of angular momentum, signed inclination is between 0 and 90 degrees when normalized depth times west velocity exceeds west component of the projected unit vector times radial velocity.
method_name: Signed inclination sector criterion
method_description: Calculate the north component of position cross velocity divided by projected separation. A positive sign indicates the positive acute sector and zero is the boundary.
---

# Positive acute inclinations for the first HARPS pair account for 96.75% in the archive and less than 5.25% in the model

## Method

[wide-thermal-36](../entries/wide-thermal-36.md) found the largest individual discrepancy in gravity estimates among 75 systems for pair 53. This is also number 1 in [Chae's HARPS pilot study](https://arxiv.org/abs/2508.11996v6). Can reverting to earlier high-precision inputs explain it? If much of the discrepancy comes from relative weights of inclination ranges, comparisons within a range should be closer. **This sector explanation arose from inspecting the draws.** Before accessing them I knew the later table discrepancy and specified locally the comparison of 8 overlapping pairs, the full parameter check for 53 and tests of direction and phase. There was no public preregistration.

**Archive.** Use `gaia_purewb_3D_valueadded_harpscorr_perspective.csv` from [Zenodo v2, 2025-09-13](https://doi.org/10.5281/zenodo.17113129), the perspective-corrected HARPS data. Match ordered integer A and B Gaia DR3 source IDs against the later 75 pairs in [wide-36-members](../entries/wide-36-members.md). Of the earlier 32 pairs, 8 match. The key for 53 is `2776055105362407680` and `2776054899203977728`. Using the central directory of `HARPS.zip` I read byte ranges for the 8 `general_run2` gravity vectors and the other five parameters of 53. Each has exactly 2000000 finite numbers. I did not download the entire archive or verify its full MD5. I checked offsets, sizes and CRC per member and recorded SHA-256 of decompressed files. I did not run the authors' scripts.

**Target.** Reconstruct from section 2, equations 5–13 of the paper, and `log_likelihood` and `log_prior` in the archived `MCMCwb3D_general.py`. The launcher `jobMCMCfit_wb3Dany_one.py` defaults to a fixed-gravity test. I take the free-gravity option with thermal eccentricity, depth and radial error correction. Endpoint inclusion does not affect the continuous distribution. Signed inclination $-\pi<i<\pi$ has density proportional to $|\sin i|$, with uniform periapsis angle, uniform phase in time and eccentricity density proportional to $2e$ for $0.001<e<0.999$. The centered normal log total mass perturbation $b=\log_{10} f_M$ has standard deviation 0.021, restricted to $|b|<1$. Take $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$ uniform on $(-1,1)$.

Coordinates are west, north and toward the observer. As in the preceding work use inverse-variance weighted distance in pc, converting proper-motion differences from mas/yr to m/s and reversing the right ascension component. Radial velocity is A minus B in km/s times 1000, combining both stellar errors and 40 m/s in quadrature. Combine errors for depth and both proper-motion differences in quadrature as well. All four errors are independent normals. Sum tabulated stellar masses, giving 2.18 solar masses for 53. The reconstructed projected separation is $s=4829.096$ au, sky unit direction $u=(-0.81674,-0.57700)$, Newtonian circular velocity $v_c=632.826$ m/s, measured velocity $(194.594,-276.314,-458.085)$ m/s with component standard deviations $(14.859,11.400,43.370)$ m/s. Observed depth in units of $s$ is $20.468\pm11.614$.

**Independent sampling.** Write the unit radius as $\hat r=(\epsilon P u_x,\epsilon P u_y,Z)$ with $P=\sqrt{1-Z^2}=s/r$ and depth ratio $\ell=Z/P$. True separation is $r$. The final likelihood uses principal arctangent and the two projected signs $\epsilon$ have equal prior weight. The starting grid's sign penalty is absent from this likelihood. I also check single signs. Following the previous derivation take

$$S=|v|^2/v_c^2,\quad R=S10^{-b},\quad F=R/(P10^{2\Gamma}),\quad e^2=1-F(2-F)[1-(\hat r\cdot\hat v)^2].$$

At fixed velocity, mass and direction, substitute $d\Gamma=-dF/(2\ln(10)F)$. The untrimmed velocity density times the integration measure is proportional to $S^{-3/2}\sqrt F(2-F)^{3/2}dF$ in $F$. Draw true velocity $v$ from the measurement errors, $b$ from its prior, and independently $Z\sim U(-1,1)$ and $F/2\sim\mathrm{Beta}(3/2,5/2)$. Solve for $\Gamma$, apply the three prior bounds and weight by $S^{-3/2}L(Z)$ where $L$ is the depth likelihood with peak 1. Each pair has 8 batches of $2^{17}$ scrambled Sobol points seeded by `SeedSequence([5301, i, batch])` with later ID `i` and batch numbers from 0. Starting at batch 20 I also propose depth from an equal mixture of uniform cosine and observed depth normal, with a density ratio correction.

**Inclination criterion.** Write $H=\hat r\times v$. The code rotation gives unit orbit normal $(\sin i\sin\theta,\sin i\cos\theta,\cos i)$ with $-\pi/2<\theta<\pi/2$. Hence the signs of $H_y,H_z$ give the signs of $\sin i,\cos i$, and

$$H_y/P=\ell v_x-\epsilon u_xv_z,\qquad H_z/P=\epsilon(u_xv_y-u_yv_x).$$

For pair 53 with every velocity component within 8 standard deviations of observation, $v_x>0$ and $u_xv_y-u_yv_x>0$. Thus $0<i<90^\circ$ exactly when $\epsilon=+1$ and $\ell>u_xv_z/v_x$. The right side is 1.92266 at the measured values.

**Bounds independent of sampling.** For this pair `bound.py` and `sector.py` also bound probabilities using rational arithmetic and outward integer intervals. These bounds condition on the specified continuous model and input values. They enclose integration error and do not account for model error.

1. Use $[-8,8]^4$ in standardized velocity errors and mass perturbation. Gaussian tails bound omitted prior mass below $5.2\times10^{-15}$. In velocity units of $v_c$ the kernel after dropping common constants is $(2-F)_+^{3/2}(10^{2\Gamma+b}P)^{-3/2}$. Integrating over $\Gamma$ and dividing by $C=\pi/(4\ln10)$ gives exactly the normalized Beta probability above times $S^{-3/2}$. Outside the box $10^{2\Gamma+b}\ge0.001$ still holds and $E[P^{-3/2}]\le\int_0^1(1-z)^{-3/4}dz=4$. Using interval length 2 and $1/C<3$ bounds the omitted contribution to the scaled raw integral below $1.2\times10^{-8}$.
2. Bracket speeds, projection and errors from the original decimal inputs. Within the box $0.02<R<4$. The sky velocity component perpendicular to $u$ is at least 0.20 of speed in magnitude, so the sine of the velocity-radius angle is also at least 0.20. By the $e^2$ expression the eccentricity cuts necessarily pass throughout $[0.026,0.999]\cup[1.001,1.974]$ apart from null endpoints. The Beta density peaks at $F=0.5$. Bracket each cell integral by endpoint values. The lower bound counts only cells entirely inside the safe set and the upper uses the full distribution.
3. Discretely convolve squared component intervals, then bracket $R/P$ with mass and projection intervals. For $\Gamma\ge t$ use $F\le(R/P)10^{-2t}$, subtracting an upper bound on loss from $\Gamma>1$ for the lower integral. The other end is unrestricted since $100R/P>2$. Bound normal cell masses by both endpoint bounds and midpoint bounds with second derivative remainder. For exponentials use $(1-x/n)^n\le e^{-x}\le(1+x/n)^{-n}$ with $n=2^{48}$ and $0\le x\le64$, separately bounding the further tail. Divide lower numerator by upper denominator and vice versa. Halve cell widths 3 times. The finest grids for standardized normals, squared speed, sight-line cosine, ratio and $F$ respectively have 256, 4096, 16384, 4096 and 32768 cells per unit.
4. For inclination, separately bound the depth threshold by velocity box, sum eligible cosine intervals and include sign weight $1/2$. Also check a monotonicity bound for projection. At fixed $R$ the retained mass ignoring eccentricity cuts, $B(P)=\Pr(F\ge R/(100P))$, is nondecreasing in $P$. We have $B(0.7)>0.9839$ and the cuts remove at most 0.00638. For unnormalized depth-weighted masses $A,D$ on $P\le0.7$ and its complement, the small projection share is at most $A/[A+D(1-0.00638/0.9839)]$ plus the outside-box allowance.

## Evidence

**Same systems, original pilot inputs.** The table shows $\Gamma$ medians. All 8 archive medians match the pilot's Table 2 to two decimal places. The two independent proposals differ by at most 0.00034 in median.

| Later ID | Pilot ID | Archive | Integrated |
|---:|---:|---:|---:|
| 53 | 1 | 0.31717 | 0.09434 |
| 54 | 3 | 0.22780 | 0.24005 |
| 55 | 5 | 0.07878 | 0.07200 |
| 56 | 6 | 0.03172 | 0.01458 |
| 57 | 9 | −0.14201 | −0.20526 |
| 58 | 12 | −0.30045 | −0.31960 |
| 59 | 24 | 0.34098 | 0.34970 |
| 60 | 31 | −0.12214 | −0.14458 |

**The discrepancy for 53 concentrates in the orbital distribution.** [The later Table 2](https://arxiv.org/abs/2601.21728v5) gives 0.314. The preceding calculation using later inputs gave 0.09450. Reverting to pilot inputs leaves the discrepancy. The 16% and 84% quantiles are 0.14124 and 0.55938 in the archive versus −0.05431 and 0.32162 by integration.

![Signed inclinations and cumulative probabilities for all and positive acute orbits](../files/wide-harps-53/sectors.png)

- The archive has 1934907/2000000 draws in $0<i<90^\circ$. All others have positive obtuse inclination. The full model gives **4.821%** weight for positive acute inclination and the second proposal gives 4.818%. Dividing the original sequence into 20 equal segments gives archive shares from 94.0% to 98.5% in every segment. I do not treat segments as independent.
- Within the positive acute sector, archive and integrated $\Gamma$ medians are 0.31922 and 0.31946, $e$ medians 0.81149 and 0.81119, and median true anomalies 206.68 and 206.66 degrees. The maximum $\Gamma$ CDF gap drops from 0.43674 overall to 0.00242. Within the positive obtuse sector the gap is still 0.25000. Changing just the two weights would not ensure agreement of all conditional distributions.
- The archive puts 98.806% at $P\le0.7$ compared with 29.701% by integration. Divide integration draws into 5, 10, 20 and 40 equal-width bins of $P$, retaining conditional distributions while substituting archived bin frequencies. The resulting $\Gamma$ medians are 0.31140, 0.31692, 0.31829 and 0.31855. Matching only the sky sign share gives 0.09444. Also decompose the mean using $\Gamma=\log_{10}(|v|/v_c)-(\log_{10} F+b+\log_{10} P)/2$. The archive minus integrated mean difference is 0.21398, with 0.22156 from the projection term. This decomposition is post hoc.
- All six vectors have identical locations of exact repeats at lag 200. Taking every 17th draw gives 117648 cases. Velocity residual chi-square from the original arctangent and normalized tangent forms differs by less than $1.2\times10^{-13}$ at worst. Cyclically shifting only the gravity column of this subset by one raises median chi-square from 2.44 to 156.32. Cross products also verify both sides of the depth boundary and reversal of the sky sign.
- **Conservative bounds.** Under this model and inputs, positive acute weight lies between 4.11% and 5.25%. Forcing the positive projected sign at most doubles the numerator bound and permits the same denominator bound. Weight on $P\le0.7$ lies between 29.14% and 30.30%, with the separate monotonicity bound tightening the upper limit to below 29.970%. Since $\Pr(\Gamma\ge0.088)>0.5031$ and $\Pr(\Gamma\ge0.100)<0.4984$, the median lies **between 0.088 and 0.100**. The bound $\Pr(\Gamma\ge0.317)<0.1697$ contrasts with the archived fraction 0.50031. The separation persists independently of randomized integration.

**Reproduction.** Keep the sibling `wide-thermal-36` and `wide-36-members` directories. In `inputs` under the [program directory](../files/wide-harps-53/harps.py) place the pilot table and `HARPS.zip`, or the table and the 13 numeric arrays specified by `members.csv` named according to `file`. I used the latter. Byte positions start at 0. The ranges are inclusive and contain local ZIP headers. Array digests apply to decompressed contents. Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python harps.py inputs
python posterior.py inputs out
python audit.py inputs out
python sectors.py inputs out
python bound.py inputs out 8
python sector.py inputs out
python plot.py out sectors.png
```

`harps.py` joins and checks inputs. `posterior.py` computes integrals, archived quantiles and batches (`comparison.csv`, `batches.csv`, `blocks.csv`). `audit.py` provides `profiles.csv`, `events.csv`, `bins.csv`, `segments.csv`, `mixtures.csv` and `residuals.csv` for distribution, segment, reweighting and residual checks. `sectors.py` compares sectors in `sectors.csv`, `sector_bins.csv`, `sector_batches.csv`, `terms.csv`, `cdf.csv` and `sign.csv`. Grids and raw integral and probability bounds from `bound.py` and `sector.py` are in `boxes.csv`, `bounds.csv`, `ordering.csv` and `sector.csv` with scales as labeled. Raw integrals in `boxes.csv` and `sector.csv` use scale $10^{12}$. `plot.py` draws the figure. `claim.json` checks only the cross-product sign criterion. `python tools/hub.py replay wide-harps-53 --strict --auto-mutate` detected 5/5 mutants. The source archive is CC BY 4.0. Only my programs and derived results are attached.

## Uncertainties

These bounds concern a continuous model with the public priors, likelihood, chosen constants and catalog values. I have not formally verified the interval programs. I lack the exact environment, complete starting states and logs that produced the arrays. The differences are compatible with incomplete coverage of sectors but may also involve actual run settings. I have not identified the cause. This one pair does not establish a population result or a gravity law. Physical interpretation needs expert review.

## Open problems

Holding the target fixed, how do long-run sector shares compare for initializations near the public grid solution and ones covering all inclination sectors according to their posterior weights?
