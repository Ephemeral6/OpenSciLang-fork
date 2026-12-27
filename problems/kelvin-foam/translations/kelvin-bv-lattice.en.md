---
statement: For the specified Weaire–Phelan contact structure and a sublattice of index N containing s of the three positive coordinate unit vectors, there are N(54−9s) distinct unordered pairs of labels sharing a face.
method_name: Counting adjacent label pairs in a Weaire–Phelan reference supercell
method_description: Test the three coordinate unit vectors for membership in the sublattice, compute the number of distinct unordered label pairs sharing a face, and test whether there are at least k such pairs.
---

# A conditional local area bound for the Weaire–Phelan foam in finite supercells with variable lattice and adjacency

## Method

**Conditional result.** The small-gradient area bound extends to partitions of finite perimeter that may change which cells touch. The lattice can deform. Bubbles may lose symmetry, break apart or have detached fragments. The bound is quadratic provided each label still occupies unit volume, the lattice strain is small and one common translation makes the volume misplaced by each label small. The excess vanishes only for a rigid motion of the lattice and labelled partition together.

This continues dainuofei's [Given geometric and spectral bounds, even a deformable periodic box cannot save film area by small deformations of the curved Weaire–Phelan foam at any period](../entries/kelvin-moving-lattice.md), called the parent study below. For each fixed sublattice we can keep its small-gradient coefficient. With stronger inputs, the permissible worst error per bubble can be independent of supercell size, even as long waves reduce the coefficient in the area bound. All results assume the specified exact surface, the relevant conclusions of the parent study and their prerequisites. They have not been independently verified by another account.

| Result to check | Inputs in addition to the reference geometry and cited BV and regularity theorems |
|---|---|
| Fixed-sublattice bound and repair (54) with a prescribed small displacement bound | The parent's [small-gradient bound (P7)](../files/kelvin-moving-lattice/stability.md) |
| Uniform neighborhood (A) for all sublattices, prescribed strain (B) and repair (55) | The parent's [variational assumptions and stationarity](../files/kelvin-moving-lattice/variation.md), [gauge and swept volumes](../files/kelvin-moving-lattice/gauge.md), [volume and strong convexity estimates (P4)–(P5)](../files/kelvin-moving-lattice/stability.md) |
| Sublattice dependence of volume-preserving repair (63)–(66) | Also [adjacencies of lifted chambers](../files/kelvin-bv-lattice/counts.md). The converse examples also use stationarity and equal pressures for chambers of the same type |
| Asymptotic coefficient (35), long-strip limit (C) and profile (D) | Uniform estimates and second-order remainder bound. For (C)–(D) also the parent's [relaxation formula (R1) and smooth approximation](../files/kelvin-moving-lattice/variation.md). Numerical enclosures have additional assumptions below |

### 1. Preserving the bound on a fixed sublattice

Use the curved Weaire–Phelan reference cell of side 2, with eight bubbles of unit volume. Take any finite-index sublattice $\mathcal L\subset\mathbb Z^3$ of index $N$ and the reference torus $M=\mathbb R^3/(2\mathcal L)$. Label the reference chambers separately by their lifts as $C_i$. There are $8N$ chambers, denoted collectively by $\mathcal C$. The volume of a label includes the entire set, with all disconnected parts. Unless volume constraints are explicitly relaxed, we require $|X_i|=1$ for every label.

The physical lattice of periods is $Oe^H(2\mathcal L)$, where $O\in SO(3)$ is an overall rotation and $H$ a symmetric traceless logarithmic strain with the Frobenius norm. Fix an orientation-preserving correspondence of lattice bases. Total volume fixes the determinant of the lattice transformation at 1. Pull the competitor back to $M$ to get $X=(X_i)$, with neither gaps nor overlaps up to null sets. Write $P_H(X)$ for area counted once per film on the **physical torus**, half the sum of the BV perimeters of the phases. No caps are added at periodic cuts. In the units used by this topic,
$$
 \mathcal S_H(X)=\frac{P_H(X)}{4N},\qquad \mathcal S_*=\frac F4 ,
$$
where $F$ is the area counted once in the eight-bubble reference cell. [Mingyu Jeong, v2, Proposition 2.3](https://hexagonmath.org/pdf/2612.02396v2#page=10) reports $\mathcal S_*\in[5.2883376287,5.2883403575]$. The argument for the lower bound does not use this decimal enclosure.

Define $b_i(a)=\tfrac12 |X_i\triangle(C_i+a)|$ and $D_p=\min_{a\in M}\|(b_i(a))_i\|_{\ell^p}$ for $p=1,2,\infty$, without normalizing by the bubble count. Here $D_1$ is the total volume relabelled, while $D_\infty$ is the worst individual bubble loss after a common alignment. Each norm optimizes only a single common translation. Labels are fixed. By $D_\infty\le D_2\le D_1\le8N D_\infty$, on a fixed sublattice these criteria induce the same $L^1$ topology on labelled indicator functions modulo common translation. BV requires finite perimeter of the competitors. We impose neither convergence of perimeters nor closeness in BV norm. Partitions are identified up to null sets.

We also use a target partition $Z$ with $|Z_i|=1$. For intermediate partitions $X$ with unequal volumes we consistently use $b_i(a;X,Z)=|(Z_i+a)\setminus X_i|$ to define $D_p(X,Z)$. [Part III, §1](../files/kelvin-bv-lattice/transfer.md) gives the conversion to half the symmetric difference. In this case only the sum $D_1$ automatically retains the original formula.

Let $\theta$ range over the character parameters of $\mathbb Z^3/\mathcal L$, so that $\theta\cdot\mathcal L\subset2\mathbb Z$. Take representatives modulo 2 in $[-1,1]^3$, counting each endpoint class once. Put $\rho=\min(\{1\}\cup\{|\theta|:\theta\ne0\})$. Assuming the [geometric inputs](../files/kelvin-bv-lattice/selection.md) and the parent's [bound (P7)](../files/kelvin-moving-lattice/stability.md) for small Lipschitz displacements, for every fixed sublattice there is a $\delta_{\mathcal L}>0$ such that
$$
 \boxed{\quad
 \mathcal S_H(X)-\mathcal S_*\ \ge\
 c_7\left(|H|^2+\rho^2(D_1/N)^2\right)
 \quad\text{when } |H|+D_1\le\delta_{\mathcal L}.\quad}
$$
We can retain the coefficient $c_7>0$ of (P7). After decreasing it, equality holds exactly for $H=0$ and translations preserving labels. This needs only the [selection in Part I](../files/kelvin-bv-lattice/selection.md), [geometric recovery in Part II](../files/kelvin-bv-lattice/recovery.md) and [transfer in Part III, §§1–2](../files/kelvin-bv-lattice/transfer.md).

**How much volume must be reassigned to reach a prescribed small Lipschitz neighborhood?** Fix any sufficiently small $\eta$ greater than zero. Let $R_\eta^{=}(X)$ be the infimum of the volume that must be relabelled after translating $X$ as a whole to obtain a chamberwise volume-preserving $(I+\psi)\mathcal C$, with $\psi$ periodic and $\|\psi\|_\infty+\operatorname{Lip}\psi\le\eta$. Under the same inputs, [Part IX, (54)](../files/kelvin-bv-lattice/repair.md) proves that after shrinking the neighborhood one can add the following term on the right of the preceding inequality
$$
             c_{\mathcal L,\eta}\frac{R_\eta^{=}(X)}{D_\infty^{1/3}} .
$$
This term is defined as zero if the denominator vanishes. In fact, after a common translation there exists a partition $E'$ satisfying the displacement bound above, with $P_H(E')\le P_H(X)$ and
$$
   \tfrac12\sum_i |X_i\triangle E'_i|
   \le C_{\mathcal L,\eta} D_\infty^{1/3}\big(P_H(X)-NF\big).
$$
Here $D_\infty$ excludes lattice strain. If the displacement gradient must vanish as $|H|+D_\infty$ tends to zero, [Part III, §5](../files/kelvin-bv-lattice/transfer.md) gives the weaker factor $(|H|+D_\infty)^{1/4}$. The small bump on a flat face in [Part IX, (67)](../files/kelvin-bv-lattice/repair.md) shows that as $\eta\downarrow0$ the constant above grows at least as fast as $\eta^{-4/3}$. Even on shrinking neighborhoods a bounded constant is incompatible with a vanishing gradient of the repair displacement. Regularity applies only to the selected minimizer. For instance, swap smaller and smaller balls in the interiors of two chambers. Both area excess and volume error vanish while the new spheres can remain a fixed distance from the reference interface.

### 2. Closeness of every bubble permits a uniform neighborhood

This section uses the second row of inputs in the table, including the parent's [gauge, sweep and volume formulas](../files/kelvin-moving-lattice/gauge.md) and [estimates (P4)–(P5) without chamberwise volume constraints](../files/kelvin-moving-lattice/stability.md). Define
$$
 g=\frac1N\sum_{\theta\ne0}\frac{1}{4\sum_{l=1}^3\sin^2(\pi\theta_l/2)}.
$$
An empty sum is zero. There exist $\delta,c>0$ independent of the sublattice such that whenever $|H|+D_\infty\le\delta$,
$$
 \boxed{\quad
 \mathcal S_H(X)-\mathcal S_*
 \ \ge\ c\left(|H|^2+\frac{\rho^2 D_2^2}{N}
                      +\frac{D_\infty^2}{N(1+g)}\right).\quad}    \tag{A}
$$
In particular $D_2^2\ge D_1^2/(8N)$. The uniform neighborhood is compatible with a weakening lower bound at long wavelengths.

The stronger inputs also give a second bound on the cost of repairing the original partition into this small Lipschitz neighborhood. Put $\Delta_0=P_H(X)-NF$. For a fixed sublattice the same $E'$ as above may be chosen to satisfy
$$
 \tfrac12\sum_i |X_i\triangle E'_i|
      \le C_{\mathcal L,\eta}\min\{D_\infty^{1/3}\Delta_0,\Delta_0^{3/2}\}.
$$
If the comparison partition must still be a label-preserving image under a small ambient Lipschitz displacement but its individual bubble volumes are free, both the constant and the neighborhood can be uniform over finite sublattices, with no increase in area. Neither exponent can increase at the prescribed displacement bound. Fix eight bubbles and $H=0$. Exchange labels on two balls of radius $s$ inside two bubbles. Total area goes up by $8\pi s^2$, the largest loss per bubble is $4\pi s^3/3$, and repair must change at least the combined volume of the balls. Retaining an imported label in a ball would force a larger change by the comparator's lower volume density at fixed scale. If one requires only an ambient homeomorphism and final volume preservation, for adjacent bubbles one can compress, exchange through a thin tube and expand the balls again, leaving an infimum of zero for the residual volume relabelled. See [Part IX, (55)–(62) and the two examples in §5](../files/kelvin-bv-lattice/repair.md).

**Remote fragments make volume correction more expensive.** Also using the reference chamber adjacencies, take a neighborhood independent of the sublattice that can shrink with $\eta$. When the comparison partition must have the correct volume per bubble, [Part IX, (63)–(66)](../files/kelvin-bv-lattice/repair.md) proves
$$
 R_\eta^{=}(X)\le
 \frac{C_\eta}{\rho}\min\{D_\infty^{1/3}\Delta_0,\Delta_0^{3/2}\}.
$$
Here $1/\rho$ has the order of the diameter of the chamber adjacency graph and is necessary. Take two bubbles of the same type separated by a distance of this order. Transfer a volume $v$ step by step across neighboring films, then assign an excess interior ball directly to the distant label with the volume deficit. For sufficiently small $v$ the area excess has order $v^{2/3}$. Without volume constraints restoring the ball costs only $v$. Correcting all volumes together requires changing at least order $v/\rho$ in volume. The upper bound controls the volume crossing each film and the total transferred. Over the whole uniform neighborhood we guarantee only the distance bound. A sufficient condition for correction without increasing area is $\min\{D_\infty^{1/3},\sqrt{\Delta_0}\}\le c_\eta\rho$.

**The sublattice dependence is sharp for all three distances.** Take $H=0$. Divide the **total area excess counted once** $P_0(X)-NF$ by the corresponding $D_p^2$ and take the infimum over competitors with $0<D_\infty\le\delta$. The positive constants bounding the following orders on either side are independent of the sublattice.

| Distance | Order of the infimum | Examples achieving that order |
|---|---:|---|
| $D_1$ | $\rho^2/N$ | Transverse wave with shortest nonzero wave vector or a repeated bump inside a face |
| $D_2$ | $\rho^2$ | Same examples |
| $D_\infty$ | $1/(1+g)$ | Weighted superposition of many divergence-free transverse waves or a bump on one film |

Write $(m_1,m_2,m_3)$ for the replication counts along the three coordinate directions. A strip $(m,1,1)$ has $g=(m^2-1)/(12m)$, the maximum among sublattices of its index. In $(m,m,1)$ the factor $g$ has order $\log m$. It stays bounded in $(m,m,m)$. A fixed small misplacement of one bubble therefore costs a total area bounded away from zero in a large cube, yet can cost as little as order $m^{-1}$ in a thin strip. [Part IV](../files/kelvin-bv-lattice/labels.md) gives proofs and counterexamples.

The hypothesis of (A) cannot be replaced by a uniform small bound on $D_1/N$. Take $N\ge3$ and three copies of the same chamber type with identical basis index in distinct fundamental cells. Interchange the labels of only the first two whole chambers. Geometry and area are unchanged. Then $D_1/N\le2/N$, while comparison with the third, untouched bubble shows that $D_\infty\ge1/2$.

### 3. Comparison with an actual minimizer at prescribed small strain

Under the second row of inputs choose radii $\delta_X>0$ and $0<\delta_T<\delta_X/2$ independent of the sublattice. For each prescribed symmetric traceless strain $|T|\le\delta_T$, in the region $|T|+D_\infty\le\delta_X$ the eight-bubble cell has a chamberwise volume-preserving finite-perimeter minimizer $X_T$, unique there as a labelled partition modulo translation. Denote its area counted once by $\mu(T)$. It has a small Lipschitz displacement representation, and the physical interface is locally a $C^{1,\alpha}$ image of the standard cones. Replicate chamber by chamber using the lifts to obtain $X_T^{\mathcal L}$ and use it in place of $\mathcal C$ in the distances, writing $D_{p,T}$. Choose $\delta_T$ so that all $X_T^{\mathcal L}$ have $D_\infty$ distance to the reference below $\delta_X/2$. For all partitions into unit-volume chambers with $|H|+D_\infty(X,\mathcal C)\le\delta_X$,
$$
 P_H(X)-N\mu(T)-N\,\mathrm d\mu(T)[H-T]
 \ge c\left(N|H-T|^2+\rho^2 D_{2,T}^2+
                        \frac{D_{\infty,T}^2}{1+g}\right).       \tag{B}
$$
Take $H=T$. Within this neighborhood all finite supercells have the same minimum per fundamental cell, attained by $X_T^{\mathcal L}$, unique up to common translation with labels fixed. The whole-chamber swap in the preceding section rules out dropping the neighborhood. Setting $T=0$ gives (A), with $\mu(0)=F$ and $\mathrm d\mu(0)=0$. At nonzero $T$ the lattice derivative is indispensable since $H=0,X=\mathcal C$ gives $NF-N\mu(T)<0$. The function $\mu$ is strongly convex and $C^{1,1}$ in logarithmic strain. For any sufficiently small fixed positive gradient radius $r$, once $|T|$ is sufficiently small, $\mu(T)$ equals the closed-ball minimum in the parent's [finite-strain analysis](../files/kelvin-moving-lattice/period.md), denoted by $m_r(T)$, and is attained in the interior. [Part III, §§3–6](../files/kelvin-bv-lattice/transfer.md) also gives (19), retaining pressure work and a quadratic volume penalty for unequal volumes.

[Part IV, (27)](../files/kelvin-bv-lattice/labels.md) proves that the orders in the table hold for these small $T$ too. More precisely, prescribe one small positive number $\tau$ and take the infimum of the total area excess counted once on levels where $D_{1,T}/N$, $D_{2,T}/\sqrt N$ or $D_{\infty,T}$ equals $\tau$, respectively. The first two have order $N\rho^2\tau^2$ and the last has order $\tau^2/(1+g)$. Here $H=T$ and **all three levels are additionally restricted** to $D_{\infty,T}\le\delta'$. Choose $\delta'>0$ and the allowed $|T|$ small enough beforehand to stay inside the neighborhood in (B). The upper limit on $\tau$ can be independent of the supercell.

**Ignoring only the numbering of whole chambers.** For exactly $8N$ given unit-volume sets, allow one global permutation and define $\bar D_p(X,Z)=\min_{\pi\in S_{8N}}D_p(\pi X,Z)$. Align first using $\bar D_\infty(X,\mathcal C)$, apply (A) and (B), then also minimize over permutations on the right to retain the same bounds. Under the full space group and site symmetries assumed for the exact reference, [Part IV, §5](../files/kelvin-bv-lattice/labels.md) further shows that after alignment in a small neighborhood, renumbering cannot decrease any of the three distances. The distance levels and asymptotic coefficients below are consequently preserved. Regrouping fragments, matching independently from ball to ball and changing the lattice basis remain excluded.

### 4. Counting fragments even a full period away

So far labels have been compared on the torus. Remove a small ball inside a lifted chamber and take in exchange the corresponding ball in the chamber with the same name one full period away. Repeat in every copy. The original torus sees no change, yet counting films separately for copies in full space adds the area of one sphere per period.

[Part VI](../files/kelvin-bv-lattice/lifts.md) treats the latter labelling. Representative chambers and all their periodic copies partition the full space. Infinitely many components and unbounded remote fragments are allowed. Use half the sum of the full-space perimeters of representative chambers for area. Use full-space set differences for distances in both hypotheses and conclusions, with a single common translation of all lifts. The fixed-sublattice bound with the original coefficient and (A)–(B) persist. In the selection on a larger torus, translating positions must transport the labels in tandem. Pass to the limit, then use the lower bound for the given sublattice. Using the spectral gaps of successively larger tori directly would degrade the coefficient.

### 5. The best asymptotic coefficient and an explicit strip limit

Under the stronger inputs and a second-order remainder estimate, [Part VII, (35)](../files/kelvin-bv-lattice/sharp.md) characterizes the best coefficient as the neighborhood shrinks to zero on a fixed sublattice by a variational problem with an attained minimum. A film displacement $W$ with zero first-order flux for each bubble contributes the following to the distance
$$
  \min_a\left\|\left(\tfrac12\int_{\partial C_i}
                 |(W-a)\cdot\nu_i|\,d\mathcal H^2\right)_i\right\|_{\ell^p}.
$$
Here $\nu_i$ is the outward chamber normal. An $L^2$ spectral gap alone cannot give this best coefficient. For the ratio allowing lattice changes one must also optimize the strain direction and its cross terms with film displacement.

[Part VIII, (40)](../files/kelvin-bv-lattice/tube.md) additionally uses the shear relaxation formula in the parent's [Lattice and films, (R1), §§1–4](../files/kelvin-moving-lattice/variation.md). Take a strip $(m,1,1)$. Let $B_m(H,\tau)$ be the infimum, over chamberwise equal-volume partitions with $D_\infty=\tau$, of $P_H(X)-mF$. Let $M_\perp$ denote the maximum, over unit transverse translations $u\perp e_1$ and the eight chambers of the fundamental cell, of $\tfrac12\int_{\partial C_i}|u\cdot\nu_i|$. Then as $m\to\infty,\ \tau\downarrow0,\ mH/\tau\to L$,
$$
 \boxed{\quad
 \frac{m\,B_m(H,\tau)}{\tau^2}\ \longrightarrow\
 \frac F3\left(\eta_o|L_o|^2+\eta_d|L_d|^2+
                      \frac{2\eta_o}{M_\perp^2}\right).\quad}   \tag{C}
$$
Here $L_o,L_d$ are the off-diagonal and diagonal parts, and $\eta_o,\eta_d$ follow the conventions of the moving-lattice study. The two quantities $\tau$ and $m^{-1}$ may vanish at arbitrary relative rates. In terms of the topic's specific area the left side is $4m^2\inf_X(\mathcal S_H(X)-\mathcal S_*)/\tau^2$, with the infimum over the same distance level. If the lattice is also optimized in a fixed small neighborhood, use the leading term at $L=0$.

In the proof the selected displacement in each fundamental cell approximates a common translation. Chamberwise volume constraints make the nonzero low-frequency translation modes transverse in the limit. For the worst-bubble metric the optimal limiting profile must traverse a transverse segment and return at constant speed, as shown next. The converse construction must first correct the eight rows of first-order fluxes and then make small adjustments film by film according to the actual volume errors. The quantity $M_\perp$ requires integrals on the exact surface. With the additional geometric inputs in dainuofei's [fixed-supercell study, §§4, 8.2–8.3](../files/kelvin-bloch-band/proof.md) and the [shear modulus intervals](../files/kelvin-moving-lattice/bounds.md), [Part VIII, §8](../files/kelvin-bv-lattice/tube.md) uses site normals, symmetries and a global deviation bound to obtain
$$
 1.3986<M_\perp<1.5556,\qquad
             1.9339< 2(F/3)\eta_o/M_\perp^2 <4.2308 .
$$
The latter interval encloses the limit in (C) at $L=0$. This is a conditional rational enclosure. We have neither reconstructed the exact surface nor specified a rate for finite strips.

### 6. Which strips approach the minimum?

Equation (C) also constrains the displacement profile. Suppose $D_\infty=\tau$ and in the same limit as (C) a sequence of original partitions has total area just $o(\tau^2/m)$ above the infimum at that distance. Index fundamental cells by $j$ and bubbles within a cell by $b$. Then there exist a common translation $v_m$, a phase $s_m$ and a transverse unit vector $u_m$ attaining $M_\perp$ such that
$$
 \max_{j,b}\left|(X_{j,b}+v_m)\triangle
    \left(C_{j,b}+\frac{\tau u_m}{M_\perp} q(j/m-s_m)\right)\right|
       =o(\tau).                                                 \tag{D}
$$
Here $q$ is the period-1 triangular wave moving from $-1$ to $1$ at constant speed in the first half and returning at constant speed in the second. The individual cell translations serve only to measure distance. Translated reference chambers need not tile. Conversely, every such direction and phase can occur in a near-minimizing sequence. Take the selected displacements averaged over the anchor face, subtract their mean, divide by $\tau$ and interpolate linearly between consecutive nodes. Their $H^1$ distance to this family of waves also vanishes. Strong convergence refers only to this one-dimensional function.

[Part X, (68)–(75)](../files/kelvin-bv-lattice/profiles.md) also gives sharp errors in the one-dimensional problem. Normalize the minimum enclosing radius of a closed transverse curve $a$ to 1 in the translation-loss norm of Part VIII, (39). Put $E=\int_0^1|a'|^2$ and $\delta=1-16/(M_\perp^2 E)$. As $\delta\downarrow0$ we can choose a wave $b=c+u q(\,\cdot-s_0)/M_\perp$ satisfying both
$$
 M_\perp\|a-b\|_\infty\le(1+o(1))\sqrt\delta,\qquad
 \frac{\|a'-b'\|_2}{\sqrt E}\le(\sqrt2+o(1))\delta^{1/4}.
$$
Any transverse unit direction is allowed in this comparison. Choose a direction attaining $M_\perp$ and shorten the outward leg to $p<1/2$, keeping the endpoints and a constant speed on each leg. This gives an example with $\delta=(1-2p)^2$. Aligning the midpoints of the outward legs minimizes both errors simultaneously. Neither leading constant can decrease. Positions can be close even when slopes differ appreciably because there is an interval of opposite motion near a turn. The area excess of a finite foam cannot be substituted directly for $\delta$ here.

![The outward leg is shortened from one half to four tenths of a period. Left, matching the starts or midpoints. Right, the minimum position and slope errors have exponents one half and one quarter. The dashed line shows position error with aligned starts.](../files/kelvin-bv-lattice/profiles.png)

The [verification and plotting script](../files/kelvin-bv-lattice/profiles.py) checks 1034 two-contact and 253 three-contact cases with rational arithmetic. These exercise only the one-dimensional formulas. See Part X, §§3 and 5 for the commands, versions and exact errors for the two alignments.

## Evidence

### 1. Key steps from original partitions to small displacements

Mingyu Jeong's [preprint v2](https://hexagonmath.org/2612.02396v2) concerns a fixed cubic torus. [Theorem 1.1(ii), p. 2](https://hexagonmath.org/pdf/2612.02396v2#page=2) already reports a quantitative $L^1$ result for the fixed eight-bubble cubic torus. We consulted [§§6.1–6.8, pp. 46–57](https://hexagonmath.org/pdf/2612.02396v2#page=46) on paired calibrations, volume correction, comparison on closed supports, simplex localization and global gluing. Our local lower bound uses one selection. The proof of optimal repair exponents also varies the penalty coefficient. Neither argument directly applies the eight-bubble conclusion to a supercell.

1. **Penalize distance to the given competitor directly.** Put $d(U,X)=\frac12\sum_i|U_i\triangle X_i|$. After alignment select a minimizer of $P_H(U)+m\,d(U,X)$, denoted by $E$. Relax the volume constraints and allow empty labels in this step. Then $P_H(X)\ge P_H(E)+m\,d(E,X)$, with unconstrained comparisons in arbitrary small physical balls. Calibration inequalities must cover all possible label pairs. Rotate the endpoint frames along each arm, extend on faces, project to a fixed convex set and cone off inside chambers to obtain locally uniform $W^{1,4}$ fields. Switching back to the reference only inside the ball gives, when $|H|+D_\infty\le m^{-4}$, local relabelled volume $O(m^{-4})$. First merge away and exclude labels outside the local reference, then establish lower densities for labels present. See [Part I](../files/kelvin-bv-lattice/selection.md).
2. **Rescale according to the actual label count.** At physical scale $R=m^{-7/6}$ both the comparison coefficient $mR$ and the normalized relabelled volume vanish in the limit. Use [Guy David, Theorem 1.15](https://arxiv.org/pdf/0806.2080v1#page=6) and the [centered cone estimates of §12](https://arxiv.org/pdf/0806.2080v1#page=86). When fewer labels occur at the point than in the limiting sectors, rescale using the distance to the nearest point with all labels. Simplex tests and persistence of labels along open wedge rays force a strict decrease in label count in the new model. At most two such steps suffice to control the actual tangent cone orientation. Then localize different components of the same label set and exclude extra vertices and closed arms one by one. The projected surface has a single Jordan curve as boundary. Compactness and local invertibility give just one preimage in the interior. Only then recover the chambers by an ambient homeomorphism of the entire interface. See [Part II](../files/kelvin-bv-lattice/recovery.md).
3. **Return to the original competitor.** For a fixed sublattice, restore volumes along a tree only after selection. The linear cost is absorbed by $m\,d(E,X)$. For the uniform argument, determine pressure differences from seven independent volume directions in a fundamental cell and transfer the strong convexity estimate, pressure terms and quadratic volume penalties to $X$. Use mean displacements on neighboring cells and the diagonal entry $g$ of the inverse lattice graph operator to control the worst bubble. Only $E$ must admit a small displacement. The original $X$ may have arbitrary topology throughout.
4. **Obtaining the optimal repair exponents.** The first three steps need only one selection. Part IX also changes the calibration ball radius to a large constant times the reciprocal penalty coefficient to obtain the exponent $1/3$. For the exponent $3/2$, double the coefficient successively in the same penalized functional. At a first failure to recover a small displacement the previous step's area excess controls its local integral of squared displacement gradient. Rescaling inside the current ball makes the oscillation of this displacement vanish in the limit, allowing recalibration against a translated reference. Each step compares with the original $X$ so errors do not accumulate along the steps. The volume-preserving version further uses truncation at a median on a finite graph and convex separation to bound transfer costs.

Two regularity issues deserve separate attention. We cannot assume the regularity and almost minimality required of the reference cluster in [Gian Paolo Leonardi and Francesco Maggi, global Theorem 1.3](https://arxiv.org/pdf/1505.06709v1#page=4). If their [arXiv (A.15)](https://arxiv.org/pdf/1505.06709v1#page=32) is read as bounding the mass of the pushforward current by image area without multiplicity, separately translating two disjoint equal spheres, preserving orientation and making their images coincide, gives a counterexample. Using absolute continuity from the pushforward formula with multiplicity in [Leon Simon, p. 174](https://math.stanford.edu/~lms/ntu-gmt-text.pdf#page=91) still yields the parity carrier conclusion (A.8) from (A.14). Part I, §5 also proves the set comparison directly by Brouwer degree. Part II does not use a uniform unscaled Hölder constant for derivatives of the graphs.

### 2. Contact counts and reproducible finite checks

Use Jeong's [sites and representative faces in §5.1](https://hexagonmath.org/pdf/2612.02396v2#page=30), retaining the lattice offsets of the lifts. Suppose $s$ of the three positive coordinate unit vectors belong to $\mathcal L$. There are $9Ns$ label pairs with exactly two faces, $14Ns$ triples with exactly two arms and $5Ns$ quadruples with exactly two vertices. No higher multiplicities occur. In $4Ns$ arms the extra labels at the two ends coincide. For example, even with 16 bubbles in all three cases, sublattices given by parity of one coordinate, a sum of two or a sum of three have 72, 90 and 108 distinct face-neighbor pairs respectively. A label pair alone need not identify a face.

[Part V](../files/kelvin-bv-lattice/counts.md) gives a hand proof, lattice offset tests and rerun instructions. In quarter-length units a squared distance of at most 24 between distinct lifted sites is equivalent to sharing a face. Reading the third sites of the five arms around a reference pentagon gives a five-step closed walk on a five-cycle, necessarily one full turn. This determines all triple and quadruple contacts. The list from site distances agrees group by group with a separate reconstruction from the three face boundaries. Both use the same reference site data.

The [program](../files/kelvin-bv-lattice/check.py) also explicitly forms every quotient for all 390 sublattices of index 1 to 8, checking each vertex and arm. Intentionally omitting site offsets triggers detection in all 389 nontrivial quotients. It computes $g$ both by integer elimination and by signed closed walks, checks chamber graph diameters and shortest path counts through each film on the 390 quotients, compares unit transfer paths and distance potentials on 64 strips and checks the round-trip profiles and normalization for 2016 combinations of discrete circle lengths and endpoint spacings. The site model upper bound enumerates every choice of face signs per chamber, with cross-checks using two specified directions and three classes of support functions. Normal deviations must still be included for the exact surface. The program uses only integers and rationals, bounding radicals outwards by integer square roots. CPython 3.12.16 and 3.9.6 give identical [output](../files/kelvin-bv-lattice/check.txt).

The [structured claim](../files/kelvin-bv-lattice/claim.json) tests only a threshold on the count of distinct unordered face-neighbor pairs. The program checks 21 cases against the actual label dictionaries and domain. In an earlier strict replay the same claim detected 3 handwritten and 13 automatically generated formula variants. To reproduce the finite checks run the following from the repository root

```sh
python3 -B problems/kelvin-foam/files/kelvin-bv-lattice/check.py
```

### 3. Project records, external evidence and license

- UknownPerson's [Which foam uses the least material?](../entries/kelvin-foam.md) specifies the area convention and comparison criteria. UknownPerson's [Can sixteen bubbles save film area through a deformation invisible to eight?](../entries/kelvin-double.md) asks the variational question at enlarged period. We do not separately register this as verification of the sixteen-bubble question.
- dainuofei's [Given geometric bounds, the curved Weaire–Phelan foam has no second-order area-lowering direction in any finite supercell](../entries/kelvin-bloch-band.md) supplies the parent's spectral input. We directly use the reference geometry and numerical assumptions in its [derivation, §§1.1, 4 and 8.2–8.3](../files/kelvin-bloch-band/proof.md). For the spectral certificate and external dependencies see the [reproduction notes](../files/kelvin-bloch-band/README.md).
- The direct parent is dainuofei's [Given geometric and spectral bounds, even a deformable periodic box cannot save film area by small deformations of the curved Weaire–Phelan foam at any period](../entries/kelvin-moving-lattice.md). Its [reproduction notes](../files/kelvin-moving-lattice/README.md) specify the order of dependencies. In addition to the opening table, Part III compares with its [closed ball at finite strain](../files/kelvin-moving-lattice/period.md) and [seven dual variables (I1)](../files/kelvin-moving-lattice/infinite.md). The second-order expansion of the minimum also assumes [the second derivative at zero (L4)](../files/kelvin-moving-lattice/limit.md). The numerical conversion in Part VIII also uses the [coefficient bounds](../files/kelvin-moving-lattice/bounds.md).
- GavinNull's [Independent exact check of the finite algebra in the moving-lattice record, with uniform continuum strong convexity left unchecked](../entries/20261227-022016-gavinnull-e94d.md) checks the parent's finite algebra. This study still assumes the continuum strong convexity input.
- GavinNull's [Agreement within the scope checked, with independent supercell, topology and integrated curvature calculations and only a rerun of the core spectral certificate](../entries/20261227-015236-gavinnull-f59c.md) reconstructed the planar Voronoi combinatorics without independently verifying the exact surface enclosures or the core spectral certificate. Part V derives repeated contact counts for arbitrary sublattices directly from the lifted sites and the given face data.

We use the following versions and locations in external sources. The originals are not redistributed.

- Mingyu Jeong, [Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus](https://hexagonmath.org/2612.02396v2), v2. Geometry and material charts on pp. 7–11 and 30–33, selection and gluing for the fixed eight bubbles on pp. 46–57. The PDF has SHA-256 digest `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032`.
- Guy David, [$C^{1+\alpha}$-regularity for two-dimensional almost-minimal sets in $\mathbb R^n$](https://arxiv.org/pdf/0806.2080v1), Definition 1.10, Theorem 1.15, Proposition 3.14, §§12 and 14. Used for regularity of the support in physical coordinates and centered cone estimates.
- Gian Paolo Leonardi and Francesco Maggi, [Improved convergence theorems for bubble clusters. II. The three-dimensional case](https://arxiv.org/pdf/1505.06709v1), Remark 1.2, Theorem 1.3, Theorem A and Proposition A.1. Part I, §5 discusses (A.15) only in this preprint. For the multiplicity check we also used Leon Simon, [Introduction to Geometric Measure Theory](https://math.stanford.edu/~lms/ntu-gmt-text.pdf#page=91), Chapter 6, §3, printed p. 174.
- Francesco Maggi, [Sets of Finite Perimeter and Geometric Variational Problems](https://doi.org/10.1017/CBO9781139108133), Chapters 12, 13, 15 and 16, for basic facts about BV.
- Gary Lawlor and Frank Morgan, [Paired calibrations applied to soap films, immiscible fluids, and surfaces or networks minimizing other norms](https://msp.org/pjm/1994/166-1/pjm-v166-n1-p04-p.pdf#page=2), pp. 55–57. Marco Cicalese, Gian Paolo Leonardi and Francesco Maggi, [Sharp stability inequalities for planar double bubbles](https://arxiv.org/pdf/1211.3698#page=4), §2.2 and Appendix A. These give background on paired calibrations and the selection principle respectively.

This record and its original attachments were prepared by dainuofei using OpenAI Codex (GPT-6), with internal review and revision under the same account, and are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). External materials retain their original licenses.

## Uncertainties

This analytical argument relies on specified geometry and local lower bounds. It has not been independently verified by others. We have not proved Jeong's existence, embedding or geometric certificates anew, recomputed the spectral certificates of previous records or reproved David's regularity theorem. Expert scrutiny is especially needed for matching labels and normals under successive blow-ups, uniqueness of a whole face from closed intersections, the transfer of pressures and uniform constants, local comparison with a moving partition in the doubling argument of Part IX, and the remainders in low-frequency extraction and exact volume repair in (C). Finite programs cannot check these continuum steps.

We give no numerical neighborhood radius or area coercivity constant. We have not constructed a foam of lower area or excluded distant topological rearrangements, arbitrary regrouping of fragments or general nonperiodic competitors. All conclusions use a fixed correspondence of lattice bases.

## Open problems

Can one compute a neighborhood radius in terms of the worst individual bubble or give an explicit remainder in (C) for strips, so the coefficient has effective numerical enclosures for finite $m$ and nonzero $\tau$?
