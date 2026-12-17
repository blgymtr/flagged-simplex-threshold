# Projective-simulation threshold of the singly flagged regular simplex

Related to entry [N22](https://openquantumproblems.com/p/N22) of the Open Quantum Problems catalogue. This note does **not** solve N22 and does not improve its known bounds. It computes the exact threshold of one natural family of measurements in every dimension.

## Setting

Let $`\mathbb C^{d+1}=\mathbb C^d\oplus\mathbb C f`$, $`d\ge2`$, with $`P_{\rm core}`$ the projector onto the first summand ("the core") and $`P_f=|f\rangle\langle f|`$. Let $`x_1,\dots,x_{d+1}\in\mathbb R^d`$ be unit vectors forming a regular simplex, $`\langle x_i,x_j\rangle=-1/d`$ for $`i\ne j`$, so that $`\sum_i P_i=\frac{d+1}{d}P_{\rm core}`$ with $`P_i=|x_i\rangle\langle x_i|`$. The **singly flagged regular simplex** is the $`(d+2)`$-outcome POVM
```math
E_i=\tfrac{d}{d+1}P_i\quad(i=1,\dots,d+1),\qquad E_f=P_f .
```
For a POVM $`M`$ on $`\mathbb C^{d+1}`$ let $`\mathcal D_v(M)_a=vM_a+(1-v)\operatorname{Tr}(M_a)\,I/(d+1)`$. Let $`v^{\ast}(E)`$ be the largest $`v`$ for which $`\mathcal D_v(E)`$ is projective-simulable, i.e. a convex combination of projective measurements followed by classical relabelling of outcomes. Since a relabelled projective measurement is again a projective measurement with some outcomes possibly empty, it is enough to consider convex combinations of *labelled projective measurements* $`F=(F_1,\dots,F_{d+1},F_f)`$.

## Theorem

For every $`d\ge2`$,
```math
v^{\ast}(E)=\frac{(d+1)s^2-1}{d},\qquad s=\frac{(d-1)\sqrt{d+1}}{d\sqrt d-1}.
```
| total dimension $`d+1`$ | 3 | 4 | 5 |
|---|---|---|---|
| $`v^{\ast}`$ | $`(16+18\sqrt2)/49=0.846038`$ | $`0.878258`$ | $`0.897959`$ |

**Prior work.** The case $`d=2`$ is the flagged qubit trine, reported in [N22 issue #67](https://github.com/jpbruneton/open_quantum_problems/issues/67) (0xVora) and also in [sparklesviii23/solved-conjectures](https://github.com/sparklesviii23/solved-conjectures). The exact threshold of the *unflagged* regular simplex, and the $`\sqrt G`$ + rank-one Schur witness used in Step 2 below, are in the same repository (`proofs/15-SIMPLEX-AND-DUAL-REDUCTION.md`). The upper bound below adapts that technique to the flagged case. We did not find the flagged formula for $`d\ge3`$ elsewhere. In total dimension 4 the value $`0.878`$ is larger than the flagged Hesse value $`0.78233`$ of Cobucci et al. ([arXiv:2508.03652](https://arxiv.org/abs/2508.03652)), so this family does not improve the bound N22 asks about.

Throughout write
```math
x=\sqrt d,\quad t=\frac1{\sqrt d},\quad u=s\sqrt{\tfrac{d+1}{d}},\quad a=t+(d-1)u,\quad b=d-a,\quad \delta=1-t-b .
```
Direct substitution gives
```math
u=\frac{(x^2+1)(x+1)}{x(x^2+x+1)},\qquad u-1=\frac1{x(x^2+x+1)}>0,\qquad \delta=(d-1)(u-1)=\frac{x^2-1}{x(x^2+x+1)}>0,
```
and the defining identity of $`s`$ is $`s\,(d\sqrt d-1)=(d-1)\sqrt{d+1}`$.

For a POVM $`M`$ write
```math
S(M)=\sum_{i=1}^{d+1}\operatorname{Tr}(P_iM_i),\qquad p(M)=\operatorname{Tr}\big(P_f(I-M_f)\big),\qquad q(M)=\operatorname{Tr}(P_{\rm core}M_f).
```
## Step 1. Lower bound: an explicit simulation at $`v^{\ast}`$

Fix a label $`j`$ and a sign $`\sigma=\pm1`$. Let
```math
z=\sigma s\,f+\sqrt{1-s^2}\,x_j .
```
For $`i\ne j`$ let $`y_i=x_i-\langle z,x_i\rangle z`$, the projections onto $`z^\perp`$, and let $`G_Y`$ be their Gram matrix. Since $`\langle z,x_i\rangle=-\sqrt{1-s^2}/d`$ for all $`i\ne j`$, $`G_Y=G_0-\frac{1-s^2}{d^2}J`$, where $`G_0`$ is the Gram matrix of $`d`$ simplex vectors (eigenvalues $`\frac{d+1}d`$ with multiplicity $`d-1`$ and $`\frac1d`$ on the all-ones vector) and $`J`$ is the all-ones matrix. So $`G_Y`$ has eigenvalues $`\frac{d+1}d`$ (multiplicity $`d-1`$) and $`\frac1d-\frac{1-s^2}{d}=\frac{s^2}d`$. In particular $`G_Y`$ is invertible. Let $`w_i`$ be the columns of $`Y G_Y^{-1/2}`$ (the polar, or Löwdin, orthonormalisation). Then $`\{z\}\cup\{w_i\}_{i\ne j}`$ is an orthonormal basis of $`\mathbb C^{d+1}`$. Define the labelled projective measurement
```math
F^{(j,\sigma)}_f=|z\rangle\langle z|,\qquad F^{(j,\sigma)}_i=|w_i\rangle\langle w_i|\ (i\ne j),\qquad F^{(j,\sigma)}_j=0 .
```
*Score.* As $`w_i\perp z`$, $`\langle x_i,w_i\rangle=\langle y_i,w_i\rangle=(G_Y^{1/2})_{ii}`$. The vectors $`y_i`$ are permuted by the symmetries of the simplex that fix $`x_j`$, so all diagonal entries of $`G_Y^{1/2}`$ are equal to $`\operatorname{Tr}G_Y^{1/2}/d`$. Hence
```math
S(F^{(j,\sigma)})=d\Big(\frac{(d-1)\sqrt{(d+1)/d}+s/\sqrt d}{d}\Big)^2=\frac{\big((d-1)\sqrt{d+1}+s\big)^2}{d^2}=ds^2,
```
where the last equality is the defining identity of $`s`$ ($`(d-1)\sqrt{d+1}+s=d\sqrt d\,s`$).

*Twirl.* Average $`F^{(j,\sigma)}`$ uniformly over $`\sigma`$ and over the symmetry group $`S_{d+1}`$ of the simplex (realised by real orthogonal maps $`O`$ of the core with $`Ox_i=x_{\pi(i)}`$, extended by $`Of=f`$), relabelling outcome $`i`$ to $`\pi(i)`$. Call the result $`\bar F`$; it is projective-simulable. Its properties:
- The sign average kills all cross terms between the core and $`f`$.
- The stabiliser of $`x_i`$ acts on $`x_i^\perp\cap\mathbb C^d`$ by the standard representation of $`S_d`$, which is irreducible and has no trivial component. Hence $`\bar F_i=\alpha P_i+\gamma(P_{\rm core}-P_i)+\varphi P_f`$, and $`\bar F_f=\mu P_f+\nu P_{\rm core}`$.
- The constants follow from totals over the $`d+1`$ labels: the core labels receive $`d`$ basis vectors in each measurement, so $`\operatorname{Tr}\bar F_i=\frac d{d+1}`$; the total score is $`ds^2`$, so $`\alpha=\frac{ds^2}{d+1}`$; the $`f`$-weight of the core vectors is $`1-s^2`$, so $`\varphi=\frac{1-s^2}{d+1}`$. Further, $`\mu=s^2`$, and $`\nu=\frac{1-s^2}d`$ because the average of $`P_j`$ over $`j`$ is $`P_{\rm core}/d`$.

Put $`p^{\ast}=1-s^2`$. Then $`\mathcal D_{v}(E)`$ with $`v=v^{\ast}`$, i.e. $`d(1-v)/(d+1)=p^{\ast}`$, has exactly the same values: $`\operatorname{Tr}(P_i\cdot)=\frac{d}{d+1}(1-p^{\ast})=\frac{ds^2}{d+1}`$ and $`\langle f|\cdot|f\rangle=\frac{p^{\ast}}{d+1}`$ for outcome $`i`$, trace $`\frac d{d+1}`$, and $`1-p^{\ast}=s^2`$ on $`f`$ and $`p^{\ast}/d`$ on each core direction for outcome $`f`$. So $`\bar F=\mathcal D_{v^{\ast}}(E)`$, and $`v^{\ast}(E)\ge v^{\ast}`$.

## Step 2. Upper bound: a linear witness

**Claim.** Every labelled projective measurement $`F`$ satisfies
```math
W(F):=S(F)-b\,p(F)+(t+b)\,q(F)\ \le\ a. \tag{W}
```
$`W`$ is linear in $`F`$, so (W) extends to all projective-simulable POVMs. Let $`k=\operatorname{rank}F_f`$ and $`\ell=d+1-k=\operatorname{rank}(I-F_f)`$. Then $`q-p=\operatorname{Tr}F_f-1=k-1`$.

**Case $`k=0`$.** Then $`p=1`$, $`q=0`$, and $`S\le\sum_i\operatorname{Tr}(P_{\rm core}F_i)\le\operatorname{Tr}P_{\rm core}=d=a+b`$.

**Case $`k=d+1`$.** Then $`F_f=I`$, $`S=0`$, $`p=0`$, $`q=d`$, and (W) reads $`(t+b)d\le a`$. With $`t+b=1-\delta`$ and $`a=d-1+t+\delta`$, this is $`(d+1)\delta\ge1-t`$, i.e. $`(x^2+1)(x+1)\ge x^2+x+1`$, which holds.

**Case $`k=1`$.** $`F_f=|z\rangle\langle z|`$ and $`p=q=1-|\langle f,z\rangle|^2`$. The other $`d`$ basis vectors use at most $`d`$ labels, so some label $`j`$ is unused. Let $`H=tP_j+u(P_{\rm core}-P_j)`$. For $`i\ne j`$, writing $`x_i=-\frac1dx_j+r_i`$ with $`r_i\perp x_j`$, $`\|r_i\|^2=1-\frac1{d^2}`$,
```math
\langle x_i,H^{-1}x_i\rangle=\frac{1}{d^2t}+\frac{1-1/d^2}{u}=1
```
(this is the defining identity of $`s`$ again). By the rank-one Schur criterion, $`P_i\le H`$ for all $`i\ne j`$. Therefore
```math
S\le\sum_{i\ne j}\operatorname{Tr}(HF_i)=\operatorname{Tr}\big(H(I-F_f)\big)=a-\langle z|H|z\rangle\le a-t\,q,
```
using $`H\ge tP_{\rm core}`$ (as $`u\ge t`$). This is (W), because $`p=q`$.

**Case $`2\le k\le d`$.** At most $`\ell\le d-1`$ core labels occur; enlarge them to a set $`J`$ of exactly $`\ell`$ labels. Let $`V`$ be the $`d\times\ell`$ matrix with columns $`x_i`$, $`i\in J`$, and $`G=V^{\ast}V`$. Its eigenvalues are $`\frac{d+1}d`$ (multiplicity $`\ell-1`$) and $`\frac{k}{d}`$ on the all-ones vector, because $`\|\sum_{i\in J}x_i\|^2=\ell k/d`$. Let
```math
Z=\operatorname{Tr}\sqrt G=(\ell-1)\sqrt{\tfrac{d+1}d}+\sqrt{\tfrac kd},\qquad H=\frac Z\ell\sqrt{VV^{\ast}}.
```
By symmetry the diagonal of $`\sqrt G`$ is constant, equal to $`Z/\ell`$. Since $`H^{+}=\frac\ell Z\,VG^{-3/2}V^{\ast}`$, we get $`\langle x_i,H^+x_i\rangle=\frac\ell Z(\sqrt G)_{ii}=1`$ for $`i\in J`$, so $`P_i\le H`$ by the Schur criterion. Hence $`S\le\operatorname{Tr}\big(H\,P_{\rm core}(I-F_f)P_{\rm core}\big)`$.

Let $`\Pi=I-F_f`$, a projector of rank $`\ell`$. Since $`\Pi P_{\rm core}\Pi=\Pi-|\Pi f\rangle\langle\Pi f|`$ and $`\|\Pi f\|^2=p`$, the operator $`P_{\rm core}\Pi P_{\rm core}`$ has nonzero eigenvalues $`1`$ (multiplicity $`\ell-1`$) and $`1-p`$. The nonzero eigenvalues of $`H`$ are $`\frac Z\ell\sqrt{\frac{d+1}d}`$ (multiplicity $`\ell-1`$) and the smaller one $`h_{\min}=\frac Z\ell\sqrt{\frac kd}`$. By von Neumann's trace inequality,
```math
S\le\operatorname{Tr}H-h_{\min}\,p=\frac{Z^2}\ell-h_{\min}\,p .
```
The right-hand side of (W) is $`a+bp-(t+b)(p+k-1)=\ell-1+t+k\delta-tp`$. So (W) follows from the two inequalities
```math
\text{(i)}\ \ h_{\min}\ge t,\qquad\text{(ii)}\ \ \ell-\frac{Z^2}\ell\ \ge\ 1-t-k\delta .
```
*Proof of (i).* It says $`Z\sqrt k\ge\ell`$. For $`\ell=1`$ (i.e. $`k=d`$), $`Z\sqrt k=d/\sqrt d=\sqrt d\ge1`$. For $`\ell\ge2`$, $`Z\ge(\ell-1)+\sqrt{k/d}`$, so it suffices that $`(\ell-1)(\sqrt k-1)+k/\sqrt d\ge1`$. If $`k\ge4`$ the first term alone is at least $`\ell-1\ge1`$. If $`k\in\{2,3\}`$, then $`\ell-1=d-k\ge1`$ and $`\sqrt k-1\ge\sqrt2-1>0.41`$. For $`d-k\ge3`$ the first term alone exceeds $`1.24`$. For $`d-k\in\{1,2\}`$ we have $`d\le k+2\le5`$, so $`k/\sqrt d\ge2/\sqrt5>0.89`$ and the sum exceeds $`1.3`$. (`scripts/chain.py` also checks (i) for every $`2\le k\le d\le2000`$.)

*Proof of (ii), first half.* A direct computation gives
```math
\ell-\frac{Z^2}\ell=\frac{d-k}{d}\cdot\frac{\sqrt{d+1}-\sqrt k}{\sqrt{d+1}+\sqrt k}.
```
We show this is at least $`(1-\sqrt{k/d})^2=(\sqrt d-\sqrt k)^2/d`$. For $`k=d`$ both sides vanish. Otherwise write $`d-k=(\sqrt d-\sqrt k)(\sqrt d+\sqrt k)`$ and divide by $`(\sqrt d-\sqrt k)/d>0`$: the claim becomes $`(\sqrt d+\sqrt k)(\sqrt{d+1}-\sqrt k)\ge(\sqrt d-\sqrt k)(\sqrt{d+1}+\sqrt k)`$. The difference of the two sides is $`2\big(\sqrt{k(d+1)}-\sqrt{dk}\big)>0`$.

*Proof of (ii), second half.* We show $`(1-\sqrt{k/d})^2\ge1-t-k\delta`$. With $`y=\sqrt k\in[\sqrt2,x]`$, the difference is
```math
g(y)=\Big(\frac1{x^2}+\delta\Big)y^2-\frac2xy+\frac1x,
```
a convex quadratic with vertex at $`y_0=\frac{x}{1+\delta x^2}=\frac{x(x^2+x+1)}{x^3+x^2+1}=1+\frac{x-1}{x^3+x^2+1}<\sqrt2`$. So $`g`$ is increasing on $`[\sqrt2,x]`$ and the worst case is $`k=2`$. Multiplying $`g(\sqrt2)\ge0`$ by $`x/2`$ and inserting $`\delta`$, it becomes
```math
\frac{x-1}{x(x^2+x+1)}\ \le\ \Big(1-\frac1{\sqrt2}\Big)^2 .
```
The left side is at most $`\frac1{12}`$, because $`12(x-1)\le x^3+x^2+x`$ is $`x^3+x^2-11x+12\ge0`$, whose minimum over $`x>0`$ (at $`x\approx1.61`$) is positive. The right side is $`0.0858\ldots>\frac1{12}`$.

This proves (W).

## Step 3. Conclusion

For $`\mathcal D_v(E)`$ one computes $`p=q=\frac{d(1-v)}{d+1}`$ and $`S=d(1-p)`$, so $`W(\mathcal D_v(E))=d-(d-t)\,p`$. Thus (W) holds iff $`p\ge\frac{b}{d-t}`$. Using $`u=s\sqrt{(d+1)/d}`$ and the definition of $`s`$, $`\frac{(d-1)u}{d-t}=s^2`$, hence $`\frac b{d-t}=1-s^2`$. So simulability forces $`\frac{d(1-v)}{d+1}\ge1-s^2`$, i.e. $`v\le\frac{(d+1)s^2-1}d=v^{\ast}`$. Together with Step 1 this proves the theorem. $`\blacksquare`$

## Numerical checks

See `scripts/` and the README. They are checks of the argument above, not part of it.
