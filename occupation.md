---
title: "A quantitative occupation bound for Yang pairing of four-forms"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · four of eight fermions"
---

# Statements

Let $m\ge12$ be an integer. Work on $\mathbb C^{2m}$ with ordinary exterior multiplication, increasing determinants orthonormal, and inner product linear in the second slot. For a form $U$ of degree $d$, write $(U_j)_{I,J}=\langle e_I e_J,U\rangle$ for increasing indices of sizes $j,d-j$. Its one-body matrix $\rho_U=U_1 U_1^*$ has trace $d$ for unit $U$. Set
$$
 F_m=\frac{6(m-2)(m-3)}{m(m-1)},\qquad
 \kappa=\frac{3m-14}{2(m-1)} .
$$
The maximum squared product of two unit four-forms is $F_m$ by [E]. We strengthen that result in terms of the one-body occupations.

**Theorem.** For any complex unit four-form $X$,
$$
 \|X^2\|^2+\kappa\|\rho_X-(2/m)I\|_{\rm HS}^2\le F_m .
 \tag{1}
$$
Equality holds exactly for normalized squares of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$, allowing a common unitary and phase. The coefficient is asymptotically best possible: a single determinant forces any such coefficient to be at most $F_m/(4-8/m)=3(m-3)/(2(m-1))$. We do not claim the best finite coefficient.

For arbitrary unit four-forms $X,Y$ we also have
$$
 \|XY\|^2+\kappa\left\|\frac{\rho_X+\rho_Y}{2}-\frac2m I\right\|_{\rm HS}^2\le F_m .
 \tag{2}
$$
For a unit **eight-fermion state** $\Psi$, let $\lambda$ be the largest eigenvalue of $\Psi_4\Psi_4^*$, at trace $70$ as in [Q]. Then
$$
 \left\|\rho_\Psi-\frac4m I\right\|_{\rm HS}^2
 \le \left(\frac4\kappa+\frac4\lambda\right)(F_m-\lambda).
 \tag{3}
$$
This controls the sum of squared deviations of all one-body occupations. It is not a bound on the distance of the vector to the paired orbit. For instance, (1) at $m=12$ has $\kappa=1$ and $F_m=45/11$.

# Proof of the occupation bound

Write $h=1/(m-1)$, $z=1/m=h/(1+h)$, so $0<h\le1/11$, $2\kappa=3-11h$. Maximize on the compact unit sphere the quartic
$$
 G(X)=\|X^2\|^2+\kappa\operatorname{Tr}\rho_X^2 .
$$
The desired maximum is $B=F_m+8\kappa z$. The normalized $\omega^2$ attains $B$ by counting: each orbital has occupation $2/m$, and each four-pair subset occurs six times in the product of the two pair sums of order two.

Take any maximizing $X$ and abbreviate $G=G(X)$, $K=X_2$, $\rho=\rho_X$. At this maximum we have for every four-form $H$
$$
 G\langle H,X\rangle
 =\langle XH,X^2\rangle+\kappa\operatorname{Tr}(H_1^*\rho X_1)
 =2\langle H,X\rangle+(\kappa-2)\operatorname{Tr}(H_1^*\rho X_1)
   +\operatorname{Tr}(H_2^*KK^*K).
 \tag{4}
$$
Indeed differentiate $G(X+sH)-G\|X+sH\|^4$ at real $s=0$, divide by four and use both $H$ and $iH$. The last equality is [E, (2)], the polarized determinant expansion, valid without any optimality assumption.

## A two-form direction

Take a unit Takagi vector $g$ of the symmetric matrix $K$ at its largest singular value $s>0$, so $K\bar g=s g$. Use the unitary normal form of a two-form [R] to write
$$
 g=\sum_{i=1}^m \sqrt{q_i}\,p_i,\quad p_i=e_{2i-1}e_{2i},\quad
 q_i\ge0,\quad\sum_i q_i=1.
$$
Set $x=s^2,\ r=\sum_i q_i^2,\ c=\max_i q_i,\ t=\operatorname{Tr}(\rho_g\rho)$.
Here $\rho_g$ is diagonal with entries $q_i$ twice. We have
$$
 z\le c\le1/2,\qquad z\le r,\qquad x\le 2(1-r)\le W=2(1-z).
 \tag{5}
$$
Indeed $\langle g^2,X\rangle=s$ gives the bound on $x$. In a Takagi expansion $K=\sum_\alpha s_\alpha v_\alpha v_\alpha^T$ with $v_1=g$, the $p_i,p_i$ entry vanishes. Thus $s q_i\le\sum_{\alpha>1}s_\alpha |(v_\alpha)_{p_i}|^2\le s(1-q_i)$.

Let $n_i$ be the sum of the two orbital occupations in pair $i$, and $P_i$ the probability of joint occupation. The $p_i$ entry of $K\bar g=s g$ and Cauchy–Schwarz give $x q_i\le(1-q_i)P_i$; only the other $m-1$ pairs contribute. In particular $x\le(1-c)/c$, and $n_i\ge2x q_i/(1-q_i)$. Using $\sum_i n_i=4$,
$$
 t=4c-\sum_i(c-q_i)n_i
 \le4c-2x\sum_i\frac{(c-q_i)q_i}{1-q_i}
 \le4c-2x(c-r).
 \tag{6}
$$
We need a second estimate sharp at $q_i=z$. The exact expansion of $q/(1-q)$ through its linear term at $z$ has remainder $(q-z)^2/((1-z)^2(1-q))$. Consequently
$$
 \sum_i\frac{(c-q_i)q_i}{1-q_i}
 =1-(1-c)\sum_i\frac{q_i}{1-q_i}
 \ge \frac{c-z}{1-z}-\frac{r-z}{(1-z)^2},
$$
using $\sum_i(q_i-z)^2=r-z$ and $1-c\le 1-q_i$. By (6),
$$
 t\le 4z+\frac{2(c-z)}{1-z}(W-x)+\frac{2x(r-z)}{(1-z)^2}.
 \tag{7}
$$

## The signed moment test

Here we give the change to [E, (6)–(9)], including the free parameter of the test. Let $J$ be the skew matrix of $g$ in the chosen real coordinates, and $D=\wedge^2 J$ the matrix of its two-by-two minors. In (4) take $H=g^2$. By [E, (6)] or direct expansion,
$$
 H_1X_1^*=2s\rho_g,\qquad H_2=2(gg^T-D).
$$
The split pairing counts $\langle H,X\rangle$ six times at degree two, so $\operatorname{Tr}(DK)=-2s$. Hence
$$
 G=2+(2\kappa-4)t+2x-\frac2s\operatorname{Re}\operatorname{Tr}(DKK^*K).
$$

For $\alpha>1$ set $w_\alpha=v_\alpha^*|D|v_\alpha$, $b_\alpha=\operatorname{Re}(v_\alpha^TDv_\alpha)$; then $|b_\alpha|\le w_\alpha$ by real orthogonal diagonalization of the real symmetric $D$. Put masses $(w_\alpha\mp b_\alpha)/2$ at $\pm s_\alpha$. The moments of this positive measure on $[-s,s]$ satisfy
$$
 M_0\le2m-1-r,\qquad M_1=s(2+r),\qquad
 M_2\le3t/2-xr,\qquad M_3=s^3r-\operatorname{Re}\operatorname{Tr}(DKK^*K).
$$
Indeed the first Takagi vector, omitted in this measure, has $w_1=b_1=r$ since $Dp_i=q_ip_i$. The odd moments follow from the Takagi expansion. The total trace of $|D|$ is $2(\sum_i\sqrt{q_i})^2-1\le2m-1$. Its diagonal on any two orbitals is the geometric mean of their $\rho_g$ entries. Replacing it by the arithmetic mean in $\operatorname{Tr}(|D|KK^*)$ counts three partners per occupied orbital, giving the second-moment bound.

For $a\ge0$ integrate $(s-u)(u-as)^2\ge0$ on this measure. Substitution gives
$$
 \begin{aligned}
 G\le{}&2+(2\kappa-4)t+2x-2xr\\
 &+2\left\{(1+2a)(3t/2-xr)-(2a+a^2)x(2+r)+a^2 x(2m-1-r)\right\}.
 \end{aligned}
 \tag{8}
$$

## Two ranges

Suppose first $c\le4/9$. Set $a=h$ in (8). With $A=2-8h-6h^2$ and $b=2-5h>0$, this yields
$$
 G\le 2+\{A-4(1+h)^2(r-z)\}x+bt,\qquad B=2+AW+4zb .
$$
Substituting (7) gives
$$
 B-G\ \ge\
 \left(A-2b\frac{c-z}{1-z}\right)(W-x)
 +\frac{10h\,x(r-z)}{(1-z)^2}.
$$
Both terms are nonnegative by (5): the first coefficient is at least
$2(1-6h-52h^2)/9>0$ by $0<h\le1/11$. Equality requires $x=W$, hence $r=z$ and $X$ is proportional to $g^2$ by equality in Cauchy–Schwarz. This is the claimed paired case.

For $4/9\le c\le1/2$ take $a=0$ in (8), and let $\beta=2\kappa-1=2-11h\in[1,2)$. By (6),
$$
 \begin{aligned}
 G&\le 2+(2-4r)x+\beta t\\
 &\le 2+4\beta c+2x(1-\beta c-(2-\beta)r)\\
 &\le M(c)=2+4\beta c+2\frac{1-c}{c}(1-\beta c-(2-\beta)c^2).
 \end{aligned}
$$
Indeed replace $r$ by $c^2\le r$ first, then $x$ by $(1-c)/c$ since the new bracket decreases to $(2-\beta)/4$ at $c=1/2$. We have $M''(c)=4/c^3+44h>0$ and
$$
 B-M(4/9)=\frac{27+151h-3116h^2}{162(1+h)},\qquad
 B-M(1/2)=\frac{h(9-31h)}{2(1+h)} .
$$
Both are positive (for the first numerator use concavity and the endpoints $0,1/11$). Thus $G<B$ on this range. This completes (1).

# Two inputs and the physical state

For (2) put $w_\pm=\|X\pm Y\|^2/4$, $U_\pm=(X\pm Y)/\|X\pm Y\|$, dropping any zero-weight term. Then $\sum w_\pm=1$, $XY=w_+ U_+^2-w_-U_-^2$ by polarization and $\sum w_\pm\rho_{U_\pm}=(\rho_X+\rho_Y)/2$. Apply convexity of both squared norms and (1).

For (3) let $X$ be a unit Takagi vector of the symmetric split $\Psi_4$ at its top singular value $\sqrt\lambda>0$. In particular $\langle\Psi,XH\rangle=\sqrt\lambda\langle X,H\rangle$ for every four-form $H$. Thus $L=X^2-\sqrt\lambda\,\Psi$ is orthogonal to $\Psi$, and
$$
 \kappa\|\rho_X-2zI\|_{\rm HS}^2+\|L\|^2\le F_m-\lambda.
$$
Let $D_T$ be the sum of the orbital actions of a Hermitian $T$ of Hilbert–Schmidt norm one. It is a derivation, and $\langle U,D_T U\rangle=\operatorname{Tr}(T\rho_U)$ by the split definition. Thus
$$
 \sqrt\lambda\,\operatorname{Tr}\big(T(2\rho_X-\rho_\Psi)\big)
 =\langle\Psi,D_T L\rangle.
$$
On eight-forms the spectrum of $D_T$ consists of sums of eight distinct indexed eigenvalues of $T$. Two such sums differ by at most four by Cauchy–Schwarz, since the difference of their indicator vectors has squared norm at most sixteen. Subtracting the midpoint of the spectral interval on the right therefore bounds its modulus by $2\|L\|$, using $L\perp\Psi$. Taking the supremum over $T$ gives
$$
 \|\rho_\Psi-4zI\|_{\rm HS}
 \le 2\|\rho_X-2zI\|_{\rm HS}+2\|L\|/\sqrt\lambda .
$$
Cauchy–Schwarz with the two terms of the deficit proves (3).

# References and reproduction

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
* [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Conjecture 5.6 and Lemma 5.7.
* [E] Zhang and Cui, [Yang pairing for the exterior product of two four-forms in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/7048758887f3ed49005b0ba3ddbd8f8f5c1f6721/extension.pdf), preceding version of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). We reuse the split and Takagi identities; the maximum in the present proof is for a different quartic.

The signs above need only rational arithmetic. The script occupation.py checks the algebra and endpoints with SymPy; checkocc.py uses Gaussian integers and fractions for separate complex examples and negative controls. Neither script is required for the proof.
