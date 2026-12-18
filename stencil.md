---
title: "An exact Yang pairing bound at threshold two in every cut order"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

For positive integers $r,k,l$ put $m=r+k+l$, $a=2r$ and
$$
 c_r=\max_{1\le j\le a}j^2(a+1-j).
$$
Assume
$$
 l>r,\qquad e=c_r\tau\le2,\qquad
 \tau=\frac1{2k}+\frac1{2(l-r)}. \tag{1}
$$
For arbitrary complex unit forms $X,Y$ of degrees $2r,2l$ on $2m$ orbitals, the sharp bound is
$$
 \|XY\|^2\le f=\binom{r+k}r\binom{r+l}r\bigg/\binom mr .
$$
Here products are exterior products, increasing determinants are orthonormal, and the inner product is linear in the second entry. If (1) holds in both orders of $k,l$, the only maximizing pairs are normalized powers
$$
 P_j=\frac{\omega^j}{j!\sqrt{\binom mj}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
of the same equal pairing form, up to phases and unitary change of basis. In particular **$k,l\ge c_r/2+r$ suffice** for the value and all equality cases.


For [Q] take $n=r+l$, $k=m-n$. At trace $\binom{2n}{2r}$ this is the maximum largest eigenvalue for retaining $2r$ of $2n$ particles. Indeed for a fixed state $V$, maximizing $|\langle V,XY\rangle|^2$ gives the squared top singular value of its split, and maximizing in $V$ first gives the product norm squared. Under both conditions the maximizing states are exactly the paired powers of half-degree $n$. The value criterion may use any permutation of $(r,k,l)$ by maximizing the absolute volume coefficient on three unit inputs, first in any one of the slots.

This removes the requirement $r\ge700000$ from the threshold-two result of [C]. At $r=10$ the symmetric sufficient bound drops from 1382 in [M] to 696 here. The stronger asymptotic range of [C] still applies. The unrestricted finite conjecture remains open. This proof uses a computer-assisted inequality on compact boxes. The two C++ programs accompanying the proof verify it separately.


# Trace criterion and elimination

Use [R,F] for $r=1,2$ respectively, including equality. Henceforth $r\ge3$. We use the two transfer families of [W], the rigidity lemma of [H] and the finite equations of [C, (4)–(6)]. The latter equations themselves require no size hypothesis beyond degree ordering. We recall the precise reduction here.

Use $R_j(X)=X[j]X[j]^*$ with split entries $\langle e_I e_L,X\rangle$ for $|I|=j$, and $*$ on forms for signed conjugate complementation. Put $V_j=\operatorname{Tr} R_j(X)R_j(Y)$ and $U_j=\operatorname{Tr} R_j(X)R_j(*Y)$. We have $V_0=1$, $U_a=\|XY\|^2$ and
$$
 U_h=\sum_{j=0}^h(-1)^j\binom{a-j}{h-j}V_j,\qquad
 Q_h^{(d)}(V)=\sum_{j=h}^a\frac{(-1)^{j-h}\binom jh^2}
 {\binom{2d+h+j+1}{j-h}}V_j .
$$
For odd $h$, $Q_h^{(k)}(V)$ and $Q_h^{(l-r)}(U)$ are nonnegative and vanish on $P_r,P_l$ by the transfer formulas and paired contact in [W]. On the trial $U_a=f$ by counting. It suffices to express $fV_0-U_a$ as a strictly positive combination of these $a$ rows, independent on columns $1,\ldots,a$. The full trace list on any maximizing pair must then agree with the paired one. Under both conditions, complete such a pair to a maximizing triple and apply this to both pairs containing the first input. The mixed-trace rigidity lemma [H] gives simultaneous pairing.

Write
$$
 \alpha=1/(2k\tau),\quad \beta=1-\alpha=1/(2(l-r)\tau).
$$
For $0\le v\le\tau$ put $w_j=vj^2(a+1-j)$, so $0\le w_j\le2$ on $1,\ldots,a$. Define
$$
 m_j=\begin{cases}1& j\text{ odd},\\ w_j& j\text{ even},\end{cases}
 \qquad b_j=\begin{cases}w_j& j\text{ odd},\\ 1& j\text{ even}.\end{cases}
$$
All matrices hereafter have indices $1,\ldots,a$ **excluding zero**. Use the strictly lower bidiagonal $M_{j,j-1}=m_j$, the diagonal $J_{jj}=(-1)^j$ and the upper triangular matrices, $h\le t$,
$$
 \begin{aligned}
 (P_\theta)_{ht}&=\frac{(-\theta)^{t-h}}{(t-h)!}
 \prod_{j=h+1}^t\frac{b_j}{1+(h+j+1)\theta v},\\
 (C_\beta)_{ht}&=\frac{(-\beta)^{t-h}}{(t-h)!}
 \prod_{j=h+1}^t\frac{b_j}{1+(t+j)\beta v}.
 \end{aligned}
$$


Use row vectors $x,y$ supported at odd sites, writing $x_i,y_i$ for the values at $2i+1$, $0\le i<r$. Let $e_a$ select the last site and let $t_*$ be a scalar. The cancellation equations are
$$
 xP_\alpha+(yP_\beta+t_*e_a)\exp(M)J=0
 \quad\Longleftrightarrow\quad
 xH=y-t_* e_a,\qquad H=P_\alpha\exp(M)C_\beta . \tag{2}
$$
Indeed $\exp(M)J$ is an involution by $JM=-MJ$, and $C_\beta=JP_\beta^{-1}J$ by [C] or binomial inversion [W]. Multiply by the involution and then $P_\beta^{-1}J$. At $v=\tau$ these are the desired equations after dividing trace coordinates and rows by their scales $s_j$, where $s_0=1$ and $s_j/s_{j-1}$ is $a+1-j$ for odd $j$, $1/(j^2\tau)$ for even $j$. This follows by the consecutive ratios in $Q$ and the exponential of a bidiagonal matrix. In particular $t_*$ multiplies $U_a/s_a$; column zero will be determined on the trial.

# Local inequalities

Put $g=3/2$. Consider the cone of positive lists with
$$
 g^{-1}\le x_i/x_{i-1}\le g \qquad(1\le i<r).
$$
For a site $i$ of the **list**, let $\mathcal J_i=\{j:1\le j<r,\ |j-i|\le4\}$. The following lemma will be checked for all $0\le v\le 2/c_r$ and $0\le\alpha\le1$ with $\beta=1-\alpha$.

**Lemma.** Everywhere on this cone, $(xH)_{2i+1}>0$ for all $i$ and $-(xH)_a>0$. For each $1\le i<r$ there are real numbers $p_j$, $j\in\mathcal J_i$, independent of $x$, such that
$$
 \sum_{j\in\mathcal J_i}p_j (xH)_{2j}
 \begin{cases}
 >0&x_i=g x_{i-1},\\
 <0&x_i=x_{i-1}/g .
 \end{cases} \tag{3}
$$
The same coefficients serve on both faces. We only need their existence pointwise in the parameters.


## Consequence for the theorem

Solve the $r-1$ internal equations $(xH)_{2j}=0$, $1\le j<r$, with $\sum x_i=1$, $x_i\ge0$ and the weak ratio constraints written as linear inequalities. These conditions force every $x_i>0$. At $v=0$ the equations reduce to $x_i-x_{i-1}=0$: only paths of length zero or one survive from odd sites in (2). The feasible parameter set in $[0,\tau]$ is closed by compactness. At any feasible parameter (3) makes all ratio constraints strict. The square system including normalization must be invertible: a kernel direction would give a line of solutions reaching the boundary of this bounded region. Thus the feasible parameter set is relatively open as well. This proves existence and uniqueness up to normalization on the whole interval.

At $v=\tau$ recover $y_i,t_*$ from (2), all strictly positive by the lemma. Divide by $t_*$ and undo the scales. The constant coefficient follows by evaluation on the trial. Also (2) has nullity one with $t_*\ne0$ on the normalized solution, so there can be no dependence of the odd rows on the positive columns. This gives both conclusions by the trace criterion.


# Reducing the lemma to finitely many boxes

## Path error

Regard the three factors of $H$ as paths with $p$ unit steps up in index, $q$ down and $s$ up, in that order, entirely in $[1,a]$. At fixed output site and fixed $p,q,s$ the input site is determined. Only odd starts contribute. Put $d=p+q+s$. Besides denominators at least one, the path has the factor
$$
 \frac{(-\alpha)^p(-\beta)^s}{p!\,q!\,s!}
$$
and $\lfloor d/2\rfloor$ factors from the profile $w$: each step from an even index uses one profile factor, each step from an odd index contributes 1. The absolute factorial factors sum to at most $2^d/d!$ at that length. At output $2j$, the input entry is at most $g^{|j-i|+(d+1)/2}x_i$ by distance. At $2i+1$ it is at most $g^{d/2}x_i$.

Keep any subset of paths that includes all those of length at most 13. For output $2j$ the total omitted contribution in absolute value is at most
$$
 x_i g^{|j-i|+1}\sum_{d\ge14}\frac{(2\sqrt{2g})^d}{d!}
 < x_i g^{|j-i|+1}/1800 . \tag{4}
$$
Indeed the series is at most $12^7/(14!(1-(7/2)/15))$. For the odd output use $g x_i/1800$. The same latter bound works at output $a$ with $i=r-1$ since its distance from $2i+1$ is one.

We give both truncations. In local indices shifted by $-2i$, keep sites in $[-U,U]$ that also belong to the original interval.

* **verifystencil.cpp** uses $U=22$ and a matrix product. For output site $j'$ in local indices it keeps each of the three leg lengths at most 13, also requiring the site after the first leg to lie within 13 of $j'$.
* **replaystencil.cpp** uses $U=21$ and sums backwards over triples with **total** length at most 13.

All tested output sites have local absolute value at most 8, so neither truncation discards any required path. Longer paths retained in the first program are actual terms of (2).


## Four scalar parameters

Write $n_0=2r+1$, $X_0=2i/n_0$, $Y_0=1/n_0$, $Z_0=n_0^3 v$. The fourth parameter is $\alpha\in[0,1]$. In local indices use
$$
 u_h=X_0+hY_0,\qquad w_{2i+h}=Z_0 u_h^2(1-u_h).
$$
For instance $(4i+h+j+1)v=Y_0^2Z_0(u_h+u_j+Y_0)$ in a denominator. The two reciprocal products of (2) are evaluated in these parameters. The finite spatial window has lower end $\max(-U,1-2i)$ and upper end $\min(U,2(r-i))$.

For $3\le r<2U$ take every $i=0,\ldots,r-1$, fixing $X_0,Y_0$ as above and allowing $0\le Z_0\le2n_0^3/c_r$. For $r\ge2U$ use
$$
 0\le Y_0\le 1/(4U+1),\quad 0\le Z_0\le1351/100.
$$
Indeed evaluating $x^2(1-x)$ at the nearest mesh point to $2/3$ shows
$$
 c_r/n_0^3\ge4/27-1/(4n_0^2)-1/(8n_0^3)>200/1351
$$
since $n_0\ge85$.


In this second range group the sites by the following alternatives:

* $i=0,\ldots,U-1$: set $X_0=2iY_0$.
* $b=r-i=1,\ldots,U-1$: set $X_0=1-(2b+1)Y_0$.
* Both distances at least $U$: let $X_0$ vary independently from 0 to 1.

In computing the site and equation ranges either distance at least $U$ can be represented by $U$. This gives $2U$ boxes for all large orders together. A box may include parameters not realized by physical sites. We bound the retained entries throughout each accepted box; (4) need only hold for the actual sites. The total numbers of starting boxes are 987 and 900 respectively.

## Signs throughout a box

Each program proposes real stencil weights $p_j$ by eliminating the nearby input sites from a combination of the internal even columns. The weights actually tested are signed integers times a common power of two. Nothing relies on the floating calculation producing a particular choice. In (3) take the proposed combination on the upper face, its negative on the lower face. For the odd output or the negative terminal output simply take that signed column.

Bound every input coefficient of this truncated signed combination from below, getting $z_h$ in list indices. Since $x_h$ is positive, this gives a lower bound $\sum z_h x_h$. Subtract the sum of the errors (4) times absolute weights. For (3) normalize $x_{i-1}=1$ and set $x_i=g$ or $1/g$, charging the error at $x_i$ (the upper bound $g$ on either face also suffices). For a single signed column take $x_i=1$.

The minimum for all remaining entries is elementary. Starting at either end with zero, proceed toward the fixed entry or entries. At each free site of coefficient $z$, replace the running number $b$ by
$$
 \min\{g(z+b),(z+b)/g\}.
$$
Indeed the outer tail costs at least $b$ times the current entry, and the current entry divided by its next inward neighbor ranges in $[1/g,g]$. This proves the recursion, including either sign of $z+b$. At a fixed entry add its own coefficient and multiply by that entry. Sum the two sides. Missing sites outside the window have zero coefficient in this truncated test. Both programs require strictly positive lower bounds after the error charge.

# Integer verification

The following details specify how to check the interval calculation. Coefficients use the common denominator $Q=2^{41}$ in the first program and $2^{39}$ in the replay. Each stored tuple $(m,d_1,\ldots,d_4,b)$ represents
$$
 (m+d_1 t_1+\cdots+d_4 t_4+[-b,b])/Q,\qquad -1\le t_j\le1.
$$
The four variables are shared throughout a box, one per parameter. The absolute sum of the six stored integers divided by $Q$ bounds magnitude. Thus the lower bound used for $z$ is $(m-\sum|d_j|-b)/Q$ after the signed combination.


* Addition and subtraction add the error radii. Multiplication retains the constant and linear terms of the affine parts. For inputs with unscaled integer data $m,d,b$ and $m',d',b'$, the remaining unscaled numerator is bounded by
$$
 b|m'|+b'|m|+(b+\|d\|_1)(b'+\|d'\|_1).
$$
  The replay expands this expression differently. Divide by $Q$ to return to the stored scale. Six extra units in the radius cover downward rounding of five coefficients and the bound itself. The same allowance covers division of a tuple by a small positive integer in the replay.
* For a reciprocal, both require a lower bound at least $1/2$. The first takes $q$ approximating the reciprocal of the center and computes $d=1-aq$ for the input $a$. If $\|d\|\le1$ in the tuple magnitude bound, it uses $q(1+d)$ with extra radius $2\|d\|^2$ rounded up, by the exact residual $d^2/a$. The replay expands at the center $c$ with absolute variation bound $w\le1$. The nonlinear remainder is at most $8w^2$, and the previous error radius is multiplied by at most four. Truncation of $1/c$ and then of its approximate square costs at most one and five units, respectively, since $1/c\le2$. Thus eleven extra units suffice for the constant, slope error times variation, rounding the four slopes and the remainder bound.
* The first program encloses a nonnegative interval from zero by rounding its half-width down and using that same value as center, with two extra radius units. Fixed rational data use one extra unit. Each split halves the relevant stored slope by integer division and shifts the center by the new slope in either direction, adding one radius unit if the old slope was odd. The replay instead keeps integer endpoints with outward rounding and splits at integer midpoints. These constructions cover the parent parameter ranges. The tests are for entire boxes, with no monotonicity assumption.

* The face recursions round lower bounds down and charges up. In the first program use $1/1800$ in (4), and in the replay the looser $1/1750$. Each accepted node passes all tests; otherwise both children must pass. Excessive subdivision, loss of resolution or an unresolved test is a failure.
* Tuple arithmetic uses signed 64-bit storage and signed 128-bit products. The absolute integer sum is guarded at $2^{56}$ or $2^{55}$, respectively. Products before rescaling are bounded by the product of absolute sums, with a guard before storing; sums of two allowed tuples fit before the guard. The reciprocal formulas guard the variation or residual before squaring. Integer parameters and stencil weights are small (the latter at most $128Q$ in absolute integer units); the face recursions use 128-bit accumulators, with at most 23 sites and growth at most $3/2$ per step. None of these sizes depends on the unbounded physical dimension. The only use of floating point is to suggest the weights in (3).

# Reproduction

Run the programs in the repository directory, with assertions enabled. Both computations start from the full parameter domains, with no external coefficient files. For example, with GNU g++ 13.3.0:

```sh
g++ -std=c++20 -O3 verifystencil.cpp -o verifystencil
./verifystencil
g++ -std=c++20 -O3 replaystencil.cpp -o replaystencil
./replaystencil
```

The following numbers of accepted leaves were obtained. The exact choice of local combinations and hence the counts may depend on the proposal calculation.

$$
 \begin{array}{c|r|r|r|r}
 &r<2U&r\ge2U&\text{total}&\text{maximum depth}\\\hline
 \text{matrix}&82513&115576&198089&22\\
 \text{paths}&92988&151828&244816&22
 \end{array}
$$
The first program's least certified margin was $2829718/2^{41}$ in its local normalizations. The tests prove the lemma on every box in the finite cover, hence give the claimed result.

As a supplementary check run **python3 -B auditstencil.py** with Python 3.10 or later and python-flint 0.9.0. This checks the tail and mesh estimates, and on 24 small systems it uses forward transfer weights, the full binomial transformation and exact vertex enumeration for the adjacent ratios. It detects taking the inverse before restricting and 372 reversed signs. These small controls are not used for coverage.


# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
[R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [F] [Four-particle reductions](https://github.com/DelicateNorman/pc-90157/blob/7ec3a087e98252f67350a241d48928f5d0e5e8dc/fourall.pdf).
* [W] [The two transfer families](https://github.com/DelicateNorman/pc-90157/blob/7ec3a087e98252f67350a241d48928f5d0e5e8dc/wide.pdf).
* [H] [Rigidity from mixed traces](https://github.com/DelicateNorman/pc-90157/blob/7ec3a087e98252f67350a241d48928f5d0e5e8dc/ridge.pdf).
* [M] [The midpoint identity](https://github.com/DelicateNorman/pc-90157/blob/7ec3a087e98252f67350a241d48928f5d0e5e8dc/midpoint.pdf).
* [C] [The finite equations and convolution bound](https://github.com/DelicateNorman/pc-90157/blob/7ec3a087e98252f67350a241d48928f5d0e5e8dc/convolution.pdf).
