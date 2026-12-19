---
title: "Yang pairing for 32 fermions in 82 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

Use the inner product linear in its second argument. Give the increasing determinants norm one and use ordinary exterior multiplication. For a unit complex $32$-form $Z$ in $2m$ orbitals let $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ at $|I|=j$, $|J|=32-j$, and put $R_j(Z)=Z[j]Z[j]^*$. Thus $\operatorname{Tr}R_j(Z)=\binom{32}j$, in particular $\operatorname{Tr}R_{16}(Z)=601080390$.

**Theorem.** In $2m=82$ orbitals, without any restriction on competing states,
$$
 \lambda_{\max}(R_{16}(Z))\ \le\
 f=\binom{16}8\binom{33}8\bigg/\binom{41}8
 =\frac{916354296}{489991}.
$$
Equality holds exactly for the normalized powers $\omega^{16}$ up to phase and orbital unitaries, with $\omega=\sum_{i=1}^{41}e_{2i-1}e_{2i}$.

**Corollary.** At 32 particles and $m\ge41$, for $1\le r\le15$ the sharp bound on $R_{2r}$ is $\binom{16}r\binom{m-16+r}r/\binom mr$, with the same equality statement. Use [M,U] for the other cases. This leaves the middle cut in even dimensions 56 through 80 for 32 particles in this series. The general conjecture [Q] remains open. The asymptotic estimate [F] addresses the leading term; here the claim is exact at a fixed particle number.

We use the results listed below as lemmas. There are three new steps relative to [M]: a matrix comparison over mixing directions, a test combining two opposite phases at different frequencies, and an active-sector estimate keeping the relative phase of two contributions to a four-form. All terminating decimals in the bounds are rational.

# Reduction

In the rest of this paper $m=41$. Write $*$ for signed conjugate complementation and use brackets for the volume coefficient. As in [A] maximize $F=|[A_0 A_1 A_2]|^2$ on three unit inputs of half-degrees $(8,8,25)$. At fixed $A_2=*Z$ this is the squared largest singular value of $Z[16]$. The paired trial gives $f$ by counting the splits of a 16-subset. Assume a nonpaired maximizing $Z$ exists. By polarization at this $Z$ we may take $A_0=A_1=B$; the resulting triple still maximizes under independent variations of all three slots. Choose phases with $B^2=\lambda\sqrt f Z$, $\lambda=\sqrt{F/f}\ge1$.

All three inputs are norming. In particular $R_1(Z)=2R_1(B)$ [S]. We may use every move of one, two or three pairs from either short input to either other input: into the long slot the new short sum is at most 15 [C], and between short slots the other cuts have smaller half-degree 7, 6 or 5 at sum 16 [U]. We use no assumption on the desired middle split.

Let $P_i$ denote the unit paired power of half-degree $i$ in any pairing frame. Write $\iota$ for adjoint multiplication. We will show, in every such frame,
$$
 |\langle P_8,B\rangle|\le X=.460,\quad
 |\langle P_{16},Z\rangle|\le K=.216,\quad
 \|\iota_\omega Z\|^2\le349.76. \tag{1}
$$

# Paired coefficients

Use the pairing real structure, bracket coordinates and primitive levels of [K,A]. In pairing-real coordinates, whole-pair coefficients of real vectors are real, multiplication preserves reality, and a real primitive direction of degree two can be diagonalized by a pairing-preserving unitary. At level $j$ a primitive $2j$-form is lifted to half-degree $a$ by multiplying by $\omega^{(a-j)}/\sqrt{\binom{41-2j}{a-j}}$, with $\omega^{(r)}=\omega^r/r!$. This is an isometry.

Put
$$
 p_j=\binom8j\bigg/\binom{33}j,\qquad
 c_j^2=p_j\binom{25}j\bigg/\binom{16}j,\qquad p=p_1=8/33 .
$$
Take $c_j>0$ through $j=8$. Multiplying by $P_8/\sqrt f$ maps each short level to the same output level with factor $c_j$. The quadratic coefficient of the paired projection of $B^2/\sqrt f$ on level $j$ is $(-1)^j p_j$ times the bilinear square in pairing-real orthonormal coordinates [K]. In particular its real part uses opposite signs for the two real components.


Here is the sign check in all degrees. Let $\mathcal J$ be the antiunitary obtained by conjugating coefficients and acting on each pair by $e_{2i-1}\mapsto e_{2i},\ e_{2i}\mapsto-e_{2i-1}$. For primitive $2j$-forms the bracket $[\Phi\Psi\omega^{(41-2j)}]$ is $(-1)^j\langle\mathcal J\Phi,\Psi\rangle$. To see this fix the $2r$ single positions in $\Phi$ and their orbital choices. Only the same single positions with the opposite choices in $\Psi$ pair against whole pairs. Regrouping the singles relative to the $\mathcal J$ signs costs $(-1)^{\binom{2r}2}=(-1)^r$. On the remaining positions the coefficients on $(j-r)$-subsets of whole pairs sum to zero over supersets of any smaller set, by primitivity and repeated lowering. For a fixed $(j-r)$-subset, summing the other coefficients over disjoint subsets therefore gives $(-1)^{j-r}$ times the coefficient on that fixed subset by inclusion-exclusion. This proves the sign. The positive factors follow by the lift metrics as in [K].

## Sine and initial bounds

Let $k$ be the maximum absolute paired coefficient of $Z$. For either real component $T$ of any rephasing of $Z$, use
$$
 \|T_1\|^2\le V(k)+A\|T_0\|^2+H\|T_2\|^2+J\sum_{j\ge3}\|T_j\|^2, \tag{2}
$$
where
$$
 A=.13,\quad C=1.14,\quad H=39C/41-1,\quad J=76C/41-1,\quad
 V(y)=(y+.00009)^2/.3202 .
$$

Apply [R, One real component] on 16-subsets of 41. For $\sum d_i=0$, $\sum d_i^2=1$ take $s=\sum_{i\in I}d_i$, $\nu=16\cdot25/(41\cdot40)$, $S=s/\sqrt\nu$. Approximate $\sin(1.64s)$ on $|s|\le\sqrt{16\cdot25/41}<3.124$ by the odd polynomial with coefficients at degrees one through eleven, in order,
$$
\begin{aligned}
10^{-13}\cdot (&16399711615097,-7349441735522,986066432847,\\
 &-62162799863,2129350400,-34574851).
\end{aligned}
$$
Both error checks in [R] give an upper bound of 789547 in ten-billionths, below .00009. When $\max |d_i|\le.70$, check [R, (2)] at $.3202$ with the prices $A,H,J$ here. The marked and Newton expansions each have 254 terms. The four independent draws are rescaled by .70, with terms longer than four bounded absolutely. The two degree-20 tests each check 135751 sorted indices; the first lower bound rounded down in billionths is 320298770. For a larger coordinate use $4\nu(.70)^2>.3202(2-32/41)^2$ in the sign test of [R]. This proves (2).

By [K, (2)] the initial short bound is $X_0=25/41$: this is $(1-p)/(1+p)>1/2$, $1-2p\ge p$ and $1-2p\ge p_j+2c_j^2$ for $2\le j\le8$.

Use [A, Two uses of the same comparison]. For clarity, with real parts $x,y$ of the short and last paired coefficients respectively, the comparison there uses
$$
\begin{aligned}
 B_1&=c_1^2/(D+p),\qquad B_j=c_j^2/(D-p_j)\quad (2\le j\le8),\\
 \theta&=\min\{(B_1-B_2)/(1+H),(B_1-\max_{j>2}B_j)/(1+J)\},\\
 M(y)&=(B_1-\theta)(1-y^2)+\theta[V(k)+Ay^2].
\end{aligned}
$$
Here the last coefficient is in bracket coordinates. In the first use take the frame maximizing its modulus, $k=y<1$, $x\ge0$, $D=p$. If $y>p$, $x=0$ is impossible as in [A]. At $x=X_0$ check
$$
 [D+(1-D)x^2-y]M(y)-x^2(1-y)^2<0,\qquad p\le y\le1 .
$$
As in [A], the first-level price only needs $D\ge p$, not strict inequality, because only the imaginary vectors in bracket coordinates couple. By affinity in $x^2$ and [A, (3)] this gives $k\le p$.

For the second use, **after** proving $k\le K$ below, take the short maximizing frame with real short coefficient $x$, $D=.51$ and use $K$ in place of $k$ in $M$. Check the same strict inequality at $x=X,X_0$ for $-K\le y\le K$, and $KB_1<2X^2$, $V(K)+AK^2<1$. This gives the short bound of (1). In both comparisons check $0<\theta<B_1$. Use cubic Bernstein coefficients on 64 equal intervals and independently the separate endpoint extrema of [A] on 8192 equal intervals.

## Product of a tangent and a primitive lift

Write $T=\mathrm i\Psi\omega^{(7)}/\sqrt{\binom{39}7}$ with $\Psi$ a pairing-real unit primitive two-form. In a pairing-preserving diagonalization, $\Psi=\sum_i d_i E_i$, $E_i=e_{2i-1}e_{2i}$, with $d$ as above. On another unit short input at level $j\ge1$, with primitive $\Phi$, multiplication by $T/\sqrt f$ gives
$$
 \mathrm i\,a_j(\Psi\Phi)\omega^{(15-j)},\quad
 a_j=\frac{\binom{15-j}7}{\sqrt{f\binom{39}7\binom{M}{8-j}}},\quad M=41-2j .
$$

Write $\Lambda=\iota_\omega$ and $L_\Psi$ for exterior multiplication. Put $D=\operatorname{diag}(d_1,d_1,\ldots,d_m,d_m)$, and use $\Gamma$ for summed one-body action. By the two identities $[\Lambda,L_\Psi]=-\Gamma(D)$ and $[\Lambda,\Gamma(D)]=2\iota_\Psi$ (check on each pair),
$$
 \Lambda(\Psi\Phi)=-\Gamma(D)\Phi,\quad
 \Lambda^2(\Psi\Phi)=-2\iota_\Psi\Phi,\quad \Lambda^3(\Psi\Phi)=0 .
$$
Thus $\Psi\Phi=\Phi_++\omega\Phi_0+\omega^{(2)}\Phi_-$ with primitives of degrees $2j+2,2j,2j-2$. For $\Phi_0$ take the primitive projection after one lowering and divide by $M$; for $\Phi_-$ lower twice and divide by $(M+1)(M+2)$. Hence
$$
 \|\Phi_+\|\le\sqrt{\frac{(j+1)(41-j)}{41}},\quad
 \|\Phi_0\|\le\frac2M\sqrt{\frac{j(41-j)}{41}},\quad
 \|\Phi_-\|\le\frac{2\sqrt{j(42-j)/41}}{(M+1)(M+2)}.
$$
For the first and last bounds use Yang's two-particle theorem on creation and removal [Q], and contractivity of the primitive projection. For the middle bound take the largest absolute determinant eigenvalue of $\Gamma(D)$: the vector of pair occupations counted by halves has sum $j$, squared norm at most $j$, and one can center before applying Cauchy.

Use the matrix with columns $j=1,\ldots,8$ of resulting norm bounds, zero except in rows $j+1,j,j-1$, where we multiply the preceding right sides by $a_j$ times, respectively,
$$
 \sqrt{\binom{M-2}{15-j}},\quad
 (16-j)\sqrt{\binom{M}{16-j}},\quad
 \binom{17-j}{2}\sqrt{\binom{M+2}{17-j}} .
$$
These are the divided-power factors of the three terms. The upper bounds in positions $(2,1),(1,2),(2,2),(3,2),(2,3)$ are respectively
$.564,.209,.542,.431,.148$. The submatrix with both indices at least three has norm at most $.555$. Round each square root up on the $10^{-8}$ grid and check the column Gram strictly below $(.555)^2 I$. The replay uses ordinary powers, with squared lift metric $q!\,m'!/(m'-q)!$ for $q$ raises and string length parameter $m'$. It rounds up at step $2^{-60}$ and checks the Gram on the positive vector
$(8575165636,4990783737,1241437516,131944656,5957638,87527)$, with componentwise ratio below $(.555)^2$. This suffices by nonnegativity and diagonal similarity.

## Two short tests at the last maximizing frame

Suppose $K\le k=y\le p$. Use the last maximizing frame and choose phases so $Z$ has paired coefficient $y$, $B$ has paired coefficient with real part $x\ge0$. Keep $B^2=\lambda\sqrt f Z$. The imaginary first level of $Z$ vanishes by stationarity on the paired orbit [R].

Use column vectors of norms:

* $z=(s,r,u,g)^t$ for $Z$: first level, real and imaginary second level, then levels at least three combined;
* $h=(v,d,e,w,q)^t$ for $B$: imaginary constant, real first level, real and imaginary second level, then levels at least three combined.

Let $b$ denote the norm of the remaining component of $B$, its imaginary first level $bT$ (use any $T$ if zero). Thus $\|z\|^2=1-y^2$ and $\|h\|^2+x^2+b^2=1$. Define
$$
 D_y=\operatorname{diag}(y+1,y+p,y-p_2,y+p_2,y-p_3).
$$
Taking the real paired coefficient of $B^2/\sqrt f$ and using $\lambda y\ge y$ gives
$$
 h^t D_y h\le (1-y)x^2+(p-y)b^2. \tag{3}
$$
This uses the signs of both second-level components and $p_j\le p_3$ for $j\ge3$.

Take the $5\times4$ matrix $E$ with zero first row followed by the diagonal matrix with entries $c_1,c_2,c_2,c_3$. Set
$$
 F_1=\begin{pmatrix}
 c_1&0&0&0\\
 0&0&.564&0\\
 0&0&.542&.431\\
 .209&.542&0&.431\\
 0&.148&.148&.555
 \end{pmatrix}.
$$
Real short norming tested at $P_8$ and $T$ gives
$$
 (1-y)x\le h^t E z,\qquad (1-1.657y)b\le h^t F_1 z. \tag{4}
$$

For a test $W$ use $\lambda\operatorname{Re}\langle W,B\rangle
=\operatorname{Re}\langle WB,Z\rangle/\sqrt f$. With $P_8$ the paired term is $xy$, and $c_j\le c_3$ for $j\ge3$. With $T$ the $xP_8$ term contributes zero; an imaginary constant can contribute at most $c_1vs$. The product with a real first or second level of $B$ is imaginary and does not couple to the constant or first level of $Z$; in the second level it tests only $u$. The imaginary second level of $B$ gives a real product. The higher levels use the two tail bounds just proved, with $\sqrt{r^2+u^2}\le r+u$. These are the entries of $F_1$.

For the remaining $bT$ term in the second test, use the diagonal estimate from [A, A reflection bound at the last maximizing frame]:
$$
 \operatorname{Re}\langle T^2,Z\rangle/\sqrt f\le \kappa y,\qquad
 \kappa=\frac{41\cdot40}{30\cdot33}<1.657 .
$$
In detail, split a 16-subset into two equal groups. The function of $T^2/\sqrt f$ on this slice is
$\kappa[\sum_{i\in I}d_i^2-(\sum_{i\in I}d_i)^2]$, using the two factors of $\mathrm i$. Against the real slice function of $Z$ the second square has nonnegative expectation by the second phase derivative at a maximum. Each indicator in the first term has expectation at most $y$ against that function, by flipping the corresponding pair sign. This proves (4). In particular $h=0$ is impossible.

## The two tests in all mixing directions

Put $z_*=z/\sqrt{1-y^2}$ and
$$
 L_y=\sqrt{1+y}\,D_y^{-1/2},\qquad
 q_y=\frac{\sqrt{(1-y)(p-y)}}{1-1.657y}.
$$
The matrix with columns $L_y E z_*,q_y L_y F_1 z_*$ must have norm at least one. Indeed its transpose applied to $D_y^{1/2}h$ gives entries at least $\sqrt{1-y}\,x$ and $\sqrt{p-y}\,b$ by (4). Now use (3) and $h\ne0$.

On $l\le y\le h_0$ the columns are bounded above entrywise by freezing $L,q$ at $l$. This follows for $L$ since every offset in $D_y$ is at most one. For $q$ use $2(1.657)(1-y)(p-y)<(1-1.657y)(1+p-2y)$, also checked with $l$ on the left and $h_0$ on the right. By (2) on the real part, $z_*^t Pz_*\le0$ with
$$
 P=\operatorname{diag}(1,-H,0,-J)
       -\frac{V(h_0)+Ah_0^2}{1-h_0^2}I.
$$
It suffices to test nonnegative mixtures, since both columns are nonnegative. For $(u,v)=(1-t,t)$, $0\le t\le1$, let $M=uE+vq_l F_1$. Check
$$
 (u^2+v^2)(I+\rho P)-M^t L_l^2 M\succ0 \tag{5}
$$
for some $\rho\ge0$ at every $t$. Applying to $z_*$ gives a strict norm bound below one by compactness, a contradiction.

Use the smaller of $p$ and the next grid point as the right endpoint of each band starting at $.216+i/500$, $0\le i\le13$. Round $c_1,c_2,c_3,q_l$ up to the next $10^{-12}$ grid point, which increases the columns. Bisect $[0,1]$ as needed until all three degree-two Bernstein matrices on a cell are positive definite for a common $\rho$. Use the symmetric polarization for the middle coefficient. Try $\rho$ in thousandths in order $0,8,12,16,20,24,4,28,32$. This takes 43 cells.

Independently take ten equal $y$ bands, round up on the $2^{-60}$ grid and use both $(1,t)$ and $(t,1)$. On a cell of width $w$ in $t$ check (5) at both ends with $w^2 I/4$ also subtracted, allowing separate prices from $0,10,15,20,5,25,30,35,40$ in thousandths. After testing on the unit vector, convexity of the squared output norm and the chord error at most $w^2/4$ for $t^2$ suffice inside. Bisection gives 47 cells. This proves $k\le K$; the second comparison above now applies.

# The gain from two opposite phase tests

In an arbitrary paired frame rephase $Z$ to have constant $a\ge0$, and write $Z=X'+\mathrm iY$ in the pairing real structure. In this section subscript 3 groups all levels from three on, except in the following definition:
$$
 g_j=\frac{375-(16-j)(26-j)}{41},\qquad G=\sum_{j\ge2}g_j\|Z_j\|^2 .
$$
The gain is $375+41(a^2-G)$, so we need $G\ge a^2+631/1025$. For $a\le .05$, adding (2) for both components gives
$$
 1\le1.13a^2+2(.21609)^2/.3202+1.14G ,
$$
which suffices at the upper endpoint and hence throughout. We used $g_2=39/41$, $g_j\ge76/41$ for $j\ge3$.

For larger $a$ take the applicable row of **phasecoeff82.py**, in order
$$
 (l,h,r,C,A,t,b,d,w,e,j,g,L,\epsilon_0,\epsilon_1,\epsilon_2)
$$
with the first twelve divided by $1000$, $L$ by $10^4$, errors by $10^6$. The intervals $[l,h]$ have endpoints $.05,.085,.13,.216$. Here $j$ is a price; $A,C$ are local to this section. Use $H=39C/41-1$ and $J=76C/41-1$. On the same subset interval $|s|\le3.124$ as before, the three polynomials $R,P,Q$ in the corresponding list (coefficients in increasing order, divided by $10^{15}$) approximate respectively
$$
 \sin(ts),\qquad \sin(bs)+w\sin(ds),\qquad \cos(bs)-w\cos(ds)
$$
within the specified errors. Write $\mathbb E$ for slice expectation and $N_i(P)=\|\Pi_iP\|^2$ for squared slice projection norms as in [R].

In the diagonal direction of the real first level use [R, One real component] with $R$, cutoff $.70$ and
$$
 (\mathbb E[SR])^2-\frac{N_0(R)}A
 -(1+g)\left(\frac{N_2(R)}{H-e}+\frac{N_3(R)}{J-j}\right)>L .
$$
For larger coordinates use $4\nu(.70)^2>L(50/41)^2$ as before. Thus with $V_x=(K+\epsilon_0)^2/L$,
$$
 (1+g)\|X'_1\|^2\le (1+g)(V_x+A a^2)
      +(H-e)\|X'_2\|^2+(J-j)\|X'_3\|^2 .
$$

Now diagonalize the imaginary first level instead, giving $Y_1=u S$ with $u=\|Y_1\|$ (any such $S$ if zero). These changes of coordinates preserve all the norms above. Set
$$
\begin{aligned}
 T&=1-a^2-(1+g)(V_x+A a^2)-C(a^2+631/1025),\\
 W&=g\|X'_1\|^2+e\|X'_2\|^2+j\|X'_3\|^2
              +H\|Y_2\|^2+J\|Y_3\|^2.
\end{aligned}
$$
We claim $u^2\le T+W$. Adding to the preceding inequality and using the unit norm then gives the required lower bound on $G$.

First check $T>0$ and $4\nu r^2 T>K^2-a^2$ at both endpoints; both comparisons are affine in $a^2$. Let $z_i$ be the contribution of whole-pair determinants containing pair $i$ to the constant. Varying its phase gives
$$
 K\ge |a-z_i|+|z_i|\ge\sqrt{a^2+4(\operatorname{Im} z_i)^2}
$$
by reflection. The indicator has levels zero and one only, so $\operatorname{Im} z_i=u\sqrt\nu\,d_i$. If any $|d_i|\ge r$ we have $u^2\le T$. Otherwise use the following tests.

Take the real inner product with the paired vector at phases $\exp(\mathrm i b s)$ minus $w$ times that at $\exp(-\mathrm i d s)$. Each such phase vector is a pairing power, since $s$ is additive on the subset. Replacing the combination by $Q+\mathrm i P$ costs at most $\epsilon_1+\epsilon_2$. Let
$$
\begin{aligned}
 B_*&=K(1+w)+\epsilon_1+\epsilon_2,\qquad v=\mathbb E[SP],\\
 D_*&=v^2-N_2(P)/H-N_3(P)/J\\
 &\hspace{16mm}{}-N_1(Q)/g-N_2(Q)/e-N_3(Q)/j .
\end{aligned}
$$
We have $v>0$: use $\mathbb E S^4<2.945$ from [K, (3)] by its negative slope test, or reconstruct the affine fourth moment from contrasts of sizes 1 and 20. Check
$\nu(b+wd)-(b^3+wd^3)2.945\nu^2/6>\epsilon_1$ and use the cubic lower estimate for sine times the argument, with $\mathbb E|s|\le1$. By weighted Cauchy, using $Y_0=0$,
$$
 a\mathbb E Q+uv\le B_*+\sqrt{v^2-D_*}\sqrt W.
$$
Check $T D_*-(B_*-a\mathbb E Q)^2>0$ at $l,h$. Thus $D_*>0$ and the inequality holds between them by concavity. Hence
$$
 uv\le\sqrt{TD_*}+\sqrt{(v^2-D_*)W}\le v\sqrt{T+W}
$$
as claimed. This proves (1).

For these polynomial tests use the same four independent draws as in [R] with cutoffs $.70$ for the real test and $r$ for the mixed one. Explicitly each power sum of order $i>2$ is the mean of $d^{i-2}$ under weights $d^2$. Symmetrize the products on four draws after rescaling; subtract absolute bounds for longer products. Test degree 22 in each variable with both orthant procedures of [R], 194580 sorted indices per polynomial. For each row, the three margins rounded down in billionths from the marked expansion (real test after subtracting $L$, then the mixed endpoints) are
$$
 (238864,1369961,1644640),\quad(360083,1762595,1339569),\quad
 (241020,811674,1099831).
$$
The independent calculation uses Newton's recursion and the incidence projections. For the nine error bounds use the Taylor polynomials through degree 34 with Bernstein coefficients on 48 equal intervals, and separately through degree 32 with translated coefficients about the centers of 232 equal intervals. Work on the positive half by parity; use the absolute derivative remainder for each sine or cosine.

# Active bounds

Split off $2b$ outside orbitals, leaving $n=41-b$ active pairs. Let $\xi$ be the active sum and put $\Omega=\tfrac12\mathbb E_Z N_{\rm out}$ with the outside particle count operator. We claim
$$
 \|\iota_\xi Z\|^2+t(\Omega-16b/41)\le P \tag{6}
$$
with the following constants in order:
$$
\begin{array}{rrrr}
 b&100t&100P&\text{condition}\\\hline
 6&500&30030&\\
 4&500&33072&\\
 3&60&34332&\Omega\ge .69\\
 3&360&34240&\Omega\le .69
\end{array}
$$
Both last bounds apply at the common endpoint.

Use the outside sector construction of [A, Bounds from the outside particle sectors]. For the short input $B$ and for $Z$ use the lists of norms $a_{uj},z_{uj}$ where $j$ is the outside particle count and $u$ the least active primitive degree in a group. Use groups in the following order, with increasing $0\le j\le2b$ of matching parity within each:

* For $b\ge4$, use primitive degree zero, odd, positive even.
* For $b=3$, use degree zero, degree one, positive even, odd at least three.

Use the following items from [A]:

* Both squared norms sum to one, $\Omega=\sum(j/2)z_{uj}^2=\sum j a_{uj}^2$; bound the odd outside mass in $Z$ by twice that in $B$. Sum over all odd groups. These use norming and the phase of the odd part of the short form.
* Use [A, (8)] with 41 and the bounds in (1). These linear inequalities test the constant and the Euclidean norm of the first coefficients of a polynomial in the outside pair phases.
* Use [A, (9)] on the active paired lines with last half-degree 25. The outside volume bound $B_{\rm out}(i,j,k)$ is exactly the squared bound in [A, Testing norming on a paired active line], extending $b$ to six. In particular the odd cases using two extra orbitals are covered by [C], since the new half-degrees sum to at most seven.

For clarity, when testing one slot let $(a,d,e)$ be the ordered half-degrees, either $(8,8,25)$ or $(25,8,8)$, with outside counts $i+j+k=2b$ respectively. Use $Z$ in the norm arrays, so replace a count $l$ on the long slot by $2b-l$. For each tested component the norm on the left is bounded by a sum of products of the two other sector norms with the coefficients below. This follows by testing against its normalized projection, using $\lambda\ge1$; a zero left side needs no test.

Write $f_N(u,v)=\binom{u+v}u\binom{N-v}u/\binom Nu$. Test active primitive degree zero for even $i$. As in [A] only equal active primitive degrees in the other two slots couple. For each such group use the least degree $l$ in it. Put $r=a-i/2$, $s=d-(j+l)/2$, $t'=e-(k+l)/2$. The coefficient is
$$
 \sqrt{\frac{B_{\rm out}(i,j,k)}{f} f_{n-l}(r,s)
              \binom{n-l}r\bigg/\binom nr}.
$$
This bounds all higher degrees in that group by [A]; we modify two occurrences below.

## A whole primitive-one space

Only for $b=3$ add the tests with odd outside count $i$ in the first slot, on the projection with active primitive degree one. Let $u,v$ now be the **actual** active primitive degrees in the other two slots. Necessarily $|u-v|=1$: multiplying a primitive by a one-form gives a primitive of one degree higher and a single lift of degree one lower, by commuting lowering twice and using the primitive strings.

Set $L=\max(u,v)$ and
$$
 r=a-(i+1)/2,\quad s=d-(j+u)/2,\quad t'=e-(k+v)/2.
$$
For feasible nonnegative integers with $r+s+t'=n-L$ use the bound
$$
 \frac{(n-L)!}{r!s!t'!}
 \sqrt{\frac{\eta B_{\rm out}(i,j,k)}
 {f\binom{n-1}r\binom{n-u}s\binom{n-v}{t'}}}.
$$
Here $\eta=L$ except that $\eta=1$ if $L=2$ and the outside count in the slot of primitive degree two is zero or full.

Indeed collecting the divided powers gives the multinomial coefficient. The primitive of degree $L$ pairs isometrically with the primitive projection of the product of the other two active primitives against $\xi^{(n-L)}$. Here is a justification including possible correlations with the outside space. Expand the product of the one-form and the lower primitive in active determinants. Each coefficient at an $L$-set is a sum of at most $L$ products of outside forms, up to signs; each product norm is bounded by $\sqrt{B_{\rm out}}$ times the two norms. Square by Cauchy and sum over $L$-sets. Each combination of one index and an $(L-1)$-set occurs at most once. Applying the primitive projection and then the norm-one pairing with the third tensor gives the factor $\sqrt L$. In the exception the outside factor of that third tensor has dimension one. The remaining active pairing is a bilinear form given by a unit two-form after isometric complementation on primitives; its norm is at most one by the skew normal form. Expand the first two tensors in singular bases of this bilinear form and apply Cauchy to matching terms, giving the improvement.

For a pair of groups take the maximum separately for $v=u+1$ and $v=u-1$ over feasible degrees, using zero for empty ranges. Add the two bounds. Indeed for fixed difference the indices match one-to-one so Cauchy suffices within the groups.

## The outside two-form squared

Let $x_i=a_{0,2i}$, $y_i=z_{0,2i}$, $w_i=\sqrt{\binom n{8-i}/\binom{41}8}$. In the canonical frame of the projected short outside two-form at $x_1$ let its coefficients be $d_i\ge0$ (new local notation), $r=\sum d_i$, $Y=x_1^2=\sum d_i^2$. The short paired overlap on the common outside phase is a polynomial bounded by $X$ on the disk. The constant has modulus $w_0x_0$ and the linear coefficient modulus $w_1r$. By the derivative inequality at zero,
$$
 r^2\le (X-w_0^2x_0^2/X)^2/w_1^2.
$$
Indeed scale to the unit disk, move the value at zero to zero by a disk automorphism and use Schwarz; a constant polynomial is immediate. Use the chord of the displayed convex quadratic in $x_0^2$ on the current interval.

For $b=3$ alone use also
$$
 w_1r\le X-w_0x_0+\sqrt3 w_2 x_2+w_3 x_3.
$$
Align the first two terms by the common phase, and bound the remaining coefficients by Cauchy over the three whole-pair subsets of size two and the single full subset. To bound $r^2$ take each of the lists
$$
 (730,260,10),\quad(600,380,20),\quad(840,150,10),\quad(900,95,5)
$$
divided by 1000. Apply Cauchy to the sum of the three quantities $X-w_0x_0,\sqrt3 w_2 x_2,w_3 x_3$, bounding its square by the sum of the squares divided by the respective weights. In the first square keep $w_0^2x_0^2$ exact, and replace $x_0$ in the negative term by the lower chord below, rounding $w_0$ down. Divide by $w_1^2$. Call the resulting upper bounds $Q_j$ with the derivative chord last (sole chord at $b\ge4$).

Let $W=Y-(\sum d_i^4)/Y$ if $Y>0$ and $W=0$ otherwise. For all $s\ge0$,
$$
 0\le W\le (1-2s)Y+s^2Q_j .
$$
Indeed Hölder gives $\sum d_i^4\ge Y^3/r^2$ when $Y>0$; complete a square. For $b\ge4$ use $r^2$ itself in place of $Q_j$, retaining the separate constraint from the derivative chord. Use the specified convex combination of the right sides with separate $s_j$ to bound $W$ by $W'$ at $b=3$, and the single right side with parameter $s$ for $W'$ otherwise. The outside two-form squared has squared norm $4\sum_{i<j}d_i^2d_j^2=2YW$. Thus in the test for $y_2$ replace the **whole** summand with $x_1$ twice by
$$
 \tfrac12\sqrt{2 f_n(7,7)/f}\,(hY+W'/h).
$$
In the test for $x_1$ replace the summand with $x_1,y_2$ by
$$
 \tfrac12\sqrt{2 f_n(7,7)/f}\,(k y_2^2+W'/k).
$$
Here $h,k>0$. In the second test take the actual projected $x_1$ direction when nonzero; dividing the square by $x_1$ gives the factor $\sqrt{2W}$. At $x_1=0$ the left side is zero. This proves both replacements by arithmetic-geometric mean. The common square root may be rounded up since the brackets are nonnegative for any feasible input.

## Creation with the same outside form

For $b=4,6$ keep $R=r^2$ as an additional squared variable, $Y\le R\le Q_1$ with $Q_1$ the derivative chord. Write $\Psi=\sum d_i E_i$ on the outside pairs. For $1\le k\le\lfloor(b-1)/2\rfloor$ put $D_k=(k+1)(b-k)/b$ and introduce nonnegative $v_k$ by
$$
 v_k^2=\min\{Y,(Y+kR/[4(k+1)])/D_k\}.
$$
We use just the two upper constraints. On outside forms of degree $2l$, $k=\min(l,b-1-l)\ge1$, creation by $\Psi$ has norm at most $\sqrt{D_k}v_k$. Indeed by transposing the volume pairing it suffices to take $l=k$. The first bound follows from Yang's two-body theorem. For the second use [O, Two lower bounds on occupation]. At each output determinant apply weighted Cauchy with weights $d_i$ over whole pairs. Thus each input determinant is charged
$$
 (\text{sum on whole})(\text{sum on empty})+\text{sum of squares on empty}.
$$
Count singles by halves and let $x,q$ be the occupied weight and occupied sum of squares with this convention. The displayed expression is at most $x(r-x)+Y-q$. As $x^2\le k q$ this is at most $Y+kR/[4(k+1)]$ by completing a square. This argument includes zero coefficients.

In the $y_{l+1}$ test replace $x_1$ by $v_k$ in both ordered products with $x_l$. Do the same in the $x_l$ test in the product with $y_{l+1}$. Here $2\le l\le b-2$; the factors already include $\sqrt{D_k}$ from the outside bound. These replacements concern only the active paired lines.

## A second bound in the four-particle sector

Still take $b=4,6$. By rephasing and choosing the canonical frame as above we may assume the projected short scalar is $x_0\ge0$ and the projected two-form is $\Psi$. Denote the projected outside four-form by $V$, of norm $x_2$, and set
$$
 D=\sqrt{\binom b2},\qquad E=\sum_{i<j}E_i E_j/D,\qquad U=\Psi^2 .
$$
For the short overlap polynomial with variable chosen to multiply the outside degree $2j$ term by $z^j$, the coefficients of degrees zero through two are
$$
 p_0=w_0x_0,\quad p_1=w_1r,\quad p_2=w_2D\langle E,V\rangle .
$$
With $p_0<X$ and $q=X-p_0^2/X$, map the disk to itself by
$(p(z)-p_0)/(X-p_0p(z)/X)$ and divide by $z$. The resulting function is bounded by one, with constant $p_1/q$ and derivative $p_2/q+p_0p_1^2/(Xq^2)$. The disk derivative inequality gives $\operatorname{Re}p_2\le q-p_1^2/(X-p_0)$. If $p_0=X$ the polynomial is constant. Thus for $x_i\in[l_i,h_i]$,
$$
 \operatorname{Re}\langle E,V\rangle\le I=
 \frac{X-w_0^2x_0^2/X-w_1^2R/\max(.025,X-w_0 l_0)}{D w_2}.
$$
Also $\langle E,U\rangle=(R-Y)/D$.

Add a second $y_2$ test. In place of the terms with $x_1$ twice and with $x_0,x_2$ in both orders consider **together** the contribution
$$
 A U + S x_0 V,\quad
 A=\sqrt{f_n(7,7)/f},\quad S=2\sqrt{f_n(8,6)/f}.
$$
Indeed the active normalized powers multiply with the positive binomial factors displayed, and the outside forms have even degrees. Its norm is bounded by
$$
 \|A U-\delta x_0 E\|+x_0\|S V+\delta E\|.
$$
Use parameters $(\delta,\eta,\beta,Y_0,R_0)$ in order
$$
 \begin{array}{c|rrrrr}
  b=6&.125&.4&.9&.35&1.6\\
  b=4&.10&.29&.58&.29&.95
 \end{array}
$$
and put
$$
 L=(l_1^2+h_1^2)Y-l_1^2h_1^2
     -3Y_0^2Y/R_0+(Y_0^3/R_0)(1+R/R_0).
$$
Then $\|U\|^2/2\le Y^2-Y^3/R\le L$. For $R=0$ use zero for the quotient. The first inequality is Hölder as before. The second uses a chord for $Y^2$ and the tangent from below for the convex function $Y^3/R$ at $(Y_0,R_0)$; its Hessian is positive semidefinite on $Y\ge0,R>0$ and the bound extends at the origin. Hence replace these contributions by
$$
\begin{aligned}
 &\frac{A\eta}2+\frac{A L}{\eta}
   -\frac{\delta l_0(R-Y)}{D\eta}
   +\frac{\delta^2 x_0^2}{2A\eta}\\
 &\quad+\frac{S\beta x_0^2}2+\frac{S x_2^2}{2\beta}
   +\frac{\delta I}{\beta}+\frac{\delta^2}{2S\beta}.
\end{aligned}
$$
This is arithmetic-geometric mean on the two shifted norms with parameters $A\eta$ and $S\beta$ respectively. Keep every other term of the $y_2$ test. In particular no additional bound on $y_2$ is assumed.

## Checking (6)

Read **sectors82.jsonl.gz** in table order, records $[b,100t,100P,\text{tree}]$. Use all the short sector norms then all the $Z$ norms. At $b=4,6$ append the $v_k$ in increasing $k$ and finally $r$. Subdivide the components tested on the left, in this same order, $p_0=2(b+1)$ coordinates for $b\ge4$ or $p_0=14$ for $b=3$.
 Start at $[0,1]$ on each. As in [A, Integer trees] use preorder, split records $[i,10^8 q]$ at strict interior points with zero-based indices, left child first, keeping both closed intervals. For any subdivided coordinate $x\in[l,h]$ use the lower chord
$$
 x\ge(x^2+lh)/(l+h)
$$
for its linear terms on the left of the norming and first-coefficient inequalities. Round the roots in the latter down, those in the product bounds up (including each of the two maxima at odd degrees), on grids of step $10^{-18}$ and independently $2^{-61}$. The upper root uses the next grid point even for exact squares. In the derivative chord and the positive square terms use the exact squared binomial factors. For the additional test round upper bounds for the positive terms and lower bounds for quantities subtracted. In $I$ use a lower $w_0$ in the denominator; split signs before rounding reciprocals or use the signed coefficients after expansion. In $AL$ round $A$ up since $L\ge0$ on feasible inputs. Homogenize constants in the product estimates and auxiliary square constraints by the squared norm of the short list.

Longer records are leaves. Read the leading bit $\eta$, followed **only at $b=3$** by five positive integers normalized by their sum as the weights for $W'$, and five positive $10^{10}s_j$. Then in every case take $10^7(s,h,k)$, the first entry a placeholder $10^7$ at $b=3$. The remaining entries are multipliers scaled by $10^{11}$:

* Free: squared norms of short and last lists, each one, then $\sum(j/2)z_{uj}^2-\sum j a_{uj}^2=0$.
* Nonnegative: odd mass (last minus twice short), the norming inequalities in tested order (left minus right), then the first-coefficient bounds on short and last in that order.
* Nonnegative: upper bounds on each subdivided square, then negatives of lower bounds, then the upper and negative lower bounds on $\Omega$ using $[0,b]$ restricted by the stated condition on the row.
* Only at $b=4,6$, nonnegative: the two bounds on $v_k^2$ in the order displayed, in increasing $k$, then $R-Q_1\le0$, $Y-R\le0$, then the additional test (left minus right, same chord on $y_2$).

Take homogeneous quadratic left sides $Q_i$ and right sides $c_i$, moving all other constants to the right. As in [A] with $r=16-(j+u)/2$ the left of (6) is bounded by the quadratic
$$
 G=\sum z_{uj}^2[r(n-u-r+1)+t(j/2-16b/41)].
$$
For prices $\lambda_i$ verify
$$
 \eta(380\|z\|^2-G)+\sum\lambda_i Q_i\succ0,\qquad
 \eta(380-P)+\sum\lambda_i c_i<0.
$$
Thus $\eta=0$ excludes the cell and $\eta=1$ proves (6) there. Every off-diagonal entry is nonpositive. It suffices to check positive definiteness after rounding entries down: replacing any test vector by its absolute values only decreases the quadratic form, and entrywise increase preserves positivity on nonnegative vectors. The first verification rounds down at $2^{-78}$, including the Schur complements, which preserve nonpositive off-diagonals. The replay on a $10^{-22}$ grid finds a positive vector with strictly positive image. This gives strict diagonal dominance after scaling both indices. The final signs in both methods are exact.

# Variance and partial sums

Set $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/41$, $p=6/41$, $\delta=\rho-\mu I$, $\Delta=\operatorname{Tr}\delta^2$, $S'=\operatorname{Tr}(D-pI)^2$. Read down the left then down the right. The columns on either side are $1000\gamma,1000\alpha,h,100x,10000t,100s_0$ (new local parameters).
$$
\begin{array}{rrrrrr|rrrrrr}
\gamma'&\alpha'&h&x'&t'&s'_0&\gamma'&\alpha'&h&x'&t'&s'_0\\\hline
0&1550&0&0&0&0&88&81&1697&160&-33&0\\
0&0&0&0&0&12900&81&75&1700&160&-27&0\\
1550&900&1469&182&550&0&75&69&1702&159&-27&0\\
900&580&1542&176&550&0&69&63&1704&159&-28&0\\
580&488&1588&172&550&0&63&60&1706&159&-30&0\\
488&396&1603&170&550&0&60&55&1708&159&-26&0\\
396&341&1619&169&-22&0&55&50&1710&158&-26&0\\
341&286&1630&168&-31&0&50&45&1712&158&-26&0\\
286&260&1644&167&-36&0&45&41&1714&158&-25&0\\
260&228&1649&166&-36&0&41&40&1716&157&-22&0\\
228&196&1657&165&-36&0&40&36&1716&157&-30&0\\
196&175&1668&164&-36&0&36&32&1719&157&-15&0\\
175&154&1676&164&-33&0&32&28&1721&157&-12&0\\
154&141&1681&163&-32&0&28&24&1723&156&-10&0\\
141&131&1684&163&-34&0&24&19&1726&156&-4&0\\
131&121&1687&162&-29&0&19&14&1729&155&-2&0\\
121&111&1689&162&-33&0&14&9&1732&155&-5&0\\
111&103&1691&161&-32&0&9&2&1737&154&-2&0\\
103&95&1693&161&-33&0&2&0&1745&152&0&0\\
95&88&1695&160&-32&0&-&-&-&-&-&-\\
\end{array}
$$
The first two records use initial caps only for $\Delta\ge1.55$ and $S'\ge129$ respectively. Otherwise take $S'\le129$ and use the 37 closed bands $\alpha\le\Delta\le\gamma$. We prove for each band
$$
 D\preceq dI,\qquad d=(17056-h)/1681. \tag{7}
$$

## Sharing the occupation budget

Follow [A, Partial sums and ordering]. For a unit eigenmode at $y$, in its canonical frame put $g=\sum a_i E_i$ with decreasing nonnegative coefficients. Set $c_i=\sqrt y\,a_i$, $S_j=\sum_{i\le j}c_i$. Thus $S_j^2\le\|\iota_{\sum_{i\le j}E_i} Z\|^2$, by retaining this mode. Put $P_i=p_i-\mu$ for the mean occupation $p_i$ of the two orbitals of pair $i$. Then $\sum P_i=0$ and $\|P\|\le R=\sqrt{\gamma/2}$.

Take the outside count for the last three pairs. When $\Omega\ge .69$ use $k=35$, otherwise use $k=38$. Center the indicator of the first $k$ places to obtain $e$, set $N=k(41-k)/41$ and $\xi=e\cdot P/(R\sqrt N)$. For $k=38$ it suffices to cover $\xi\ge0$ with
$$
 \xi R\sqrt N\ge 16\cdot3/41-.69=1971/4100 .
$$
Let $\xi\in[l,h']\subset[-1,1]$, $a=\max(0,l,-h')$. Orthogonal to the constant and $e$ are two groups of deviations, centered separately inside the first $k$ positions and the remaining ones. Their total squared norm is at most $R^2(1-\xi^2)$. Let $\theta$ be the fraction of this total squared norm in the first group, arbitrary in $[0,1]$ if the total vanishes. On a cell $\theta\in[L,H]$, for $1\le j\le38$ set
$$
 W=j(41-j)/41,\quad B_j=\min(j,k)-kj/41,\quad
 f_j=\begin{cases}H&j\le k,\\ 1-L&j>k.\end{cases}
$$
By projection and Cauchy
$$
 \sum_{i\le j}P_i\le T_j=R\min\left(\sqrt W,\
 \frac{h' B_j}{\sqrt N}+\sqrt{(1-a^2)(W-B_j^2/N) f_j}\right).
$$
Indeed after subtracting the group means of the $j$-indicator its residual lives in just one of the groups.

For $y\ge d'$ with $d'=d$ or $d-.04$ take the least of these bounds for each $S_j$, calling it $U_j$, $U_0=0$:

* At $j\ge36$ use $\sqrt{349.76}$ by monotonicity of the sums and (1) at $j=41$. At $j=35,37,38$ use also $\sqrt{P+tT_j}$ from the appropriate row of (6), since $\Omega=16b/41-\sum_{i\le j}P_i$ at $b=41-j$.
* For $j\le35$ put $z=\mu+T_j/j$, $\tau=24/26$, $c_*=25/104$. Use
$$
 S_j\le j\sqrt{d' F_{d'}(z)},\quad
 F_y(z)=\frac{(z+\tau y)z(1-z)}
 {y^2[\tau+(1-\tau)z]-(2y-1)z^2}
$$
when $z\le13/25$, and $S_j\le j\sqrt{c_*d'/(d'-1)}$ otherwise. This is [D, Theorem 1 and (2)] as applied in [A], with restoring count 26. Check the majorizing tangent of positive slope and intercept, or independently concavity on $[0,1]$ and positive derivative at $13/25$.
* For $6\le b=41-j\le11$ also use the lines of [A] through adjacent even outside counts:
$$
 S_j^2\le(16-i)(j-15+i)+s(32b/41-2i-2T_j),\quad
 s=(30-j-2i)/2,\quad 0\le i<b .
$$
The slope is nonpositive (zero for $j=30,i=0$), and the replay verifies domination over all counts and primitive degrees.

Round roots outward with the upper step $10^{-12}$ and independently $2^{-46}$ as in [A]. In the first calculation use $R/\sqrt N$ as one root, rounding down if multiplied by a negative sign for an upper bound. Include $j^2$ under the root in the single-mode estimate. In the replay compute $T_j/j$ directly with $(h')^2$ under the root and restore the sign; put $j$ outside for the single-mode estimate.

## Ordering and the shift

Take the sorting constraint at **35 in both cases**. For $z=c_{36}\in[0,U_{35}/35]$ use
$$
 S_j\le\min(U_j,U_{35}+(j-35)z).
$$
Take the decreasing slopes $v$ of a concave majorant by adjacent pooling at all knots and both endpoints as in [A]. On a knot interval some convex combination $\mathbb E v$ of the endpoint slopes weakly majorizes $c$ by interpolation. The replay covers the range of $z$ by bisection on demand, using the left endpoint before 35, the right after 35, and maximum forward secants with ties to the furthest endpoint. Either way
$$
 y=\|c\|^2\le c\cdot\mathbb E v,\qquad
 y\le\mathbb E[\|v\|^2-\|v-c\|^2].
$$
Check $\|v\|^2<d$ at $d'=d$ for all profiles. Thus $y\ge d$ is impossible, proving (7).

For $t\ne.055$ take $d'=d-.04$, $T=.0004-t$, $\beta=.124$, $J=\Gamma(\delta)/2$ acting on two-forms. We prove
$$
 \langle g,Jg\rangle\ge T-.9(d-y)\qquad(d'\le y\le d). \tag{8}
$$
For $q=v^2$ entrywise, $b=e\cdot q\ge0$ and scalar mean $\bar q$,
$$
 P\cdot q\ge L(v)=R\left[\frac{lb}{\sqrt N}-
 \sqrt{(1-a^2)(\|q-\bar q\mathbf 1\|^2-b^2/N)}\right].
$$
Use the whole residual norm in this lower bound. Check $\max q_i\le .28$ and
$$
 \|v\|^2+.28\beta^2R^2-\beta L(v)<d-\beta d T .
$$
As in [A], $c_i^2\le c_*d'/(d'-1)<.28$ bounds the error in replacing $v^2$ by $c^2$ by $2\sqrt{.28}R\|v-c\|$. Complete the square with the deficit in the last majorization inequality to get $y-\beta P\cdot c^2<d-\beta d T$. Use $\langle g,Jg\rangle=P\cdot c^2/y$ and $1/\beta-T\le .9d'$ to obtain (8).

All $(\xi,\theta)$ cells are closed. For the first check start with intervals of width $1/8$ in $\xi$ and $[0,1]$ in $\theta$. If necessary bisect in $\xi$ at depths zero, one, odd depths or when the $\theta$ width is below $1/32$, provided the $\xi$ width exceeds $1/1000$; otherwise bisect in $\theta$. Restart at depth zero for each initial rectangle and each of the two comparisons. For the replay use width $1/10$ instead. On a failed profile with sorting interval below $2^{-15}$ restart the sorting check on each half of the parameter cell, splitting $\xi$ at depths zero, one and odd depths, $\theta$ otherwise. For $k=38$ skip cells where even the upper endpoint times $R\sqrt N$ is below $1971/4100$.

In the direct check 26634 unshifted profiles give minimum clearance rounded down in billionths 27415. In 24682 shifted tests the corresponding minimum after dividing by $\beta d$ is 2194. The replay uses 3028 and 4028 sorting cells respectively.

# Two-mode and final comparisons

Use [A, A common matrix in the particle and hole tests], including its proof of the joint inequality before the interval comparisons. The calculation there through (14) uses 16 particles in pair units and $m-16$ in the hole test, with $m=41$ here. For clarity, the **hole count in pair units is 25**, the restoring count is 26, and the centering in the common matrix is $s/41$. The same choices of weights $1,v=3/4$ work. For the top two eigenvalues $y\ge u$ counting multiplicities, this gives
$$
 u\le x+\tfrac85(d-y). \tag{9}
$$
Indeed put
$$
\begin{aligned}
 b&=1-2\mu,\quad s=1+v,\quad T=y+vu,\quad U=T+bs,\\
 c(T)&=(3U/25+T/16)/2-s/41,\quad h_0=(4\mu-1)/2,\\
 A&=c_* /(y-1),\quad C=c_* /(u-1),\\
 M(i,j)&=2[(i^2+2ij)A+j^2 C-(i+j)^2/41].
\end{aligned}
$$
On the triangle $x+8(d-y)/5\le u\le y\le d$, [A, (14)] requires, with $i=c(T)-h_0$, $j=v[c(T)-vh_0]$,
$$
 T^2/16+U^2/25\le y+v^2u+(1+v^2)\mu b+
 s(2T+bs)/41+M(1,v)/8+\sqrt{\gamma M(i,j)}.
$$
Check $c(T)>h_0>0$ and $C\ge A\ge1/41$ on this region and exclude the inequality by the cropped rectangles and independently the boundary and slope calculation of [A]. The upper slope for increasing $u$ from the lower boundary is $v^2+2v s/41+[c(v)-c(0)]\sqrt{\gamma M(1,v)}$, checked below $2v(T/16+U/25)$. On the lower boundary $u=x+8(d-y)/5$, $T,U$ decrease with $y$ while $y+v^2u$ increases. Use the upper endpoint in $y$ for the latter. The triangle starts at $y=(5x+8d)/13$. Using [A]'s respective grids and subdivision choices gives 3994 nonempty accepted rectangles and independently 205 boundary segments.

Take $a=0,.9$, $P=D-pI-aJ$ and $M=(d-p+at)^2$. As in [A, Shifted traces],
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x). \tag{10}
$$
Here $\operatorname{Tr}J^2=40\Delta/2$, $\operatorname{Tr}DJ=31\Delta/2$, so $\operatorname{Tr}P^2\le S'\le129$. For $y>x$ we need $\|Pg\|^2\le M$ on a unit top mode. Use the same second moment bound and endpoint tests as in [A]. On an interval with lower endpoint $l$, check
$$
 (y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(l-1)]\le M.
$$
Use restoration $r(y)=y/26-\mu$ from $x$ to $d$ if $t=.055$, to $d-.04$ otherwise, splitting at 4. The quadratics are convex there. For $t\ne.055$ use (8) on the remaining interval with $r(y)=.0004-t-.9(d-y)$. At $a=.9$ check the positive derivative at $d$ for the concave quadratic. The replay isolates the required lower bound on $r(y)$.

Now $129>M>8\cdot129/13$. With $s=(u-x)_+$ and $y>x$, the trace is at most $(y-x-s)M+129s$, hence at most $M(d-x)$ by (9). This proves (10), also immediate when $y\le x$.

## Integer contradiction

Use **middle82.jsonl.gz** in variance table order. Read
$$
 [1000\gamma,1000\alpha,h,100x,10000t,100s_0,V',W',D',J',Y'] .
$$
The comparison is [A, The final comparison] using the earlier results cited there as lemmas. Set $V'=[460,1000,216,1000]$ for the two fractions in (1). Verify the six initial caps $W'$ by [S, (4)] with those fractions (first the three creation caps, then the three removal caps). When $h>0$ replace the third cap by $d$.

Specifically use [J, Integer comparison and controls] at $r=8$ with both short donors. Use the five norming equations, $F-f$, the constant 1, the vanishing row $\operatorname{Tr}(R_{16}(A_0)R_{16}(A_1))-1$ from repeated unit inputs, mixed weights and projections, two- and three-pair moves, self weights on $A_0,A_1,Z$, square projections, mixed matrices, removal matrices and the three cubic groups in that order. Use all one-pair sandwiches from either short input into each other slot. Append (10) as right minus left at both shifts in each band. Append $S'-s_0$ when $s_0>0$, then $\Delta-\alpha$ when $\alpha>0$, using the same identities as [A] to express them in the generators.

Multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'>0$. The first five multipliers are free; read the rest as lower triangles by rows with reflection for trace pairing. Both computations verify 32482 multipliers, 8965 positive definite blocks, 15283 positive pivots and 4524 exact cancellations including constants. Thus a positive contribution from 1 plus nonnegative terms vanishes. This rules out a nonpaired maximizing $Z$. The paired trial and unitary invariance give the theorem.

# Reproduction

Keep the earlier programs for imports, use Python 3.10+ with assertions enabled, and leave both data files compressed. The optional gmpy2 library speeds up rational arithmetic.

~~~sh
python3 -B verifymiddle82.py
python3 -B replaymiddle82.py
python3 -B checkmiddle82.py
python3 -B checksectors82.py
python3 -B checkprimitive82.py
python3 -B checkmixed82.py
~~~

The first two programs verify the proof inequalities using exact arithmetic. The four trees have 6000 leaves including 2279 exclusions. Additional checks compare 370 sector coefficients, 106 paired splitting probabilities and 270 projected quantities from the mixed tests. They reject 104 tree changes, 27 phase changes, 156 coverage changes and 78 multiplier changes. They check the ordinary paired rows, determinant moves, caps at 95-digit precision, shifts, square trace and purity bounds. Smaller exterior-algebra examples check 184 primitive bracket signs, 54 lowering identities, 201 lifts, 476 tangent-square coefficients, 441 outside squares and 120 outside products. These examples are controls, not steps inferring the theorem. Numerical optimization was used to choose parameters and find candidate multipliers.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8 and the discussion following it.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), including the lemmas cited there:

* [A] [The middle split in 86 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/active86.pdf).
* [R] [Every even cut from 88 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/tilted88.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/joint90.pdf).
* [K] [The degree-11 polynomial and primitive levels](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/kernel32.pdf).
* [S] [Caps at order two and shared third moments](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/six231.pdf).
* [C] [All even cuts through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/complete30.pdf).
* [U] [All unequal even splits of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/joint68.pdf).
* [D] [The single-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/sharp14.pdf).

* [M] [The middle split in 84 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/middle84.pdf).
* [O] [Orbital residuals and two occupation bounds](https://github.com/DelicateNorman/pc-90157/blob/1ad2fb048edcf0ba4e68416bf0fb1a9f7a5ef8aa/orbital32.pdf).
