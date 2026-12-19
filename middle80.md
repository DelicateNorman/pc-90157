---
title: "A signed tangent comparison and Yang pairing in 80 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Statement

In $\mathbb C^{2m}$ give the increasing determinants norm one, use ordinary exterior multiplication and take the inner product linear in its second argument. For a unit complex $32$-form $Z$ put $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=j$, $|J|=32-j$, and $R_j(Z)=Z[j]Z[j]^*$. Then $\operatorname{Tr}R_j(Z)=\binom{32}j$.

**Theorem.** In $2m=80$ orbitals, with no restriction on competing states,
$$
 \lambda_{\max}(R_{16}(Z))\le f
 =\binom{16}8\binom{32}8\bigg/\binom{40}8
 =\frac{21036600}{11951}
$$
at trace $601080390$. The equality cases are precisely the normalized powers of the pairing form $\omega=\sum_{i=1}^{40} e_{2i-1}e_{2i}$ of exponent sixteen, up to phase and orbital unitaries.

**Corollary.** For $m\ge40$ and $1\le r\le15$ the sharp bound on $R_{2r}$ is $\binom{16}r\binom{m-16+r}r/\binom mr$ with the corresponding equality statement. Use [B,U] for the other dimensions and cuts. At 32 particles the remaining cases in this series are 16/16 in even dimensions 56 through 78. The general conjecture [Q] remains open. Compare [F] for asymptotic results.

The main change from [B] is to keep the sign of a cross term in a pair of norming tests. On one primitive level the map is $\mathrm i$ times a real self-adjoint operator. The two contributions with this map occur with opposite signs. This allows us to go all the way to the scalar obstruction of the second level in these tests. There is no need for an a priori upper bound on the first level to control the last paired overlap.

The proof uses the earlier papers linked below as lemmas; we give the dimension-specific calculations and all parameter changes. Terminating decimals in bounds stand for rational numbers.

# The maximizing triple

From now on $m=40$. Assume a nonpaired $Z$ maximizes the left side. Use the reduction in [A,B] with half-degrees $(8,8,24)$. In the exterior volume bracket maximize $F=|[A_0 A_1 A_2]|^2$ over unit inputs, taking $A_2=*Z$ with signed conjugate complement. By symmetric bilinear polarization with $Z$ fixed take $A_0=A_1=B_0$. This preserves optimality under independent variation of all slots. Choose phases so
$$
 B_0^2=\lambda\sqrt f\, Z,\qquad \lambda=\sqrt{F/f}\ge1 .
$$
The lower bound follows by splitting a paired 16-subset into two groups of eight. In particular each slot is norming and $R_1(Z)=2R_1(B_0)$ [S]. Moves of one, two and three pairs between the short slots give known unequal cuts at sum 16 [U]. Those into the long slot have smaller short sum [C]. These comparisons do not assume the desired bound.

Write $E_i=e_{2i-1}e_{2i}$, $P_j$ for the unit paired power of half-degree $j$, and $\iota$ for adjoint multiplication. We will obtain, in every pairing frame,
$$
 |\langle P_8,B_0\rangle|\le X=.452,\qquad
 |\langle P_{16},Z\rangle|\le K=.2141,\qquad
 \|\iota_\omega Z\|^2\le334.96. \tag{1}
$$

# The signed comparison

Use [M, Paired coefficients] and its pairing real structure. For $1\le i\le8$ put
$$
 p_i=\binom8i/\binom{32}i,\quad c_i^2=p_i\binom{24}i/\binom{16}i,\quad
 p=p_1=1/4,\quad k_0=\frac{p_2+c_2^2}{1-c_2^2}=\frac{231}{1079}<K .
$$
Take $c_i>0$. Let $y$ be the largest absolute paired coefficient of $Z$, hence $y<1$. Suppose $y>k_0$. In a frame attaining it make the constant of $Z$ equal to $y$, keeping the square relation above. Write the constant of $B_0$ as $x+\mathrm i v$, $x\ge0$. The imaginary first level of $Z$ vanishes by stationarity on the paired orbit.

Let $z$ be the nonconstant part of $Z$ in the real Hilbert space, grouped as first level, real second, imaginary second and tail from level three on. For the short form let $h$ have groups imaginary constant, real first level, real second, imaginary second and tail. These are actual vectors, not lists of norms. The remaining imaginary first level of $B_0$ is $bT$ with $b\ge0$ and $T$ the imaginary lift of a pairing-real unit primitive two-form, arbitrary if $b=0$. Thus $\|h\|^2+x^2+b^2=1$, $\|z\|^2=1-y^2$.

With scalar blocks let
$$
 D_y=\operatorname{diag}(y+1,y+p,y-p_2,y+p_2,y-p_3).
$$
As in [M, (3)] the real paired coefficient of the square gives
$$
 \langle h,D_y h\rangle_{\mathbb R}\le (1-y)x^2+(p-y)b^2. \tag{2}
$$
Indeed on short level $i$ the real part of the quadratic coefficient after division by $\sqrt f$ is $(-1)^ip_i$ times the difference of real and imaginary squared norms. Use $p_i\le p_3$ on the tail and $\lambda y\ge y$.

Consider the short norming equation
$$
 \lambda\operatorname{Re}\langle W,B_0\rangle
 =\operatorname{Re}\langle WB_0,Z\rangle/\sqrt f .
$$
For $W=P_8,T$ respectively, let $E z,F_1 z$ be the real Riesz representatives on the $h$ groups of the terms pairing with $z$. These terms have no additional contribution from the constant of $Z$: for $P_8$ the imaginary constant of $h$ gives zero real part, and for $T$ the real first level gives zero real part too. Therefore
$$
 (1-y)x\le\langle h,Ez\rangle_{\mathbb R},\qquad
 (1-\kappa y)b\le\langle h,F_1 z\rangle_{\mathbb R},
 \qquad\kappa=\frac{40\cdot39}{30\cdot32}=\frac{13}8. \tag{3}
$$
Here $P_8T$ pairs to zero with $Z$ in the real inner product, and $\operatorname{Re}\langle T^2,Z\rangle/\sqrt f\le\kappa y$ by the reflection estimate in [A,M]. In fact in diagonal coordinates $d_i$ of the real primitive, the slice function of $T^2/\sqrt f$ is $\kappa(\sum_{i\in I}d_i^2-(\sum_{i\in I}d_i)^2)$. The second square has nonnegative pairing by the phase second derivative at the maximum. Each indicator in the first term has pairing at most $y$ by a single sign flip.

## An opposite sign on level two

The following matrices bound the block norms of $E,F_1$ respectively:
$$
 E_*=\begin{pmatrix}0&0&0&0\\ c_1&0&0&0\\0&c_2&0&0\\0&0&c_2&0\\0&0&0&c_3\end{pmatrix},
 \qquad
 F_*=\begin{pmatrix}
 c_1&0&0&0\\0&0&.558&0\\0&0&.545&.425\\
 .215&.545&0&.425\\0&.152&.152&.552
 \end{pmatrix}.
$$
Use [M, Product of a tangent and a primitive lift] with dimension in pairs 40. Explicitly, for input level $i$ set $M_i=40-2i$ and
$$
 a_i=\binom{15-i}7\bigg/\sqrt{f\binom{38}7\binom{M_i}{8-i}}.
$$
In rows $i+1,i,i-1$ take respectively $a_i$ times
$$
 \begin{aligned}
 &\sqrt{\binom{M_i-2}{15-i}\frac{(i+1)(40-i)}{40}},\\
 &(16-i)\sqrt{\binom{M_i}{16-i}}\ \frac{2}{M_i}\sqrt{\frac{i(40-i)}{40}},\\
 &\binom{17-i}{2}\sqrt{\binom{M_i+2}{17-i}}\ \frac{2\sqrt{i(41-i)/40}}{(M_i+1)(M_i+2)} .
 \end{aligned}
$$
Indeed the same commutator calculation there uses the primitive projection for the first term, the centered one-body action for the second and the two-body removal bound for the last. All $c_i$ for $i\ge3$ are at most $c_3$. Verify the five entries at $(2,1),(1,2),(2,2),(3,2),(2,3)$ against $.558,.215,.545,.425,.152$, and the block with both indices at least three against $.552$ in operator norm. The first calculation rounds roots to the next grid point at step $10^{-10}$ and compares the column Gram by elimination. The replay uses ordinary powers with squared metric $r!M_i!/(M_i-r)!$ for $r$ raises. It rounds upward at step $2^{-56}$ and tests the tail Gram on a positive vector with all component ratios below $.552^2$. This suffices by diagonal similarity.

Within level two identify each lift with its primitive four-form. The multiplication matrix by the tangent from the short to the last level two after division by $\sqrt f$ is $\mathrm i L$ where $L$ is **real self-adjoint**. Indeed, writing $\Psi=\sum d_i E_i$ for the diagonal primitive in $T$, let $D$ repeat $d_i$ on the two orbitals of pair $i$. Lowering the product $\Psi\Phi$ once gives $-\Gamma(D)\Phi$ on primitive $\Phi$, where $\Gamma$ denotes summed one-body action. The middle coefficient is consequently a real multiple of the compression of $-\Gamma(D)$ to primitive four-forms, by the product formula just used. It preserves pairing reality and is self-adjoint.

Write the last second level as $R+\mathrm i I$. In the two short second-level groups $Ez$ has entries $c_2 R,c_2 I$ from this level. The corresponding entries of $F_1 z$ from this level are $L I,-L R$, since the real inner product with $\mathrm i L$ on the imaginary short input has the opposite sign. Therefore with row weights $w_3,w_4$ their cross contribution is
$$
 c_2(w_3-w_4)\langle R,L I\rangle_{\mathbb R}. \tag{4}
$$
We take the absolute value only after combining them.

## Matrix at the endpoint

For $y\le p$ set $q_y=\sqrt{(1-y)(p-y)}/(1-\kappa y)$ and $W_y=(1+y)D_y^{-1}$. Denote the five scalar entries of $W_y$ by $w_i$ in order, starting at one. The columns
$$
 W_y^{1/2}E z_*,\qquad q_y W_y^{1/2} F_1 z_*,
 \qquad z_*=z/\sqrt{1-y^2}
$$
must form a matrix of norm at least one. Indeed its transpose on $D_y^{1/2}h$ gives real entries at least $\sqrt{1-y}\,x,\sqrt{p-y}\,b$ by (3). Now use (2). Also $h\ne0$: otherwise (3) forces $x=b=0$.

All entries of $W_y$ are nonincreasing, and $w_3-w_4=2p_2(1+y)/(y^2-p_2^2)$ is positive and decreasing. Also $q_y$ decreases on $[k_0,p]$ by differentiating the square (use $2\kappa p<1$). Form the following four-dimensional matrices at $y=k_0$:
$$
 A=I-E_*^t W_y E_*,\quad B=I-q_y^2 F_*^t W_y F_*,\quad
 H=q_y E_*^t W_y F_*.
$$
Set $C=H+H^t$, but replace $C_{23}=C_{32}$ by $H_{23}-H_{32}$, which is nonnegative by (4). This replacement concerns only the cross term. Let $l$ be the four-vector of group norms of $z_*$. For any real coefficients of absolute values $\alpha,\beta$, the sum of their squares minus the squared norm of the corresponding column combination is at least
$$
 l^t(\alpha^2 A-\alpha\beta C+\beta^2 B)l . \tag{5}
$$
Indeed expand the squared norm. Bound individual block pairings by products of norms, using (4) for the combined cross term and $\|L\|\le.545$. Then freeze all weights and $q$ as above. The diagonal of $A$ uses the exact $c_i^2$; its second entry is zero and its others positive.

For $\beta>0$ check positive definiteness in (5), setting $(\alpha,\beta)=(1-t,t)$ with $0<t\le1$. Round $q,c_i$ in $B,C$ upward as for the transitions. In the difference use the *same* rounded factors times $w_3-w_4$. These roundings only decrease the tested bound on nonnegative vectors.

* In the first check take leading minors of $A-sC+s^2B$ for $s=t/(1-t)$. For order $i$ a power coefficient at degree $j$ divided by $\binom{2i}j$ gives the Bernstein coefficient after multiplying by $(1-t)^{2i}$. Check that all are nonnegative with a positive final coefficient, after one midpoint subdivision for orders three and four. This proves strict positivity on $(0,1]$, including $B$ at one.
* The replay uses the order first, imaginary second, tail, real second. Scale the last coordinate in this order by $1/t$ on both sides of the matrix. This leaves a polynomial of degree at most two since the corresponding diagonal entries in $A,C$ vanish and $A$ is diagonal. Check positive definiteness of all three Bernstein coefficient matrices on each of three subintervals obtained by midpoint bisection. Here the five single transition bounds use the individually rounded roots instead of the three-decimal bounds.

For $\beta=0$ the first column alone has norm strictly below one: all four entries of $I-E_*^tW_y E_*$ are strictly positive on the diagonal for $y>k_0$. Thus the required norm is impossible by compactness. If $p<y<1$ this last first-column argument still works on its own, since (2) then has a negative coefficient on $b^2$ and forces $h\ne0$ in conjunction with (3)'s first inequality. This proves $y\le k_0$.

# Other paired bounds

Use [B, The gain from two opposite phase tests], with the following changes. We detail the scalar tests to make explicit which constants are needed. On uniform 16-subsets of 40, $s=\sum_{i\in I} d_i$ with $\sum d_i=0$, $\sum d_i^2=1$, $\nu=16/65$, $S=s/\sqrt\nu$. Thus $|s|\le\sqrt{16\cdot24/40}<3.1$. The fourth moment of $S$ is less than $2.945$ by the negative slope test in [K], also checked using contrasts of sizes one and twenty.

For either real component $T$ of any rephasing of $Z$ use
$$
 \|T_1\|^2\le V+.13\|T_0\|^2+.064\|T_2\|^2+1.072\|T_3\|^2,\qquad
 V=(K+.000075)^2/.3159 ,
$$
grouping all levels from three on in the last term. Use the one-component test of [R] with the initial polynomial in **phasecoeff80.py** approximating $\sin(1.64s)$, error $.000075$, cutoff $.70$ and lower bound $.3159$. The inequality in the large-coordinate test is $4\nu(.70)^2>.3159(2-32/40)^2$. The small-coordinate test uses the four-draw method below.

## The short slot

The initial short bound is $X_0=3/5$ by [K, (2)], since $1-2p\ge p$ and $1-2p\ge p_i+2c_i^2$ for $2\le i\le8$. Use the short maximizing comparison of [A, Two uses of the same comparison]. Put $D=.53$ and
$$
\begin{aligned}
 B_1&=c_1^2/(D+p),\qquad B_i=c_i^2/(D-p_i)\quad (i\ge2),\\
 \theta&=\min\{(B_1-B_2)/1.064,(B_1-\max_{i\ge3}B_i)/2.072\},\\
 M(y)&=(B_1-\theta)(1-y^2)+\theta(V+.13y^2).
\end{aligned}
$$
Here $y$ now denotes the real part of the last paired coefficient, in a frame attaining the maximum short coefficient $x$ made real nonnegative. We have $0<\theta<B_1$, $KB_1<2X^2$ and $V+1.13K^2<1$. Hence for $x\ge X$ the comparison requires
$$
 [D+(1-D)x^2-y]M(y)-x^2(1-y)^2\ge0 .
$$
Indeed the real norming test of [A] charges only the imaginary bracket component at level one, corresponding to a real component of $Z$ with constant of magnitude $|y|$. The preceding component inequality gives the displayed price $M$. The choice of the positive multiplier in [A] is allowed even for $y<0$ since $M(y)<B_1$. Check strict negativity at $x=X,X_0$ throughout $[-K,K]$ by cubic Bernstein coefficients on 64 equal intervals, and separately by endpoint extrema on 4096 equal intervals. This suffices by affinity in $x^2$ and proves the first inequality of (1).

## Mixed tests

Write $Z=X'+\mathrm iY$ with constant $a\ge0$ after rephasing in an arbitrary frame. Put
$$
 g_i=\frac{360-(16-i)(25-i)}{40},\qquad
 G=\sum_{i\ge2}g_i\|Z_i\|^2 .
$$
The gain is $360+40(a^2-G)$. Thus we need $G\ge a^2+313/500$. For $a\le.05$ this follows from $1\le1.13 a^2+2V+1.12G$ by adding both component inequalities ($g_2=38/40$, $g_3=74/40$).

For larger $a$ take the applicable row of **phasecoeff80.py**, in order
$$
 (l,h,r,C,A,t,b,d,w,e,j,g,L,\epsilon_0,\epsilon_1,\epsilon_2)
$$
with the first two divided by $10000$, the next ten by $1000$, $L$ by $10^4$, errors by $10^6$. The intervals $[l,h]$ have endpoints $.05,.09,.13,.2141$. Here $j$ is a price. Use $H=38C/40-1$ and $J=74C/40-1$. On the same subset interval $|s|\le3.1$ as before, the three polynomials $R,P,Q$ in the corresponding list (coefficients in increasing order, divided by $10^{15}$) approximate respectively
$$
 \sin(ts),\qquad \sin(bs)+w\sin(ds),\qquad \cos(bs)-w\cos(ds)
$$
within the specified errors. Write $\mathbb E$ for slice expectation and $N_i(P)=\|\Pi_iP\|^2$ for squared slice projection norms as in [R].

In the diagonal direction of the real first level use [R, One real component] with $R$, cutoff $.70$ and
$$
 (\mathbb E[SR])^2-\frac{N_0(R)}A
 -(1+g)\left(\frac{N_2(R)}{H-e}+\frac{N_3(R)}{J-j}\right)>L .
$$
For larger coordinates use $4\nu(.70)^2>L(6/5)^2$ as before. Thus with $V_x=(K+\epsilon_0)^2/L$,
$$
 (1+g)\|X'_1\|^2\le (1+g)(V_x+A a^2)
      +(H-e)\|X'_2\|^2+(J-j)\|X'_3\|^2 .
$$

Now diagonalize the imaginary first level instead, giving $Y_1=u S$ with $u=\|Y_1\|$ (any such $S$ if zero). These changes of coordinates preserve all the norms above. Set
$$
\begin{aligned}
 T&=1-a^2-(1+g)(V_x+A a^2)-C(a^2+313/500),\\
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
 (382801,1090162,1032455),\quad(298604,2191349,1385478),\quad
 (331245,760516,1105019).
$$
The independent calculation uses Newton's recursion and the incidence projections. The initial sine test uses the same scaling of polynomial coefficients and gives margin 325445 in billionths. For all ten error bounds use the Taylor polynomials through degree 34 with Bernstein coefficients on 48 equal intervals, and separately through degree 32 with translated coefficients about the centers of 232 equal intervals. Work on the positive half by parity; use the absolute derivative remainder for each sine or cosine.

# Active pairings

Write $n=40-b$ for the number of active pairs, $\xi$ for their sum and $\Omega$ for half the expected number of outside particles in $Z$. We use the active estimates and **sector certificate method** of [B], now proving
$$
 \|\iota_\xi Z\|^2+t(\Omega-16b/40)\le P \tag{6}
$$
with the following four rows in order:
$$
\begin{array}{rrrr}
 b&100t&100P&\text{condition}\\\hline
 6&500&28658&\\
 4&500&31612&\\
 3&60&32917&\Omega\ge .70\\
 3&360&32810&\Omega\le .70
\end{array}
$$
We specify the substitutions and checks. The constants in (1) are used here; no 16/16 bound at 80 orbitals is used for the sector method. Recall $f_N(r,s)=\binom{r+s}r\binom{N-s}r/\binom Nr$. Use the ordered half-degrees $(8,8,24)$ or $(24,8,8)$ as appropriate, always reversing the outside count on the third input of the original triple to report it on $Z$.

* Use exactly the groups, norming equations on paired active lines, odd mass inequality, mean identity, and first two weighted coefficients in [B, Active bounds], replacing 41 by 40 and the long half-degree by 24. Thus use lists $a_{uj},z_{uj}$ for the two forms $B_0,Z$, where $j$ counts outside particles and $u$ is the least active primitive degree of the group. The grouping is $0$, odd, positive even for $b=6,4$ and $0,1$, positive even, odd at least three for $b=3$. The exterior factors depend only on the outside dimension and counts, so the list verified in [A,M] applies. In particular the additional orbitals in the odd estimates require only the smaller-particle cases [C].
* At $b=3$ also use the tests on the full primitive-one spaces as in [M,B]. The coefficients are obtained by collecting raised powers with active string lengths $n-u$ as there. In the two adjacent primitive degrees take the maximum for each difference separately and add. Keep the factor one instead of two at larger primitive degree two with outside count zero or full. The replay enumerates all feasible degrees also for paired-line tests.
* Let $x_i=a_{0,2i}$ and $y_i=z_{0,2i}$. Use [B, The outside two-form squared] at all $b$ with weights $\sqrt{\binom n{8-i}/\binom{40}8}$ for the short slot. In the two replacements for the terms involving $x_1$ twice the common square root is $\sqrt{2 f_n(7,7)/f}$. At $b=3$ the four lists of Cauchy weights in [B] and the derivative chord all apply. At $b=4,6$ keep the squared sum of the canonical coefficients as a variable between $x_1^2$ and the derivative chord.
* At $b=4,6$ also use [B, Creation with the same outside form] and the second $y_2$ test of [B, A second bound in the four-particle sector]. Use the parameters
$$
\begin{array}{c|rrrrr}
 b & \delta & \eta & \beta & Y_0 & R_0\\\hline
 6 & .242 & .370 & .960 & .355 & 1.500\\
 4 & .100 & .290 & .580 & .290 & .950
\end{array}
$$
In particular the shifts are opposite multiples of the same unit uniform outside four-form $E$. For projected outside two- and four-forms $\Psi,V$ of the short input, the joint term is
$$
 A\Psi^2+S x_0V,\qquad A=\sqrt{f_n(7,7)/f},\quad S=2\sqrt{f_n(8,6)/f}.
$$
Both constants follow from multiplication of normalized active powers. In its norm estimate subtract $\delta x_0 E$ from the first term and add it to the second. Use the upper bound on $\operatorname{Re}\langle E,V\rangle$ from the second disk coefficient with the same denominator floor $.025$. This uses the disk estimate for the **short** slot, valid by (1). Thus all the shifts, the norm bound for each shifted term and the convex tangent for the two-form square are justified exactly as in [B], even for a zero two-form.

Read **sectors80.jsonl.gz** as $[b,100t,100P,\text{tree}]$ in table order. Use [B, Checking (6)] with the same grids and multiplier order, $m=40$, and the parameters above. Explicitly, for $r=16-(j+u)/2$ take
$$
 G=\sum_{u,j} z_{uj}^2[r(n-u-r+1)+t(j/2-16b/40)].
$$
This bounds the left of (6) by the active string gains. In the preorder tree use the closed children with split coordinates scaled by $10^8$. For a leaf with bit $\sigma$, first read the extra mixing parameters at $b=3$ only, then the three scaled parameters for the square terms, and the usual $10^{11}$-scaled prices on the quadratic constraints $Q_i\le c_i$ (or equalities). Verify
$$
 \sigma(380\|z\|^2-G)+\sum_i\lambda_i Q_i\succ0,\qquad
 \sigma(380-P)+\sum_i\lambda_i c_i<0
$$
with the three equality multipliers free and the rest nonnegative. Use downward rounding for elimination and separately a strict positive-vector test on the lower-rounded matrix as in [B]. Thus a zero bit excludes the cell and a one proves (6). The four trees have 4597 leaves, including 2057 exclusions.

# Variance and partial sums

Set $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/40$, $p=2/13$, $\delta=\rho-\mu I$, $\Delta=\operatorname{Tr}\delta^2$, $S'=\operatorname{Tr}(D-pI)^2$. Read down the left then down the right. The columns on either side are $1000\gamma,1000\alpha,h,100x,10000t,100s_0$ (new local parameters).
$$
\begin{array}{rrrrrr|rrrrrr}
\gamma'&\alpha'&h&x'&t'&s'_0&\gamma'&\alpha'&h&x'&t'&s'_0\\\hline
0&1600&0&0&0&0&71&65&1627&160&-14&0\\
0&0&0&0&0&12600&65&60&1629&160&-11&0\\
1600&950&1400&183&550&0&60&55&1630&159&-13&0\\
950&630&1469&177&550&0&55&50&1632&159&-10&0\\
630&455&1512&173&550&0&50&45&1634&159&-6&0\\
455&363&1539&171&-33&0&45&41&1636&158&-5&0\\
363&308&1555&169&-38&0&41&39&1637&158&-9&0\\
308&269&1566&168&-38&0&39&35&1638&158&-8&0\\
269&230&1576&167&-38&0&35&33&1639&158&-13&0\\
230&198&1584&166&-38&0&33&31&1640&157&-12&0\\
198&177&1594&165&-38&0&31&29&1641&157&-12&0\\
177&156&1599&165&-29&0&29&27&1642&157&-12&0\\
156&143&1604&164&-29&0&27&25&1643&157&-12&0\\
143&133&1607&163&-28&0&25&23&1643&157&-17&0\\
133&123&1609&163&-29&0&23&21&1644&156&-17&0\\
123&113&1612&163&-26&0&21&19&1645&156&-17&0\\
113&105&1615&162&-25&0&19&16&1646&156&-17&0\\
105&97&1617&162&-26&0&16&14&1648&156&-14&0\\
97&90&1619&162&-25&0&14&11&1649&155&-15&0\\
90&83&1621&161&-23&0&11&7&1651&155&-13&0\\
83&77&1623&161&-20&0&7&0&1654&154&-9&0\\
77&71&1625&161&-17&0&-&-&-&-&-&-\\
\end{array}
$$
The first two records use initial caps only for $\Delta\ge1.60$ and $S'\ge126$ respectively. Otherwise take $S'\le126$ and use the 41 closed bands $\alpha\le\Delta\le\gamma$. We prove for each band
$$
 D\preceq dI,\qquad d=(16000-h)/1600. \tag{7}
$$

## Sharing the occupation budget

Follow [A, Partial sums and ordering]. For a unit eigenmode at $y$, in its canonical frame put $g=\sum a_i E_i$ with decreasing nonnegative coefficients. Set $c_i=\sqrt y\,a_i$, $S_j=\sum_{i\le j}c_i$. Thus $S_j^2\le\|\iota_{\sum_{i\le j}E_i} Z\|^2$, by retaining this mode. Put $P_i=p_i-\mu$ for the mean occupation $p_i$ of the two orbitals of pair $i$. Then $\sum P_i=0$ and $\|P\|\le R=\sqrt{\gamma/2}$.

Take the outside count for the last three pairs. When $\Omega\ge .70$ use $k=34$, otherwise use $k=37$. Center the indicator of the first $k$ places to obtain $e$, set $N=k(40-k)/40$ and $\xi=e\cdot P/(R\sqrt N)$. For $k=37$ it suffices to cover $\xi\ge0$ with
$$
 \xi R\sqrt N\ge 16\cdot3/40-.70=1/2 .
$$
Let $\xi\in[l,h']\subset[-1,1]$, $a=\max(0,l,-h')$. Orthogonal to the constant and $e$ are two groups of deviations, centered separately inside the first $k$ positions and the remaining ones. Their total squared norm is at most $R^2(1-\xi^2)$. Let $\theta$ be the fraction of this total squared norm in the first group, arbitrary in $[0,1]$ if the total vanishes. On a cell $\theta\in[L,H]$, for $1\le j\le37$ set
$$
 W=j(40-j)/40,\quad B_j=\min(j,k)-kj/40,\quad
 f_j=\begin{cases}H&j\le k,\\ 1-L&j>k.\end{cases}
$$
By projection and Cauchy
$$
 \sum_{i\le j}P_i\le T_j=R\min\left(\sqrt W,\
 \frac{h' B_j}{\sqrt N}+\sqrt{(1-a^2)(W-B_j^2/N) f_j}\right).
$$
Indeed after subtracting the group means of the $j$-indicator its residual lives in just one of the groups.

For $y\ge d'$ with $d'=d$ or $d-.055$ take the least of these bounds for each $S_j$, calling it $U_j$, $U_0=0$:

* At $j\ge35$ use $\sqrt{334.96}$ by monotonicity of the sums and (1) at $j=40$. At $j=34,36,37$ use also $\sqrt{P+tT_j}$ from the appropriate row of (6), since $\Omega=16b/40-\sum_{i\le j}P_i$ at $b=40-j$.
* For $j\le34$ put $z=\mu+T_j/j$, $\tau=23/25$, $c_*=24/100$. Use
$$
 S_j\le j\sqrt{d' F_{d'}(z)},\quad
 F_y(z)=\frac{(z+\tau y)z(1-z)}
 {y^2[\tau+(1-\tau)z]-(2y-1)z^2}
$$
when $z\le13/25$, and $S_j\le j\sqrt{c_*d'/(d'-1)}$ otherwise. This is [D, Theorem 1 and (2)] as applied in [A], with restoring count 25. Check the majorizing tangent of positive slope and intercept, or independently concavity on $[0,1]$ and positive derivative at $13/25$.
* For $6\le b=40-j\le10$ also use the lines of [A] through adjacent even outside counts:
$$
 S_j^2\le(16-i)(j-15+i)+s(32b/40-2i-2T_j),\quad
 s=(30-j-2i)/2,\quad 0\le i<b .
$$
The slope is nonpositive (zero for $j=30,i=0$), and the replay verifies domination over all counts and primitive degrees.

Round roots outward with the upper step $10^{-12}$ and independently $2^{-46}$ as in [A]. In the first calculation use $R/\sqrt N$ as one root, rounding down if multiplied by a negative sign for an upper bound. Include $j^2$ under the root in the single-mode estimate. In the replay compute $T_j/j$ directly with $(h')^2$ under the root and restore the sign; put $j$ outside for the single-mode estimate.

## Ordering and the shift

Take the sorting constraint at **34 in both cases**. For $z=c_{35}\in[0,U_{34}/34]$ use
$$
 S_j\le\min(U_j,U_{34}+(j-34)z).
$$
Take the decreasing slopes $v$ of a concave majorant by adjacent pooling at all knots and both endpoints as in [A]. On a knot interval some convex combination $\mathbb E v$ of the endpoint slopes weakly majorizes $c$ by interpolation. The replay covers the range of $z$ by bisection on demand, using the left endpoint before 34, the right after 34, and maximum forward secants with ties to the furthest endpoint. Either way
$$
 y=\|c\|^2\le c\cdot\mathbb E v,\qquad
 y\le\mathbb E[\|v\|^2-\|v-c\|^2].
$$
Check $\|v\|^2<d$ at $d'=d$ for all profiles. Thus $y\ge d$ is impossible, proving (7).

For $t\ne.055$ take $d'=d-.055$, $T=.0004-t$, $\beta=.126$, $J=\Gamma(\delta)/2$ acting on two-forms. We prove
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

All $(\xi,\theta)$ cells are closed. For the first check start with intervals of width $1/8$ in $\xi$ and $[0,1]$ in $\theta$. If necessary bisect in $\xi$ at depths zero, one, odd depths or when the $\theta$ width is below $1/32$, provided the $\xi$ width exceeds $1/1000$; otherwise bisect in $\theta$. Restart at depth zero for each initial rectangle and each of the two comparisons. For the replay use width $1/10$ instead. On a failed profile with sorting interval below $2^{-15}$ restart the sorting check on each half of the parameter cell, splitting $\xi$ at depths zero, one and odd depths, $\theta$ otherwise. For $k=37$ skip cells where even the upper endpoint times $R\sqrt N$ is below $1/2$.

In the direct check 28946 unshifted profiles give minimum clearance rounded down in billionths 1262. In 29280 shifted tests the corresponding minimum after dividing by $\beta d$ is 349. The replay uses 4048 and 5928 sorting cells respectively.

# Two-mode and final comparisons

Use [A, A common matrix in the particle and hole tests], including its proof of the joint inequality before the interval comparisons. The calculation there through (14) uses 16 particles in pair units and $m-16$ in the hole test, with $m=40$ here. For clarity, the **hole count in pair units is 24**, the restoring count is 25, and the centering in the common matrix is $s/40$. The same choices of weights $1,v=3/4$ work. For the top two eigenvalues $y\ge u$ counting multiplicities, this gives
$$
 u\le x+\tfrac32(d-y). \tag{9}
$$
Indeed put
$$
\begin{aligned}
 b&=1-2\mu,\quad s=1+v,\quad T=y+vu,\quad U=T+bs,\\
 c(T)&=(3U/24+T/16)/2-s/40,\quad h_0=(4\mu-1)/2,\\
 A&=c_* /(y-1),\quad C=c_* /(u-1),\\
 M(i,j)&=2[(i^2+2ij)A+j^2 C-(i+j)^2/40].
\end{aligned}
$$
On the triangle $x+3(d-y)/2\le u\le y\le d$, [A, (14)] requires, with $i=c(T)-h_0$, $j=v[c(T)-vh_0]$,
$$
 T^2/16+U^2/24\le y+v^2u+(1+v^2)\mu b+
 s(2T+bs)/40+M(1,v)/8+\sqrt{\gamma M(i,j)}.
$$
Check $c(T)>h_0>0$ and $C\ge A\ge1/40$ on this region and exclude the inequality by the cropped rectangles and independently the boundary and slope calculation of [A]. The upper slope for increasing $u$ from the lower boundary is $v^2+2v s/40+[c(v)-c(0)]\sqrt{\gamma M(1,v)}$, checked below $2v(T/16+U/24)$. On the lower boundary $u=x+3(d-y)/2$, $T,U$ decrease with $y$ while $y+v^2u$ increases. Use the upper endpoint in $y$ for the latter. The triangle starts at $y=(2x+3d)/5$. Using [A]'s respective grids and subdivision choices gives 5082 nonempty accepted rectangles and independently 221 boundary segments.

Take $a=0,.9$, $P=D-pI-aJ$ and $M=(d-p+at)^2$. As in [A, Shifted traces],
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x). \tag{10}
$$
Here $\operatorname{Tr}J^2=39\Delta/2$, $\operatorname{Tr}DJ=31\Delta/2$, so $\operatorname{Tr}P^2\le S'\le126$. For $y>x$ we need $\|Pg\|^2\le M$ on a unit top mode. Use the same second moment bound and endpoint tests as in [A]. On an interval with lower endpoint $l$, check
$$
 (y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(l-1)]\le M.
$$
Use restoration $r(y)=y/25-\mu$ from $x$ to $d$ if $t=.055$, to $d-.055$ otherwise, splitting at 4. The quadratics are convex there. For $t\ne.055$ use (8) on the remaining interval with $r(y)=.0004-t-.9(d-y)$. At $a=.9$ check the positive derivative at $d$ for the concave quadratic. The replay isolates the required lower bound on $r(y)$.

Now $126>M>3\cdot126/5$. With $s=(u-x)_+$ and $y>x$, the trace is at most $(y-x-s)M+126s$, hence at most $M(d-x)$ by (9). This proves (10), also immediate when $y\le x$.

## Integer contradiction

Use **middle80.jsonl.gz** in variance table order. Read
$$
 [1000\gamma,1000\alpha,h,100x,10000t,100s_0,V',W',D',J',Y'] .
$$
The comparison is [A, The final comparison] using the earlier results cited there as lemmas. Set $V'=[452,1000,2141,10000]$ for the two fractions in (1). Verify the six initial caps $W'$ by [S, (4)] with those fractions (first the three creation caps, then the three removal caps). When $h>0$ replace the third cap by $d$.

Specifically use [J, Integer comparison and controls] at $r=8$ with both short donors. Use the five norming equations, $F-f$, the constant 1, the vanishing row $\operatorname{Tr}(R_{16}(A_0)R_{16}(A_1))-1$ from repeated unit inputs, mixed weights and projections, two- and three-pair moves, self weights on $A_0,A_1,Z$, square projections, mixed matrices, removal matrices and the three cubic groups in that order. Use all one-pair sandwiches from either short input into each other slot. Append (10) as right minus left at both shifts in each band. Append $S'-s_0$ when $s_0>0$, then $\Delta-\alpha$ when $\alpha>0$, using the same identities as [A] to express them in the generators.

Multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'>0$. The first five multipliers are free; read the rest as lower triangles by rows with reflection for trace pairing. Both computations verify 35814 multipliers, 9885 positive definite blocks, 16851 positive pivots and 4988 exact cancellations including constants. Thus a positive contribution from 1 plus nonnegative terms vanishes. This rules out a nonpaired maximizing $Z$. The paired trial and unitary invariance give the theorem.

# Reproduction

Keep the earlier programs for imports, use Python 3.10+ with assertions enabled, and leave both data files compressed. The optional gmpy2 library speeds up rational arithmetic.

~~~sh
python3 -B verifymiddle80.py
python3 -B replaymiddle80.py
python3 -B checkmiddle80.py
python3 -B checksectors80.py
python3 -B checkprimitive80.py
python3 -B checkmixed80.py
~~~

The first two programs verify the proof inequalities using exact arithmetic. The four trees have 4597 leaves including 2057 exclusions. Additional checks compare 370 sector coefficients, 106 paired splitting probabilities and 270 projected quantities from the mixed tests. They reject 104 tree changes, 27 phase changes, 172 coverage changes and 86 multiplier changes. They check the ordinary paired rows, determinant moves, caps at 95-digit precision, shifts, square trace and purity bounds. Smaller exterior-algebra examples check 184 primitive bracket signs, 54 lowering identities, 201 lifts, 476 tangent-square coefficients, 441 outside squares and 120 outside products. The 225 direct tests of (4) include 135 nonzero cases detecting a change of sign. These examples are controls, not steps inferring the theorem. Numerical optimization was used to choose parameters and find candidate multipliers.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8 and the discussion following it.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), including the lemmas cited there:

* [A] [The middle split in 86 orbitals](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/active86.pdf).
* [R] [Every even cut from 88 orbitals](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/tilted88.pdf).
* [J] [Every even cut from 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/joint90.pdf).
* [K] [The degree-11 polynomial and primitive levels](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/kernel32.pdf).
* [S] [Caps at order two and shared third moments](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/six231.pdf).
* [C] [All even cuts through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/complete30.pdf).
* [U] [All unequal even splits of 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/joint68.pdf).
* [D] [The single-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/sharp14.pdf).

* [M] [The middle split in 84 orbitals](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/middle84.pdf).
* [O] [Orbital residuals and two occupation bounds](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/orbital32.pdf).
* [B] [Mixed phases and the middle split in 82 orbitals](https://github.com/DelicateNorman/pc-90157/blob/572b556c2364023ad299922265a881a4fb1dbc42/middle82.pdf).
