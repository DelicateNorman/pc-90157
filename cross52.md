---
title: "A mean spectrum criterion and sharp Yang pairing in 50 and 52 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Take $m=25,26$ and $N=2m$. Use ordinary exterior multiplication on $\mathbb C^N$, increasing determinants orthonormal and inner products linear in the second argument. Use brackets to extract the coefficient of unit volume. For positive integers $i+j+k=m$ let $F_{ijk}$ be the maximum of $|[ABC]|^2$ on arbitrary complex unit forms of degrees $2i,2j,2k$.

**Theorem.** For every such triple,
$$
 F_{ijk}=f_{ijk}=\binom{i+j}i\binom{i+k}i\bigg/\binom mi.
$$
The only maximizing triples, up to independent phases, are $P_i,P_j,P_k$ in a common orthonormal basis, where
$$
 P_l=\frac{\omega^l}{l!\sqrt{\binom ml}},\qquad \omega=\sum_{t=1}^m e_{2t-1}e_{2t}.
$$
By signed conjugate complementation of the last factor and singular value maximization in the first two, this gives the sharp largest eigenvalue in [Q] at trace $\binom{2(i+j)}{2i}$. The optimizing states are exactly $P_{i+j}$ up to phase and unitary change of basis. With [C] this settles all even cuts through 52 orbitals. The unrestricted dimension question remains open here.

Some examples, with distinct traces over permutations:
$$
\begin{array}{c|c|c|rrr}
 N&(i,j,k)&F_{ijk}&\multicolumn{3}{c}{\text{traces}}\\\hline
 50&(7,7,11)&2482272/10925&40116600&3796297200&\\
 50&(7,8,10)&568854/2185&145422675&1391975640&7307872110\\
 50&(8,8,9)&126412/437&601080390&2203961430&\\
 52&(6,10,10)&32032/115&225792840&137846528820&\\
 52&(7,9,10)&38896/115&471435600&1391975640&33578000610\\
 52&(8,8,10)&787644/2185&601080390&7307872110&
\end{array}
$$

# Reduction

The comparison and row systems of [A–C] and the integer data **cross50.json**, **cross52.json** are parts of the proof. Work separately at each $m$. The ratio $F_{ijk}/f_{ijk}$ is at least one by counting. Include zero slots with both values one. Among positive triples those with a one are known by Yang's theorem [R], two twos by [E], and $(8,9,9)$ by [D] with $k=9$ and [F], including paired equality. There is no all-equal triple. This leaves the tests
$$
 i+j+k=m,\quad 2\le i\le j\le k,\quad j\ge3,\quad (i,j,k)\ne(8,9,9).
$$
These number 39 of 52 and 42 of 56 sorted positive triples, respectively.

Assume a tested triple has largest ratio $R=F/f$ at its dimension and a nonpaired maximizing triple. Use identical inputs at repeated degrees as in [A]: at fixed remaining input the parallelogram identity and polarization by two squares give a diagonal maximum. A paired diagonal maximum would force pairing also at the original maximum by simplicity of the leading singular direction with one paired input fixed [A, Paired overlap].

Use $k_l$ and $X_l$ for the three half-degrees and unit inputs, now indexed by **position** $1\le l\le3$. Count repetitions in all sums. By norming, after choosing positive volume each slot functional is $\sqrt F\langle X_l,\cdot\rangle$. In particular $\sum_l\rho_{X_l}=I$ by counting an orbital [A, (2)]. Here $R_s(X)=X_sX_s^*$ for the increasing split matrix and $\rho_X=R_1(X)$. Write $L_g$ for multiplication, $\iota_g=L_g^*$ and $*$ for signed conjugate complementation.

# A dimension-dependent test for the mean spectrum

Here let $k_1+k_2+k_3=m$, $k_l\ge6$ be general. For unit $2k_l$-forms $X_l$ on $\mathbb C^{2m}$ assume $\sum_l\rho_{X_l}=I$ and
$$
 \sum_l|\langle P_{k_l},X_l\rangle|^2\le P
$$
in every common orthonormal basis. Maximality is not required for this criterion. Put
$$
 U=\tfrac13\sum_l R_2(X_l),\qquad D=\tfrac13\sum_l R_2(*X_l)=U+I/3.
$$
The split identity [A] gives this last equality. Write $d_1\ge d_2\ge\cdots$ for the eigenvalues of $D$.

**Criterion.** Choose $H>\xi\ge5/2$. Suppose
$$
 Z=\sum_l k_l(m+1-k_l)-m(3-P)
     <\tfrac{27}2(H-1/3)(H-2/3). \tag{1}
$$
If the linear tests (4) below pass, then
$$
 d_1\le H,\qquad
 \sum_j (d_j-\xi)_+\le H-\xi .
 \tag{2}
$$
Hence for real $h\le\xi$,
$$
 \operatorname{Tr}((D-hI)^2(\xi I-D))+(H-h)^2(H-\xi)\ge0 ,
$$
since $(d_j-h)^2\le(H-h)^2$ for the terms with $d_j>\xi$. Bounds of this type were used at $m=24$ in [C]. We specify the variable parameters and the linear tests.

## Leading eigenvalue

Take a unit top eigenvector in paired coordinates [R, Lemma 5.7], with nonnegative coefficients $w_i$ of squared sum one. Put $S=\sum_i w_i$. Retaining this direction at the equal two-form and using the squared lowering factors $(k_l-j)(m-k_l-j+1)$ at level $j$ gives
$$
 3(d_1-1/3)S^2\le 3\langle \omega,U\omega\rangle\le Z,
$$
since the first drop is $m$. On the other hand $d_1\le 2/3+2S^2/9$. Indeed [A, (7)] bounds squared creation by the expectation of $1+SJ-J^2-Q$ where $J,Q$ sum $w_i,w_i^2$ over occupied pairs with half weight for singles. In the equal mixture their means are $S/3,1/3$. Apply Jensen as in [C]. These two bounds and (1) rule out $d_1\ge H$.

## Direction estimate

For a unit eigenvector $g$ at $d\ge\xi$, put $u=d-1/3,\ a=1/3,\ \tau=1-2/(m-5)$. Then
$$
 \rho_g\preceq G(d)I,\qquad
 G(d)=\frac{a+\tau u}{a+(u-a)^2/(1-a)+\tau u^2/a}.
$$
Here is the dimension check for [C, (2)]. Use $W=(X_l/\sqrt3)_l$ in a direct sum. In paired coordinates of $g$ write $g=rP_0+v$ at any one pair $P_0$, $r\ge0$. Let $Z_0=\iota_{P_0}W$, $z=\|Z_0\|^2\le a$ and let $Y$ avoid both indices in this decomposition of $W$. Then $\|Y\|^2=1-2a+z\le1-a$. From $Ug=ug$,
$$
 (u-z)r=\langle Y,vZ_0\rangle,\qquad
 u^2r^2\le a(u-\|\iota_v Z_0\|^2)
$$
by comparing $\iota_g W$ with $Z_0$ and excluding the part containing the pair. After removal from $Z_0$, component $l$ has degree $2k_l-4$ on $m-1$ pairs. At most $m+1-k_l\le m-5$ pairs are thus eligible. With $\Gamma(K)=\sum K_{ij}L_{e_i}\iota_{e_j}$, Cauchy–Schwarz and counting both occupied orbitals give
$$
 \|\iota_v Z_0\|^2\le\tfrac{m-5}{2}\langle Z_0,\Gamma(\rho_v)Z_0\rangle.
$$
The commutator $[\iota_v,L_v]=\|v\|^2 I-\Gamma(\rho_v)$ implies
$$
 \frac{(u-a)^2r^2}{1-a}\le\|vZ_0\|^2
 \le a(1-r^2)+\tau(u-u^2r^2/a).
$$
Thus $r^2\le G(d)$, proving the operator estimate. The function $G$ is decreasing and convex: in $d=5/2+z$, $\tau=4/5+t$ both $z,t$ are nonnegative, and expanding $-G'$ and $G''$ over the square and cube of the denominator gives nonnegative numerator coefficients with positive constants.

## The linear tests

Use an integer cutoff $s_*\ge2$ no greater than $\binom{2m}2$. For each $s=2,\ldots,s_*$ put
$$
 D_s=\begin{cases}H&s<s_*\\\xi&s=s_*,\end{cases}
 \qquad L_s=D_s+(s-1)\xi,\qquad e=G(D_s)+(s-1)G(\xi).
$$
Assume $d_s\ge\xi$ and $\sum_{j=1}^s d_j\ge L_s$. For the first $s$ orthonormal eigenvectors $g_j$ we get $E=\sum_j\rho_{g_j}\preceq eI$ by summing the chord upper bound for $G$ between $\xi,H$. Put $t_l=\operatorname{Tr}(E\rho_{X_l})$; these are nonnegative with sum $2s$.

For each $k=k_l$ and $p=2k,2k-1$ use
$$
 c_r=1-\frac{2(r+1)}{r(m+1-k+r)},\qquad
 B_{p,\lfloor p/2\rfloor+1}=0,\qquad B_{p,r}=1+c_r B_{p,r+1}+(p-2r)e/r
$$
for $\lfloor p/2\rfloor\ge r\ge1$. The $c_r$ are positive since $m-k\ge12$. For a form $W$ of degree $p$, let $W_I$ be all ordered words of length $r$ in the $\iota_{g_j}$ applied to $W$, including the empty word at zero. Put $T_r=\sum_I\|W_I\|^2$ and $E_r=\sum_I\langle W_I,\Gamma(E)W_I\rangle$. Then
$$
 T_r^2\le T_{r-1}(T_r+c_rT_{r+1}+E_r/r),\qquad
 T_r\le B_{p,r}T_{r-1}. \tag{3}
$$
Indeed the proof [B, (5); C, (4)] uses only the count of eligible pairs when removing from an $r$-fold removal. That count is at most $m-\lceil p/2\rceil+r+1=m+1-k+r$ here. More explicitly the commutator and Cauchy–Schwarz first give $T_r+T_{r+1}-D_r'$ inside the parentheses, where
$$
 D_r'=\sum_{|I|=r-1}\sum_{i,j}
 \langle \iota_{g_i} W_I,\Gamma(G_jG_i^*)\iota_{g_j} W_I\rangle
$$
with $G_i$ the skew coefficient matrix of $g_i$.

Averaging $\|\iota_g^{r+1} W\|^2$ and $\langle\iota_g^r W,\Gamma(\rho_g)\iota_g^r W\rangle$ on the complex unit sphere of the span gives $(r+1)T_{r+1}$ and $E_r+rD_r'$ times the same factor $r!/[s\cdots(s+r)]$ by pairing coordinates [B]. The count bounds the first average by $(m+1-k+r)/2$ times the second. Substitution gives the first inequality of (3); backward induction with $E_r\le(p-2r)eT_r$ gives the second.

For $W=X_l$, decomposing $E=\sum_j v_jv_j^*$ gives
$$
 E_r(X_l)=\sum_j T_r(\iota_{v_j}X_l)\le C_r t_l,\qquad C_r=\prod_{i=1}^r B_{2k-1,i},
$$
since single removals commute with the even removals. Choose real numbers $y_r$ for $r=1,2,3$, which may depend on $k,s$. Starting from $A_4=B_{2k,4},\ b_4=0$, calculate for $r=3,2,1$
$$
 q_r=2y_r-1-c_r A_{r+1},\qquad A_r=y_r^2/q_r,\qquad b_r=(C_r/r+c_r b_{r+1})/q_r .
$$
The required tests for every $s$ are
$$
 q_r>0\quad\text{at every step},\qquad
 \frac{s+\sum_l A_1(k_l)+2s\max_l b_1(k_l)}3<L_s. \tag{4}
$$
Indeed completing the square in (3) gives $2y_r T_r-y_r^2 T_{r-1}\le T_r+c_r T_{r+1}+E_r/r$, also when $T_{r-1}=0$. Induction yields $T_r(X_l)\le A_rT_{r-1}(X_l)+b_r t_l$. Thus $(s+\sum_l T_1(X_l))/3=\sum_{j=1}^s d_j<L_s$, a contradiction. At $s=s_*$ this proves $d_{s_*}<\xi$. Take $s$ equal to the number above $\xi$ if this is at least two, or use the leading eigenvalue bound directly otherwise. This proves (2).

# Simultaneous overlaps for the application

In a common fixed-volume basis put $z_l=\langle P_{k_l},X_l\rangle$, $x_l=|z_l|$, $w=2\operatorname{Re}(z_1z_2z_3)$ and $\lambda=\sqrt R$. With $\sigma,\eta_i$ as in [A], $T=3\sigma/(2-\sigma)$, the following hold for each ordering $i,j,l$:
$$
 \begin{aligned}
 x_i&\le\eta_i<T,\qquad r_i=\frac{k_j k_l}{(m-k_j)(m-k_l)},\\
 x_i^2+\min\{0,x_j^2x_l^2-r_i(1-x_j^2)(1-x_l^2)\}
 &\le w\le\min\{2x_1x_2x_3,\ x_i((T-x_i)^2-x_j^2-x_l^2)\}.
 \end{aligned}
$$
Indeed the slot test gives $|\lambda\overline{z_i}-z_j z_l|^2\le r_i(1-x_j^2)(1-x_l^2)$, which gives the lower bound by dividing by $\lambda\ge1$. Make $z_i$ nonnegative by phases of product one, then optimize the two opposite phases as in [C]. The real sum is at most $T$ by [A]; subtract $x_i$, square and multiply by $x_i$ to get the upper bound. The estimate holds also at zero. The absolute values are unaffected by fixing volume.

Use the box procedure [C] on $[0,\eta]$. For a box $[a,b]$, accept if $\sum b_i^2\le P$. Otherwise take the lower bounds at $a$ and the upper bounds $2\prod b_i,\ \max(a_i V_i,b_i V_i)$ where $V_i=(T-a_i)^2-a_j^2-a_l^2$. Discard if any lower bound exceeds any upper bound. Bisect the others in cycling coordinates starting with 1. All boxes in the table below terminate by depth 45, except that we use a separate proof for $(7,7,11)$.

## The repeated 14-form in 50 orbitals

Write the inputs $X,X,Y$ and let $p$ be the greatest squared paired overlap of $X$. We show $p<1/5$. If not, take a nearest basis and phases giving $\langle P_7,X\rangle=\sqrt p$ and positive volume. Here $p<1$ by simplicity. Let $v$ be the fraction of $1-p$ at the first nonconstant level of the paired decomposition. As in [B, Largest eigenvalue], nearest-point orthogonality puts that component in the negative real eigenspace of the primitive pairing: the positive space is the tangent of the fixed-volume orbit [A]. Set
$$
 b=(1-v)\frac7{51}-v\frac7{18},\qquad
 c=\frac{11}{36}\left(v+(1-v)\frac{60}{221}\right).
$$
These use the level-one and level-two factors $7/18,7/51$ on the repeated positions and the squared factors $11/36,(11/36)(60/221)$ for the mixed positions, by the binomial formula of [A]. With $q=\langle P_{11},Y\rangle,\ x=\lambda\operatorname{Re}q$, testing each slot, using the negative sign and then Cauchy–Schwarz across levels, gives
$$
 x\le B=p+(1-p)b,\qquad
 p|\lambda-q|^2\le c(1-p)(1-|q|^2).
$$
Later factors decrease. In particular $x^2<R$ since equality would require $q=\lambda$ and $x\ge1>B$. Therefore
$$
 c(1-p)\ge p\frac{(R-x)^2}{R-x^2}
 \ge p\frac{(R-B)^2}{R-B^2}\ge p\frac{1-B}{1+B}.
$$
The fraction decreases with $x<1$ on its domain $x^2<R$ and increases with $R\ge1$ at $-1/2<B<1$. Substitution yields $p(1-b)(1-c)\le c(1+b)$. But
$$
 \tfrac15(1-b)(1-c)-c(1+b)=
 (285131v^2-460782v+194436)/3043170>0
$$
by negative discriminant. Thus $\sum_l x_l^2\le 2/5+(494/1000)^2<650/1000$ in every basis.

# Parameters and margins

Apply the criterion only to the following fifteen triples. Take $s_*=20$, $h=435/1000$ and $\xi=51/20$ at $m=25$, $13/5$ at $m=26$. Entries $\sigma,\eta_i,P,H$ are in thousandths. Column $n$ counts terminal boxes, with zero denoting the separate repeated-position argument. The last two columns give floors of 1000 times the minimum gap in (4) over all $s$, and the gap at $s=20$, respectively (right side minus left).
$$
\begin{array}{c|c|rrrr|rr|r|rr}
m&(k_1,k_2,k_3)&\sigma&\eta_1&\eta_2&\eta_3&P&H&n&\min&s=20\\\hline
25&(6,7,12)&653&663&620&499&800&5710&1358&226&1679\\
25&(6,8,11)&629&659&579&503&750&5760&438&168&1502\\
25&(6,9,10)&615&657&544&518&700&5780&1094&127&1507\\
25&(7,7,11)&612&610&610&494&650&5755&0&143&1496\\
25&(7,8,10)&578&603&563&502&650&5800&242&106&1489\\
25&(7,9,9)&563&599&525&525&600&5810&507&110&1680\\
25&(8,8,9)&530&549&549&514&550&5810&380&86&1667\\\hline
26&(6,7,13)&671&677&636&504&900&5901&180&279&1521\\
26&(6,8,12)&647&673&595&503&800&5952&417&211&1232\\
26&(6,9,11)&631&671&560&513&750&5984&604&156&1134\\
26&(6,10,10)&625&671&532&532&750&5997&320&151&1238\\
26&(7,7,12)&632&626&626&495&750&5957&597&184&1238\\
26&(7,8,11)&600&619&580&498&700&6002&206&128&1128\\
26&(7,9,10)&579&615&541&513&650&6020&264&99&1196\\
26&(8,8,10)&556&568&568&504&600&6025&289&90&1183
\end{array}
$$

For $y_r=((20-s)a_r+(s-2)z_r)/180$ use the integers
$$
\begin{array}{cc|rrr|rrr}
m&k&a_1&a_2&a_3&z_1&z_2&z_3\\\hline
25&6&58&47&38&274&166&102\\
25&7&66&56&47&339&217&145\\
25&8&74&63&55&403&271&190\\
25&9&81&70&62&467&324&237\\
25&10&86&76&69&528&378&284\\
25&11&91&82&75&587&430&332\\
25&12&95&86&80&642&480&378\\\hline
26&6&58&48&38&268&163&101\\
26&7&67&56&47&332&214&142\\
26&8&74&64&55&396&266&187\\
26&9&81&71&63&459&320&234\\
26&10&87&77&69&521&373&281\\
26&11&92&83&75&580&425&328\\
26&12&97&87&81&636&475&374\\
26&13&100&91&85&688&523&420
\end{array}
$$
All fifteen tests of (1) are strict, all $q_r$ in (4) are positive, and the last columns above certify (4). These rational calculations use mean52.py and the box routine in mean48.py, with $m$ taken from the triple.

# Certificate calculation

Use the earlier comparison at the same $m$, including the largest-ratio bound for all transferred triples. The derivations in [A] do not require a bound in a different dimension. Each key in cross50.json or cross52.json is a tested triple joined by hyphens; divide the first ten integers by 1000 for the parameters. The remaining terms use:

* all row definitions, sign instructions, weight blocks and symmetric cubic moments of [A], with **M** through order 16 or 18 at $m=25$ or 26. Restrict each matrix to actual degrees $b$ with $r\le\min(b,2m-b)$, as in [A, (4)]. In particular order 18 is used at $(6,10,10)$ only on degree 20, within the string. The **P** orders are still $4,6,8$;
* the signed **zero** row of [B, (1)] when the smaller degree repeats, not the **lost** row;
* for the fifteen displayed triples, **mean** and **tail** $435$ of [C] with the parameters here. Thus **mean** is $\mathcal L(HI-D)$ in the notation of [A, Shared third moments], and **tail** is the trace inequality following (2). Use $D=(I+\sum_l R_2(X_l))/3$ with repeated positions counted twice. Only real traces of three Hermitian factors are symmetrized; there is no commutation assumption.

Check all parameters and the positive elimination pivots of every matrix multiplier. Scalar multipliers are nonnegative except on the equalities **one**, **f**, **zero**. Sum the scalar products and matrix trace pairings. All cubic coefficients cancel. The constant plus the sum over normalized blocks of the maximum weight coefficient in each block is an upper bound $B$ for this nonnegative sum. With unscaled multipliers, the counts and the floor of the minimum $-B/10^{15}$ are
$$
\begin{array}{c|r|r|r|r|r}
 N&\text{tests}&\text{terms}&\text{cubics}&\text{weights}&\text{floor}\\\hline
 50&39&4496&1140&1937&40083\\
 52&42&4986&1245&2159&227592
\end{array}
$$
Consequently each test gives a contradiction. A largest ratio exceeding one would have a nonpaired maximum at a tested triple. Thus all ratios equal one, and now each tested triple has largest ratio, excluding nonpaired equality there as well.

Run verify52.py with assertions enabled for the rational verification. The independent reconstruction replay52.py uses polynomial division, alternating projection and complementary strings and checks the weight columns up to block constants. The controls in check52.py use a second box subdivision, a root count in the repeated case, direct inversion of the linear systems, paired reductions and damaged certificates. No optimization software is needed for the verification.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/84a6c89c9761a1b513fbcf1cfa68b501fa00973b): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/cross42.pdf); [B] [Vanishing projection in 44 and 46 orbitals](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/cross46.pdf); [C] [Averaging unequal degrees in 48 orbitals](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/cross48.pdf); [D] [One-orbital descent](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/descent.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/extension.pdf); [F] [Balanced 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/84a6c89c9761a1b513fbcf1cfa68b501fa00973b/balanced54.pdf).
