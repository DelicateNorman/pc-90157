---
title: "A comparison for two ten-forms in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · upper bound and conditional sharpness"
---

# Result

Work on $V=\mathbb C^{24}$ with ordered determinants orthonormal and inner product linear in the second entry. Write products for ordinary exterior products and brackets for the coefficient of a unit volume vector. For $a+b+c=12$, let $F_{abc}$ be the maximum of $|[XYZ]|^2$ over complex unit forms of degrees $2a,2b,2c$. The normalized pairing powers in a common orthonormal basis are
$$
 P_j=\omega^j/\left(j!\sqrt{\binom{12}j}\right),\qquad
 \omega=\sum_{i=1}^{12} e_{2i-1}e_{2i}.
$$
They give the trial value $|[P_a P_b P_c]|^2=\binom{a+b}a\binom{12-b}a/\binom{12}a$ by counting. In particular,
$$
 F_0=147/22,\qquad R=F_{255}/F_0\ge1,\qquad Q=F_{345}/(98/11)\ge1.
$$

**Theorem.** With no pairing restriction on the competitors,
$$
 Q\ \ge\ \frac{R(21R-1)}{8R+12}.
 \tag{1}
$$
Equality in (1) is possible only at $R=Q=1$, and then all maximizing $(2,5,5)$ triples are $(P_2,P_5,P_5)$ up to common unitaries and separate phases. Thus proving the paired conjecture for $(3,4,5)$ would also settle $(2,5,5)$, including its equality cases.

Unconditionally,
$$
 \frac{147}{22}\le F_{255}<
 \frac{147}{22}\left(\frac{107}{414}+\frac{\sqrt{6472921}}{2898}\right)<7.5931 .
 \tag{2}
$$
These are bounds on the sharp largest eigenvalue in [Qn] for four of fourteen and ten of twenty fermions in 24 orbitals (traces $1001$ and $184756$). Indeed signed conjugate complementation of the third slot gives the physical state; optimizing in the first two takes the norm of its split matrix. We do **not** claim unconditional sharpness for either of the two triples in (1).

Here are the numerical inputs from earlier work, all using the dimension recurrence [C, (1)]. For a triple in 24 orbitals it bounds $F_{abc}$ by
$$
 F_{a,b,c-1}
 \frac{\binom{24-2a}2\binom{24-2b}2}{\binom{24}2\binom{2c}2}
$$
with the factor on the left of the fraction taken in 22 orbitals. Using $F_{245}=63/11,F_{344}=245/33,F_{236}=56/11$ proved in [A] gives, respectively,
$$
 R\le247/207<6/5,\qquad Q\le85/69,\qquad F_{237}\le D=19380/3289 .
 \tag{3}
$$
Once (1) and its equality statement are proved, $69R(21R-1)<85(8R+12)$ since equality would require $Q=1$ and $Q=85/69$. Solving this quadratic gives (2).

# A bound on a sum of contractions

For a form $W$, write $L_W$ for multiplication by $W$, $\rho_W=R_1(W)$, and $R_i(W)=W_iW_i^*$ where $(W_i)_{I,J}=\langle e_I e_J,W\rangle$ on increasing subsets of sizes $i,\deg W-i$. We use the split identity [A, (1)]:
$$
 \|AB\|^2=\sum_i(-1)^i\operatorname{Tr}(R_i(A)R_i(B)),\qquad R_0(A)=\|A\|^2 .
$$

For **any** unit ten-form $Y$ put $p_i=\operatorname{Tr}(R_i(Y)^2)$ and
$$
 S_r=\sum_{|I|=r}\|Y L_{e_I}^* Y\|^2
     =\sum_{i=0}^{10}(-1)^i\binom{10-i}r p_i .
 \tag{4}
$$
Here $e_I$ is a determinant. The first sum is unchanged on replacing the determinant basis by any orthonormal basis of $r$-forms. For the second equality apply the split identity and count choices of the $r$ removed indices in the complementary column of each $i$-split as in [A, (2)]; sorting signs in the two copies of that column cancel. In particular $S_0=\|Y^2\|^2$.

We claim
$$
 S_2\le\frac{17421}{2158} S_0+\frac{16793}{166}
             +\frac{16071}{11039}(p_1-25/6) .
 \tag{5}
$$
We give two decompositions, one of $Y\otimes Y$, the other of its reductions. Positivity of a single component in the first decomposition will be enough.

## Moving indices between two copies

On the tensor product of the two exterior algebras define
$$
 E=\sum_i L_{e_i}\otimes\iota_i,\qquad \iota_i=L_{e_i}^* .
$$
We use the ordinary tensor product of operators. Anticommutation within each copy gives $E^*E-EE^*=q-p$ on bidegree $(p,q)$: expanding each product gives the sum of occupations in one copy less the same double sum. By expanding the power,
$$
 E^l/l!=(-1)^{l(l-1)/2}\sum_{|I|=l} L_{e_I}\otimes L_{e_I}^* ,
 \qquad
 \left\|\frac{E^l}{l!}(Y\otimes Y)\right\|^2=S_{10-l}.
$$
Indeed on fixing a determinant in the second output of degree $10-l$, the first output is $Y$ times its contraction from $Y$, up to a common sign from reversing the split.

In bidegree $(10,10)$ decompose into orthogonal spaces obtained by applying $E^k$ to $\ker E^*$ in bidegree $(10-k,10+k)$, $0\le k\le10$. To check this, split each space recursively as $\operatorname{ran}E\oplus\ker E^*$. For a starting vector $v$ in that kernel the commutator gives
$$
 E^*E^jv=j(2k-j+1)E^{j-1}v.
$$
This proves orthogonality between different starting degrees by moving powers as adjoints, also after further applications of $E$. If $m_k$ are the squared norms of the components of $Y\otimes Y$ at $(10,10)$, the same identity therefore gives
$$
 S_{10-l}=\sum_{k=l}^{10}\binom kl\binom{k+l}l m_k .
$$
In particular $m_2=\sum_{l=0}^{10} b_l S_{10-l}\ge0$, where
$$
 (b_0,\ldots,b_{10})=
 (0,0,1/6,-1/4,2/7,-25/84,25/84,-7/24,28/99,-3/11,75/286).
 \tag{6}
$$
One checks $\sum_{l\le k} b_l\binom kl\binom{k+l}l={\bf1}_{k=2}$ for $0\le k\le10$.

## Lifting the reductions

For operators on exterior powers let $C(A)=\sum_i\iota_i A\iota_i^*$ and $D'=C^*$ in the Hilbert–Schmidt product. As in [B], $CD'-D'C=24-2i$ at degree $i$, and $C(R_i(Y))=(11-i)R_{i-1}(Y)$ by counting. For $0\le i\le5$ decompose
$$
 R_i(Y)=\sum_{j\le i}
 \frac{\binom{10-j}{i-j}}{\binom{24-2j}{i-j}}
 \frac{(D')^{i-j}}{(i-j)!} A_j,\qquad C(A_j)=0.
$$
Define $A_i$ by subtracting the terms $j<i$. Applying $C$ and using the commutator verifies the kernel condition inductively. Indeed the lowering factor on the divided power of order $h=i-j>0$ is $24-2j-h+1$. This also gives orthogonality by moving lifts across the inner product and squared norm factor $\binom{24-2j}h$ on the divided power.

Set $\theta_j=\|A_j\|_{\rm HS}^2$. Then $\theta_0=1$, $\theta_1=p_1-25/6$, and
$$
 p_i=p_{10-i}=\sum_{j=0}^i
 \binom{10-j}{i-j}^{\!2}\binom{24-2j}{i-j}^{\!-1}\theta_j,\qquad 0\le i\le5 ,
$$
using signed transposition of the opposite splits. Substitution into (4) and (6) gives the following rational identity:
$$
 S_2+\frac{14058}{83}m_2-\frac{17421}{2158}S_0
 =\frac{16793}{166}\theta_0+\frac{16071}{11039}\theta_1
   -\frac{2145}{1411}\theta_3-\frac{1188}{581}\theta_5 .
$$
For a short arithmetic check, in column $j$ start with coefficient 1 at $p_j$ and multiply successively by $(11-i)^2/((i-j)(25-i-j))$ for $i=j+1,\ldots,5$, then reflect the row of purities about $i=5$. The coefficients of $\theta_2,\theta_4$ cancel in the displayed combination. This proves (5).

# At a maximum for two ten-forms

Assume from now on that
$$
 Q\le R(21R-1)/(8R+12).
 \tag{7}
$$
We show this forces both ratios to be one. For fixed four-form $X$ a maximum in the other two entries is attained on the diagonal by $4YZ=(Y+Z)^2-(Y-Z)^2$ and the parallelogram identity. Take any maximizing diagonal triple $(X,Y,Y)$ of degrees $4,10,10$ and phase it so $[XY^2]=\lambda>0$. Let $F=\lambda^2=R F_0$. In each slot the functional with the other entries fixed is $\lambda$ times inner product against that maximizing vector, by Cauchy–Schwarz. In particular
$$
 F=\|XY\|^2=\|Y^2\|^2,\qquad \rho_X+2\rho_Y=I .
$$
The last identity follows by applying the functionals to the projections onto occupation of one orbital in turn; each volume term uses the given orbital exactly once. As $\rho_Y\le I/2$ and $\operatorname{Tr}\rho_Y=10$, we have $p_1\le5$. By (5), now with $S_0=F$,
$$
 S_2/F\le\frac{17421}{2158}+
 \frac{16793/166+(5/6)(16071/11039)}{RF_0}
 <\frac{81}{10}+\frac{77}{5R}.
 \tag{8}
$$

## Two-particle tests and the endpoint

Take an orthonormal Takagi basis of the symmetric split $X_2$, so $X_2\bar g=s g$ with $s\ge0$ (see [E]). For each such $g$ put
$$
 x=s^2=\|L_g^*X\|^2,\qquad y=\|L_g^*Y\|^2,\qquad
 t=\operatorname{Tr}(\rho_g\rho_X),\qquad a=\|gX\|^2=1+x-t.
$$
By [R, Lemma 5.7] put $g$ in orbital pair coordinates with nonnegative coefficients $r_i$, $\sum r_i^2=1$. Then
$$
 2x/11\le t,\qquad
 x=|\langle g^2,X\rangle|^2\le\|g^2\|^2=2(1-\sum r_i^4)\le11/6 .
$$
For the first bound each output determinant of $L_g^*X$ touches at least one orbital pair. Cauchy–Schwarz over at most eleven possible removed pairs gives $x\le11\sum_i r_i^2 n_i$, with $n_i$ the joint occupation of pair $i$ in $X$. Each individual occupation dominates the joint one, so the sum is at most $t/2$.

By the $Y$ functional on $gW$ for unit eight-forms $W$ and by (7),
$$
 Fy=\|(gX)Y\|^2\le F_{345} a,\qquad
 y\le L a,\qquad L=\frac{21R-1}{6R+9}.
$$
Let $z=s/\sqrt{11R/6}$, so $x=11R z^2/6$. The $X$ functional on $g^2$, the split formula and Yang's theorem [R, Theorem 5.5] for two of twelve (trace $66$) give
$$
 \frac72 Rz=\lambda s=|[(gY)^2]|\le\|gY\|^2=t/2+y
 \le \min\{7/2,t/2+L(1+x-t)\}.
 \tag{9}
$$
Thus $0\le z\le1/R$, $t\le1+x$ and
$$
 t\le T=\frac{L(1+x)-(7/2)Rz}{L-1/2}.
$$
Using $t\ge2x/11$,
$$
 0\le (L-1/2)(T-2x/11)
   =R(3L/2+1/6)(z-1/R)(z-z_*),\qquad z_*=\frac{2(21R-1)}{65R}.
$$
By $R<6/5$ we have $z_*<1/R$. Each direction therefore has $z=1/R$ or $z\le z_*$.

If the endpoint $z=1/R$ occurs, $\|gY\|^2=7/2$. The normalized twelve-form $gY/\|gY\|$ attains the top two-body eigenvalue, so is paired by [R]. In a basis making it $P_6$ up to phase, $g,Y$ must maximize $|[P_6\,gY]|$. Its top bilinear singular value is simple on the paired lines by the paired-level calculation [A, Distance to a paired power] with twelve pairs: the first squared relative factor is $1\cdot5/(11\cdot7)$, subsequent factors decrease, and unmatched levels vanish. Thus $Y$ is $P_5$ up to phase. The $X$ functional then forces a phased $P_2$ by complementing $Y^2$. We obtain $R=1$, hence $Q=1$ by (7).

## A lower bound in the small branch

Assume instead $z\le z_*$ throughout this basis. Write $T_i=\operatorname{Tr}(R_i(X)R_i(Y))$, $B=T_4=\|L_X^*Y\|^2\le F_{237}\le D$ by duality with six-forms. We use
$$
 16B\le18T_3,\qquad T_2\ge F-1+T_1-B/9 .
$$
Indeed put $u=L_X^*Y$ and $v_i=L_{\iota_i X}^*Y$ with $\iota_i$ orbital removal. Then $T_3=\sum_i\|v_i\|^2$ by the columns of $X_3$, and $\sum_i\iota_i v_i=-4u$ by $\sum_i(\iota_i X)e_i=-4X$. Pair with $u$ and use $\sum_i\|e_i u\|^2=18B$ for the first bound. The second follows from $F=1-T_1+T_2-T_3+B$.

In the Takagi basis $R_2(X)g=xg$, so
$$
 \sum xy=T_2,\qquad \sum xt=3\operatorname{Tr}\rho_X^2,\qquad
 T_1=2-\tfrac16\sum xt,\qquad
 \sum x=6,\quad\sum y=45,\quad\sum a=190 .
$$
Indeed a given occupied orbital has three partners in a four-subset; $T_1$ uses $2\rho_Y=I-\rho_X$. The last sums count two-index removals and insertions.

We also have $\sum x/t\le18$ with $0/0=0$. Indeed let $J$ be the sum of the two orbital actions of $\rho_X$ on two-forms, with $\langle g,Jg\rangle=t$. By Cauchy–Schwarz in each eigenvector of $R_2(X)$, for $\delta>0$,
$$
 \sum\frac{x}{t+\delta}\le\operatorname{Tr}(R_2(X)(J+\delta I)^{-1})
 =\sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}\le\frac{3\cdot24}{4}.
$$
The latter symbols are now joint and single occupations in an orbital eigenbasis of $\rho_X$. Use $4/(n_i+n_j)\le1/n_i+1/n_j$ on positive arguments and $\sum_{j\ne i}p_{ij}=3n_i$, omitting zero occupations. Send $\delta$ to zero.

Take $h_g=L_g^*Y$. The $Y$ functional tested on $g h_g$ gives $\lambda y\le\sqrt a\|h_gY\|$, whence for $w=(5/2)x+1/6$ we have $2wy-w^2a\le\|h_gY\|^2/F$ including $a=0$. By (4), summing and using the lower bound on $T_2$ gives
$$
 \begin{aligned}
 S_2/F&\ge 5T_2+15-190/36-\sum x(25x/4+5/6)a\\
 &\ge 5(F+1-D/9)+15-190/36
 -\sum x\left[(25x/4+5/6)a+5t/6\right].
 \end{aligned}
$$
Set
$$
 A=(25x/4+5/6)(1+x),\qquad G(t)=t(A-25xt/4).
$$
The subtracted sum is $\sum(x/t)G(t)$, again with zero contribution at $t=0$ since $x=0$ then. Thus it suffices to show throughout the small branch
$$
 18G(t)<J_0(R)=5(R F_0+1-D/9)+15-190/36-81/10-77/(5R).
 \tag{10}
$$
Indeed $J_0(R)>0$ for $R\ge1$ and $\sum x/t\le18$, so this contradicts (8).

## Polynomial verification of (10)

We use $1\le R\le6/5$. For $0\le z\le1/5$, $x\le11/125$, so $G$ is increasing up to $1+x$ since $25x/4<5/6$. Then
$$
 G(t)\le G(1+x)=(5/6)(1+x)^2<1,\qquad J_0(R)\ge J_0(1)>18.
$$
For $1/5\le z\le z_*$ we verify $G'(T)>0$ and $J_0(R)>18G(T)$. Since $G$ is concave and $t\le T$, this proves (10). Substitute
$$
 R=1+v/5,\qquad z=1/5+w(29R-2)/(65R),\qquad 0\le v,w\le1.
$$
Using $x=11Rz^2/6$, the following are polynomials in $v,w$. The last two columns give a bidegree bound and the minimum Bernstein coefficient at that bidegree:
$$
\begin{array}{c|c|c}
 \text{polynomial}&(n,m)&\text{minimum}\\\hline
 R^2(36R-11)(A-25xT/2)&(5,4)&3493/240\\
 R^3(36R-11)^2(J_0(R)-18G(T))&(8,6)&4991694205/130066794
\end{array}
$$

For clarity these are two finite expansions on the whole square. For a polynomial $\sum c_{ij} v^i w^j$ the entries are
$$
 B_{ab}=\sum_{i\le a,j\le b} c_{ij}
 \frac{\binom ai\binom bj}{\binom ni\binom mj}
 \quad(0\le a\le n,\ 0\le b\le m).
$$
Binomial expansion gives the polynomial as their weighted sum with weights
$\binom na v^a(1-v)^{n-a}\binom mb w^b(1-w)^{m-b}$, nonnegative and summing to one. Both prefactors in the table are positive. The accompanying verify255.py checks all 93 coefficients independently by exact interpolation, as well as the moment identity and constants. The additional check255.py is a consistency test on complex examples, not a proof by sampling.

# Conclusion and sources

The small branch is impossible under (7), so every diagonal maximizer is paired, with $R=Q=1$. For an arbitrary maximizing triple polarization gives a diagonal maximizer with the same $X$. Holding its paired $P_2$ fixed, the first relative factor for the two ten-forms is $5/7$ and subsequent factors decrease by the same paired-level formula. Hence the top singular value is simple on the $P_5$ line and both inputs are paired in this basis. Since $R=Q=1$ gives equality in (1), the implication just proved establishes (1) and the stated equality classification.

* [Qn] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157), [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, preceding papers in [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [C] [Projection recurrence](https://github.com/DelicateNorman/pc-90157/blob/c1294a08174526abd5658ea7388e0aceb3b7fcac/compare22.pdf), [A] [Sharp 22-orbital results, contractions and shifted squares](https://github.com/DelicateNorman/pc-90157/blob/c1294a08174526abd5658ea7388e0aceb3b7fcac/sharp22.pdf), [B] [Lift calculations in 24 orbitals](https://github.com/DelicateNorman/pc-90157/blob/c1294a08174526abd5658ea7388e0aceb3b7fcac/balanced24.pdf), [E] [Four-form symmetric splits](https://github.com/DelicateNorman/pc-90157/blob/c1294a08174526abd5658ea7388e0aceb3b7fcac/extension.pdf). The new ingredient in (5) is combining the two-copy projection with the lift decomposition.
