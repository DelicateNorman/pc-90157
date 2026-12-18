---
title: "A vanishing projection, a cubic spectral bound and sharp Yang pairing in 44 and 46 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional extension"
---

# Theorem

Take $m=22,23$, $N=2m$. On $\mathbb C^N$ use ordinary exterior products, increasing determinants orthonormal and the inner product linear in the second argument. For positive $i,j,k$ of sum $m$ put
$$
 F_{ijk}=\max |[ABC]|^2,\qquad
 f_{ijk}=\frac{\binom{i+j}i\binom{i+k}i}{\binom mi}
$$
on arbitrary unit complex forms of degrees $2i,2j,2k$. Brackets extract the coefficient of unit volume.

**Theorem.** $F_{ijk}=f_{ijk}$ in both dimensions for every such triple. The maximizers are precisely $P_i,P_j,P_k$ in a common orthonormal basis up to individual phases, where
$$
 P_l=\omega^l/\left(l!\sqrt{\binom ml}\right),\qquad
 \omega=\sum_{j=1}^m e_{2j-1}e_{2j}.
$$
As in [A], by signed conjugate complementation $*$ in one slot and singular value maximization in the other two, this is the sharp largest eigenvalue in [Q] at trace $\binom{2(i+j)}{2i}$, with optimizing states exactly the unitary and phase orbit of $P_{i+j}$. Some values with distinct traces over permutations are
$$
\begin{array}{c|c|c|rrr}
 N&(i,j,k)&F_{ijk}&\multicolumn{3}{c}{\text{traces}}\\\hline
44&(7,7,8)&83655/646&40116600&145422675&\\
46&(6,7,10)&59488/437&9657700&225792840&1391975640\\
46&(7,7,9)&1189760/7429&40116600&471435600&\\
46&(7,8,8)&1254825/7429&145422675&601080390&
\end{array}
$$
The last row is already known by [D] at $k=8$ in its notation. Together with [A] this settles all even cuts through 46 orbitals. It leaves the unrestricted dimension question open.

# Comparison

We extend [A] with two additional rows, one from the derivative of an exterior cube and the other from large eigenvalues of two-form creation. The previous proof [A] and the integer data **cross46.json** are parts of the verification.

Use the comparison of [A] at each $m$ separately. Counting gives all ratios $F_{ijk}/f_{ijk}\ge1$. Include zero slots with both values one. Slots of half-degree one and pairs of half-degree two are settled by [R] and [E]. No all-equal triple occurs. Omit $(7,8,8)$ as above. Thus test
$$
 i+j+k=m,\quad 2\le i\le j\le k,\quad j\ge3,\qquad
 (i,j,k)\ne(7,8,8).
$$
Suppose a tested triple has largest ratio and a nonpaired maximizing triple. Use identical inputs at repeated degrees by polarization as in [A]: if the resulting diagonal maximizer were paired, simplicity of the top pairing direction at the fixed paired slot would force the original maximum paired.

Use actual degrees $a,b,c$ for the slots, $X_a$ for a degree-$a$ input, $F=F_{ijk}$, $f=f_{ijk}$, $R=F/f$. Let $L_g$ be left multiplication, $\iota_g=L_g^*$ and $R_s(X)=X_s X_s^*$ in the increasing split of [A], $\rho_X=R_1(X)$. By norming at the maximum, after fixing positive volume, $*(X_a X_c)=\sqrt F\,X_b$ when these are the three positions. Equations (2)–(8) of [A] apply in these dimensions: their derivations use general $m$, with the constants checked separately for each test. We use **M** through order 16 rather than 12, always with $s\le\min(a,N-a)$ on each index. The divided lifts in [A, (4)] therefore stay on their strings.

# An exact zero when the smaller degree repeats

Let the inputs be $X,X,Y$ of degrees $a,a,b$ with $a<b$. For $T_s(a,b)=\operatorname{Tr}(R_s(X)R_s(Y))$, we claim
$$
 T_{a-1}(a,b)=\frac a3 T_a(a,b).
 \tag{1}
$$
Indeed $T_a=\|\iota_X Y\|^2$ and $T_{a-1}=\sum_l\|\iota_{\iota_{e_l}X} Y\|^2$ by summing over split columns. Since $Y=*(X^2)/\sqrt F$, these give
$$
 F T_a=\|X^3\|^2,\qquad
 F T_{a-1}=\sum_l\|(\iota_{e_l} X)X^2\|^2
 =\tfrac19\sum_l\|\iota_{e_l}(X^3)\|^2
 =\tfrac{3a}{9}\|X^3\|^2 .
$$
Here the product rule has three equal terms because $a$ is even, and the last sum counts occupied orbitals. This does not divide by $\|X^3\|$. Since $N+a-b=3a$, the **trans** row $Q_{a-1}(a,b)$ of [A, (5)] is exactly zero. The term **zero** $a$ uses that row with a signed multiplier.

# A bound for 14-forms in 46 orbitals

For the two tests $(7,7,9)$ and $(6,7,10)$ let $X=X_{14}$ and
$$
 D=R_2(*X),\qquad d_1\ge d_2\ge\cdots\ge0
$$
be the operator representing $\|gX\|^2$ and its eigenvalues. Put $h=47/100$ and use $H=5288/1000$ for the first test, $5348/1000$ for the second. We prove
$$
 d_1\le H,\qquad
 \operatorname{Tr}\big((D-hI)^2(3I-D)\big)+(H-h)^2(H-3)\ge0 .
 \tag{2}
$$
The second inequality is row **lost** $14$. The first is used to prove it, even where the earlier row **dc** retains a looser bound.

## Largest eigenvalue

For $(6,7,10)$ the bound is the creation parameter in the data, verified by the cap tests of [A]. For $(7,7,9)$ we sharpen the bound using repetition, as in [S, A stronger diagonal exclusion].

Let $P$ be the largest squared overlap of $X$ with $P_7$ and assume $P\ge9/50$. Take a nearest fixed-volume basis and phases giving $\langle P_7,X\rangle=\sqrt P$ and positive triple volume. The case $P=1$ would force pairing. Let $w$ be the fraction of $1-P$ in the first nonconstant level of the paired decomposition in [A]. Nearest-point orthogonality at this one input puts that component in the negative real eigenspace of the primitive bracket, so pairing it with itself gives minus its squared norm. This uses the same tangent calculation as [A], now with no sum over positions.

Write $\lambda=\sqrt R,\ q=\langle P_9,Y\rangle,\ x=\lambda\operatorname{Re}q$ for the single input $Y$ of degree 18. Testing the $Y$ and $X$ functionals at their paired powers gives
$$
\begin{aligned}
 x&\le B=P+(1-P)b,\quad b=(1-w)7/40-7w/16,\\
 P|\lambda-q|^2&\le v(1-P)(1-|q|^2),\quad
 v=(9/32)\big(w+(1-w)48/195\big).
\end{aligned}
$$
The repeated level factors are $7/16,7/40$ at the first two positive levels. The mixed squared factors are $9/32$ and $(9/32)(48/195)$; use Cauchy–Schwarz with the weights on $X$, since later factors decrease.

We have $x^2<R$ since equality would force $q=\lambda$ and $x\ge1>B$. Hence
$$
 v(1-P)\ge P\frac{(R-x)^2}{R-x^2}
 \ge P\frac{(R-B)^2}{R-B^2}\ge P\frac{1-B}{1+B}.
$$
The fraction decreases in $x<1$ on the relevant interval and increases in $R\ge1$ at $B>-1/2$. Substituting $B$ gives $P(1-b)(1-v)\le v(1+b)$. At $P=9/50$ already, left minus right is a quadratic in $w$ with positive constant $14787/260000$ and negative discriminant. Thus $P<9/50$.

Apply the empty-pair estimate [A, (6)–(8)] with $k=7$, $m=23$, squared overlap bound $9/50$ and proposed cap $H=5288/1000$. Explicitly
$$
 L_*^2=(105+23\cdot9/50)/H,\qquad J_*^2=7(1-H/8)
$$
satisfy $256J_*^2\le49L_*^2$ and $L_*^2 J_*^2<49$, proving $d_1\le H$.

## An eigenvector in one pair of coordinates

The following estimates through (5) hold for any unit 14-form $X$ in 46 orbitals. For a unit eigenvector $g$ of $D$ at $d\ge3$, we claim $\rho_g\preceq(11/100)I$. In paired coordinates write $g=rP_0+v$ at any pair $P_0$ with coefficient $r\ge0$. Let $U=*X$ of degree 32, $Z=\iota_{P_0}U$, $z=\|Z\|^2$, and $Y$ the part avoiding both indices. From the eigenvector equation,
$$
 (d-z)r=\langle Y,vZ\rangle,\qquad
 d^2r^2\le z\big(d-\|\iota_v Z\|^2\big).
$$
For the second inequality compare $\iota_g U$ with $Z$: its part containing the pair has squared norm $\|\iota_v Z\|^2$. If $z=0$ or $z=1$ the two equations give $r=0$. Otherwise $\|Y\|^2\le1-z$.

For an orbital matrix $K$ write $\Gamma(K)=\sum K_{ij}L_{e_i}\iota_{e_j}$. On the remaining 22 pairs each output of removal from $Z$ has degree 28 and hence permits at most eight choices of pair. Cauchy–Schwarz gives $\|\iota_v Z\|^2\le4\langle Z,\Gamma(\rho_v)Z\rangle$. By $[\iota_v,L_v]=\|v\|^2 I-\Gamma(\rho_v)$,
$$
 \frac{(d-z)^2 r^2}{1-z}\le\|vZ\|^2
 \le (1-r^2)z+\tfrac34(d-d^2r^2/z).
$$

Thus $r^2\le11/100$. Indeed after clearing $400z(1-z)$ the required sign is
$$
 (33+11z)(d-3)^2+(212z^2-234z+198)(d-3)+400z^3+280z^2-801z+297>0 .
$$
The linear coefficient in $d-3$ has negative discriminant as a quadratic in $z$. Expand the final cubic at $3/5$: the quadratic remainder coefficient is $760+400z\ge760$ (i.e. $280+800\cdot3/5+400z$). Replacing it by 760 gives a quadratic with negative discriminant. This proves the claim since the eigenvalues of $\rho_g$ are the squared pair coefficients, each twice.

## Two and four directions

We show
$$
 d_2\ge3\ \Longrightarrow\ d_1+d_2<8,\qquad d_4<3 .
 \tag{3}
$$
Let $s=2$ or 4. If the corresponding statement fails, the first $s$ eigenvectors $g_i$ all have eigenvalue at least 3, and the sum of those eigenvalues is at least $4+2s$. Write $E=\sum_{i=1}^s\rho_{g_i}$, $e=11s/100$, $t=\operatorname{Tr}(E\rho_X)$. Then $E\preceq eI$, $0\le t\le2s$. By the split identity
$$
 \sum_i\|\iota_{g_i}X\|^2=\sum_i d_i-s+t\ge4+s+t ,
 \tag{4}
$$
where only these $s$ directions are summed. In particular we do not need uniform orbital occupations.

We give the specialization of [B, Two, three and four directions]. Set $A_i=\iota_{g_i}$. For a form $W$ of degree $p=13$ or 14, take all ordered words $I$ in these $s$ operators of length $r$, including the empty word at zero. Put
$$
 W_I=A_{i_1}\cdots A_{i_r}W,\quad T_r(W)=\sum_I\|W_I\|^2,\quad
 E_r(W)=\sum_I\langle W_I,\Gamma(E) W_I\rangle .
$$
These word sums are distinct from the two-input traces of (1). For $1\le r\le\lfloor p/2\rfloor$,
$$
 T_r^2\le T_{r-1}\big(T_r+c_r T_{r+1}+E_r/r\big),\qquad
 c_r=1-\frac{2(r+1)}{r(17+r)}>0.
 \tag{5}
$$

To recall the argument, let $G_i$ be the skew coefficient matrix of $g_i$, so $G_iG_i^*=\rho_{g_i}$. Apply Cauchy–Schwarz with $\sum_i A_i^*A_i$ to words of length $r-1$. Commuting with $[A_i,A_j^*]=\delta_{ij}I-\Gamma(G_jG_i^*)$ gives
$$
 T_r^2\le T_{r-1}(T_r+T_{r+1}-D_r),\qquad
 D_r=\sum_{|I|=r-1}\sum_{i,j}\langle A_iW_I,\Gamma(G_jG_i^*) A_jW_I\rangle .
$$
For $\xi$ uniform on the unit complex sphere in $s$ dimensions put $g=\sum_i \xi_i g_i$, $A=\iota_g$. The two marked coordinates of $\rho_g$ are paired together or to the two words in the spherical moment formula, yielding
$$
 \mathbb E\langle A^r W,\Gamma(\rho_g) A^rW\rangle
 =\frac{r!}{(s)_{r+1}}(E_r+rD_r),\qquad
 \mathbb E\|A^{r+1}W\|^2=\frac{(r+1)!}{(s)_{r+1}}T_{r+1}.
$$
Here $(s)_j$ is the rising factorial. Indeed each matching of the $j$ coordinates with their conjugates contributes its Kronecker deltas divided by $(s)_j$ by the independent phases and uniform simplex of squared moduli. Removals commute in even degree. In removing from $A^rW$ there are at most $23-\lceil p/2\rceil+r+1=17+r$ eligible pairs per output. Thus the second expectation is at most $(17+r)/2$ times the first by Cauchy–Schwarz, proving (5).

Since $E_r(W)\le(p-2r)eT_r(W)$, backward induction gives $T_r\le B_{p,r}T_{r-1}$, with
$$
 B_{p,\lfloor p/2\rfloor+1}=0,\qquad
 B_{p,r}=1+c_r B_{p,r+1}+(p-2r)e/r .
$$
For $W=X$, decompose $E=\sum_j v_j v_j^*$. By commutation $E_r(X)=\sum_j T_r(\iota_{v_j}X)\le t\prod_{u=1}^r B_{13,u}$. At any positive lower bounds $y_r$ on $T_r/T_{r-1}$ one has $T_r\ge\prod_{u=1}^r y_u$ since $T_0=1$. Thus (4)–(5) give the following rational contradiction. On each of the sixteen closed intervals $[js/8,(j+1)s/8]$, $0\le j<16$, for $t$ use
$$
 y_1=4+s+js/8,\qquad
 y_{r+1}=\left(y_r-1-\frac{(j+1)s}{8r}
 \prod_{u=1}^r\frac{B_{13,u}}{y_u}\right)/c_r,\quad r=1,2.
$$
All $y_1,y_2$ are positive and the smallest $y_3-B_{14,3}$ exceeds $36/1000$ for $s=2$ and $512/1000$ for $s=4$. Hence (3).

## From counts to the cubic

Let $p(x)=(x-h)^2(x-3)$ for $x\ge3$; this is increasing and convex. At most three eigenvalues exceed 3. If only one does, the sum of their costs is at most $p(H)$. Otherwise put $x=d_1$. For $x\le4$ their sum is at most $3p(4)$. For $4\le x\le5$, (3) gives at most $p(x)+2p(8-x)$, bounded by $\max(3p(4),p(5))$ by convexity. Larger $x$ is impossible with $d_2\ge3$. Both endpoint values are below $p(5288/1000)$, proving (2) since smaller eigenvalues give nonnegative contributions to its trace.

# Final calculation

Use **cross46.json** with the row definitions and sign instructions in [A]. In detail, each key is a tested sorted triple joined by hyphens. Its value is the ten-integer parameter array followed by a list of terms. Divide parameters by 1000. The rows **one**, **f**, **F**, **trans**, **tr**, **M**, **P**, **pos**, **dc**, **uc**, **us**, **ds**, **move**, **inv** are unchanged, with the order range for **M** extended as above. We have the same dimension restriction on each string. There are two additions:

* **zero** $a$ is $Q_{a-1}(a,b)$ of [A, (5)] when the degrees are $a,a,b$ with $a<b$. This term can have either sign of multiplier by (1).
* **lost** $14$ is the left side of the second inequality in (2), with a nonnegative multiplier. Use the shared cubic coordinates of [A]. Namely in its basis of operators $E$, write $D=I-2H_{14}+U_{14}$. The respective coefficient vectors in the two tests are $(1,1,0,-2)$ at $(7,7,9)$ and $(1,0,1,0,0,-2)$ at $(6,7,10)$. The additive scalar multiplies the constant column. We never assume the operators commute.

Check all overlap and cap parameters, and strict positivity of the pivots of each symmetric multiplier encoded by its upper triangle in row order. Check nonnegativity of scalar multipliers except on **one**, **f**, **zero**. Sum the scalar rows and matrix trace pairings with the listed multipliers. Every formal cubic coefficient cancels. The constant plus the sum of the maxima of the coefficients in each normalized weight block is an upper bound $B$. With unscaled multipliers the counts and the floor of the minimum $-B/10^{15}$ are
$$
\begin{array}{c|r|r|r|r|r}
 N&\text{tests}&\text{terms}&\text{cubics}&\text{weights}&\text{floor}\\\hline
 44&29&3071&815&1270&733435\\
 46&31&3448&910&1443&43550
\end{array}
$$
These negative upper bounds contradict the nonnegative sum in each test. If a largest ratio were above one it would occur at a tested triple with a nonpaired maximum. Hence all ratios are one, and the tests now exclude every nonpaired maximizer for the tested triples. This proves the theorem.

The file verify46.py calls the extended verifycross.py using only standard-library fractions for the signs. The independent replay46.py uses replaycross.py, the explicit two-trace identity and polynomial division instead of collecting individual cubic coefficients. It checks all weight columns up to block normalization. The check46.py controls include direct complex exterior cubes, paired traces and exact real-root tests over the entire occupation interval. No numerical optimization is used for verification.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [earlier materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f): [A] [Rectangular projections through 42 orbitals](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/cross42.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/extension.pdf); [D] [One-orbital descent](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/descent.pdf); [S] [Sharp cuts in 26 orbitals](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/sharp26.pdf); [B] [Balanced case in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/balanced54.pdf). The coordinate estimate adapts [the 72-orbital argument](https://github.com/DelicateNorman/pc-90157/blob/f9c75fb3da3a28e7ce5d91d530d9599bd211e58f/balanced72.pdf) without assuming uniform occupations.
