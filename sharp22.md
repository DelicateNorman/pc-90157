---
title: "Yang pairing for every even cut in 22 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional partial result"
---

# Theorem and comparison argument

For unit complex forms of degrees $2a,2b,2c$ in $V=\mathbb C^{22}$, with $a+b+c=11$, let $F_{abc}$ denote the maximum of $|[XYZ]|^2$. Use ordinary exterior products, brackets for the coefficient of a unit volume vector, ordered determinants orthonormal and inner product linear in the second argument. Let $P_j$ be the normalized $j$-th power of $\omega=\sum_{i=1}^{11} e_{2i-1}e_{2i}$ in a common orthonormal basis:
$$
 P_j=\omega^j/\left(j!\sqrt{\binom{11}j}\right).
$$
Counting partitions gives the trial value $f_{abc}=|[P_aP_bP_c]|^2=\binom{a+b}a\binom{11-b}a/\binom{11}a$.

**Theorem.** In the four remaining cases in 22 orbitals we have
$$
 F_{335}=\frac{224}{33},\qquad F_{344}=\frac{245}{33},\qquad
 F_{245}=\frac{63}{11},\qquad F_{236}=\frac{56}{11}.
$$
These are $f_{abc}$. All maximizing triples are $(P_a,P_b,P_c)$ up to a common unitary and independent phases. There is no restriction on the competitors.

In [Q] take $(a,b,c)=(k,n-k,11-n)$, allowing any permutation of the triples. Signed conjugate complementation of the last slot identifies the maximum with the sharp largest eigenvalue at trace $\binom{2n}{2k}$: the volume coefficient becomes the pairing of the first two factors with the physical state, so optimizing them gives the largest singular value of its split. Complementation takes $P_c$ to $P_n$ up to phase, giving the pure-state equality cases. In particular the optimum for the squared singular value is $F_{abc}$. Every other positive triple of sum eleven has an entry one (Yang [R]) or two entries two (the four-form theorem [E]).

Here is the logic of the proof. Write $r_{abc}=F_{abc}/f_{abc}\ge1$. We use the **preceding comparison** [C]:
$$
 r_{335}\ge r_{344}\quad\Longrightarrow\quad r_{335}=r_{344}=1
 \quad\text{and all maximizers for }335\text{ are paired}.
$$
Thus $r_{335}\le r_{344}$ unconditionally: strict excess is impossible. We also use $F_{245}\le221/33$ and $F_{236}\le680/121$ from [C, (1)]. Below we prove:

1. If $r_{344}\ge r_{245}$ then $r_{344}=1$ with paired equality.
2. If $r_{245}\ge r_{344}$ then $r_{245}=1$ with paired equality.
3. If $r_{335}=1$ then $r_{236}=1$ with paired equality.

The first two implications force $\max(r_{344},r_{245})=1$. **Both** hypotheses then hold, so both equality classifications apply. Now $r_{335}=1$ and the hypothesis of [C] holds, giving its equality cases too. Finally use the third implication. In particular, the first two steps do not assume that $335$ has been settled.

# Common identities

Let $L_g$ multiply by $g$, $R_j(A)=A_jA_j^*$ for the split $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ with $|I|=j$, $|J|=\deg A-j$ and increasing indices. Put $\rho_A=R_1(A)$. We use
$$
 \langle g,R_j(A)g\rangle=\|L_g^*A\|^2,\qquad
 \|AB\|^2=\sum_{i=0}^{\min(\deg A,\deg B)}(-1)^i
 \operatorname{Tr}(R_i(A)R_i(B)).
 \tag{1}
$$
Here $g$ has degree $j$, $R_0(A)=\|A\|^2$ and the second formula is the determinant expansion [S, (1)]. For $h_g=L_g^*A$ and any orthonormal basis of two-forms,
$$
 \sum_g R_j(h_g)=\binom{\deg A-j}2 R_j(A)\quad (j\le\deg A-2).
 \tag{2}
$$
Indeed the sum is invariant under unitary mixing since removal is antilinear in $g$. For the determinant basis one counts choices of two removed indices in the complementary split column; sorting signs in the column cancel.

At any maximizer phased so $[XYZ]=\lambda=\sqrt F>0$, the functional in each slot is $\lambda$ times inner product with the maximizing input in the first argument, by Cauchy–Schwarz. In particular $F=\|XY\|^2$, and similarly under permutations. Applying the functionals to the projections onto occupation of any given orbital counts each volume term once when summed over the three slots. Hence
$$
 \rho_X+\rho_Y+\rho_Z=I .
 \tag{3}
$$
For removal of a unit two-form from a unit $2j$-form or multiplication of a unit $(2j-2)$-form by a unit two-form, the squared norm is at most $j(12-j)/11$ by [R, Theorem 5.5] and duality. This includes the trace factor $\binom{2j}2$.

# Two eight-forms: the first implication

Let $F=F_{344}$, $F_0=245/33$. The assumption is $F_{245}\le(27/35)F$. For fixed $X$ of degree six the maximum over the eight-forms can be taken on the diagonal, by $4YZ=(Y+Z)^2-(Y-Z)^2$ and the parallelogram identity. Take any maximizing $(X,Y,Y)$; then $\rho_X+2\rho_Y=I$.

## Distance to a paired power

We specialize the nearest-pair argument [T, (2)–(3)] to this dimension, giving details for the signs and constants. Use a basis giving maximum squared overlap $P=|\langle P_4,Y\rangle|^2$ and rephase to have $Y=\sqrt P P_4+H$ with $H\perp P_4$. We claim
$$
 P=1\quad\text{or}\quad P<1/4 .
 \tag{4}
$$
For multiplication $L$ by $\omega$, $[L^*,L]=11-d$ in degree $d$. Thus the isometric level maps in degree $2i$ are
$$
 p\longmapsto L^{i-l}p/\left((i-l)!\sqrt{\binom{11-2l}{i-l}}\right),
 \qquad L^*p=0,\quad \deg p=2l,\quad 0\le l\le\min(i,11-i).
$$
As in [T], the commutator gives the norm by successive lowering and the orthogonal splitting follows recursively from $\operatorname{ran}L\perp\ker L^*$. With a fixed paired third slot and volume oriented to this basis, the bilinear form divided by $\sqrt{F_0}$ vanishes between unequal levels and on equal levels is
$$
 R_{ij,l}\left[p q\frac{\omega^{11-2l}}{(11-2l)!}\right],\qquad
 R_{ij,l}^2=\prod_{s=0}^{l-1}\frac{(i-s)(j-s)}{(11-i-s)(11-j-s)} .
$$
Here $i,j$ are the other half-degrees, $R_{ij,l}>0$. Indeed moving all powers of $\omega$ to the factor of higher primitive degree exceeds its string length on unequal levels; on equal levels the rise to the top of the string with the indicated factorial is isometric, and substitution gives the factor. The bracket is a unitary symmetric bilinear form by complementary pairing.

When $P\ge1/4$, for the level-one component of $H$ represented by $p$, the bracket on $(p,p)$ is $-\|p\|^2$. To recall why, on primitive two-forms the real part of this unitary symmetric form has two real eigenspaces of dimensions $\binom{22}2-1=230$ with signs $+,-$ (unitary congruence to the identity). The tangent to the $SU(22)$ orbit of $\omega$ lies in the positive space. Indeed $v=\omega'(0)$ has $\langle\omega,v\rangle=0$ by tracelessness, and differentiating $[\omega(t)^{11}]/11!$ and the constant norm twice gives
$\operatorname{Re}[v^2\omega^9/9!]=-\operatorname{Re}\langle\omega,\omega''(0)\rangle=\|v\|^2$.
The stabilizer calculation of [T] gives a skew-Hermitian and a complex symmetric block of size eleven, dimension $121+132$, leaving $483-253=230$ tangent directions. Differentiating the paired power gives the same tangent via the level-one map up to a real factor. Maximality of the overlap gives real orthogonality to it, proving the sign.

Suppose $1/4\le P<1$, put $w=\|p\|^2/(1-P)$, $Q=|\langle P_3,X\rangle|$. The first two positive levels give
$$
 R_{44,1}=4/7,\quad R_{44,2}=2/7,\quad
 R_{43,1}^2=3/14,\quad R_{43,2}^2=3/98
$$
and higher levels are smaller. Test the $X,Y$ slot functionals on $P_3,P_4$, respectively, and use $\lambda\ge\sqrt{F_0}$. By the sign above and Cauchy–Schwarz across levels,
$$
 \begin{aligned}
 Q&\le|P-4w(1-P)/7|+2(1-w)(1-P)/7,\\
 \sqrt P&\le\sqrt P Q+\sqrt{r(1-P)(1-Q^2)},\qquad r=3(1+6w)/98 .
 \end{aligned}
$$
Consequently $Q<1$ and $P(1-Q)\le r(1-P)(1+Q)$. For nonnegative argument of the absolute value, $Q\le P+c(1-P)$ with $c=(2-6w)/7$, requiring $P(1-c)(1-r)\le r(1+c)$. But
$$
 (1-c)(1-r)-4r(1+c)=(324w^2-96w+367)/686>0 .
$$
Otherwise $Q\le4(1-P)/7-P\le5/28$ and even at $P=1/4,Q=5/28,r=3/14$ the inequality for $P(1-Q)$ fails by $25/1568$. This proves (4).

## Directional estimates

Suppose now $P<1/4$. Use an orthonormal eigenbasis $g$ of $R_2(Y)$, writing
$$
 u=\|L_g^*Y\|^2,\quad t=\operatorname{Tr}(\rho_g\rho_Y),\quad
 z=\|L_g^*X\|^2,\quad d=\|gX\|^2=2t-1+z
$$
by (1), (3). We have $0\le u\le32/11$ and
$$
 d\ge2t-1,\qquad d\le8-7t,\qquad
 d\le(43t+27u-8)/35,\qquad
 u+d\le171/(16u)+3t/2\quad(u>0).
 \tag{5}
$$
For the third inequality norm the $X$ functional on inputs $gW$ for unit four-forms $W$. By the comparison hypothesis,
$$
 Fz=\|Y(gY)\|^2\le F_{245}\|gY\|^2\le (27/35)F(1-t+u).
$$
For the others, use paired coordinates for $g=\sum_i r_i e_{2i-1}e_{2i}$ with $r_i\ge0$, $\sum r_i^2=1$ [R, Lemma 5.7]. Each output determinant of $L_g^*X$ touches at least two pairs. Cauchy–Schwarz over at most nine possible removed pairs bounds $z$ by nine times the weighted sum of joint occupations with weights $r_i^2$, hence by $(9/2)\operatorname{Tr}(\rho_g\rho_X)=9(1-t)$.

For the last bound in (5), put $S=\sum r_i$. In these coordinates (not necessarily nearest), removal of $\omega/\sqrt{11}$ from $Y$ has squared norm at least $uS^2/11$ by retaining the eigenvector $g$. Its squared lowering factors on level $l$ are $(4-l)(8-l)/11$. The squared weight on level zero is at most $P$, so $u S^2\le21+11P\le95/4$.

Write $J=\sum r_i n_i$, where $n_i$ is the mean occupation of the two orbitals of pair $i$ in $Y$. By (3), $J\le S/2$. We recall the weighted removal estimate [T, (10)]. In a determinant drawn with probabilities given by the squared coefficients of a unit form $A$, let $W,V_0$ sum $r_i,r_i^2$ over its whole pairs. Then $\|L_g^*A\|^2\le\mathbb E[(S-W)W+V_0]$. Indeed apply weighted Cauchy–Schwarz for each output: the sum of eligible weights after removal of pair $i$ is at most $S-W+r_i$. The means of $W,V_0$ for $Y$ are at most $J,t/2$; for $X$ they are at most $S-2J,1-t$. By concavity,
$$
 u\le J(S-J)+t/2,\qquad d\le K(S-K)+t,\qquad K=\min(S-2J,S/2).
$$
The two quadratic terms sum to at most $7S^2/16$ when $J\le S/4$, and otherwise to $3SJ-5J^2\le9S^2/20$. This proves (5).

One further estimate uses the positive part $b_+=\max(b,0)$:
$$
 \sum_g(2u-d)_+\le32/11 .
 \tag{6}
$$
As in [S, (5)], average $\|(Y+\xi k)^2\|^2\le F\|Y+\xi k\|^4$ over the phase of $\xi$. Constant terms agree, so comparing the terms of order $|\xi|^2$ gives
$2\|Yk\|^2\le F(\|k\|^2+|\langle Y,k\rangle|^2)$.
For $k=gX$, the $Y$ slot functional gives $\|Yk\|^2=Fu$, and summing $|\langle Y,gX\rangle|^2$ gives $\|L_X^*Y\|^2\le\sup_{\|g\|=1}\|gX\|^2\le32/11$ for two-forms $g$.

## A sum over the eigenbasis

Set $p_j=\operatorname{Tr}(R_j(Y)^2)$, $v=p_1-32/11\ge0$. We use
$$
 \sum u=28,\quad \sum d=120,\quad\sum(t-8/11)=0,\quad
 \sum u(t-8/11)=7v .
$$
These count respectively removed pairs of indices, pairs inserted into a six-subset, and traces of the sum of the two orbital actions of $\rho_Y$ against the identity and $R_2(Y)$. In the last trace each occupied orbital has seven partners.

With $h_g=L_g^*Y$, test the $Y$ functional on $g h_g$. This gives $\lambda u=|[(gX)(h_gY)]|\le\sqrt d\|h_gY\|$, so $d=0$ forces $u=0$; set $u^2/d=0$ then. By (1)–(2) and $p_{8-j}=p_j$ by signed transposition,
$$
 \begin{aligned}
 F&=2-2p_1+2p_2-2p_3+p_4,\\
 F\sum u^2/d&\le\sum\|h_gY\|^2=28-21p_1+16p_2-13p_3+6p_4\\
 &=6F+16-9p_1+4p_2-p_3 .
 \end{aligned}
$$

As in [A, (8)–(9)], let $C$ remove a common orbital on the two sides of an operator, i.e. $C(B)=\sum_i \iota_i B\iota_i^*$ for $\iota_i=L_{e_i}^*$, and $D=C^*$ in the Hilbert–Schmidt inner product. Anticommutation gives $CD-DC=22-2j$ in degree $j$, and counting gives $C(R_j(Y))=(9-j)R_{j-1}(Y)$. Thus with $A_1=\rho_Y-4I/11$,
$$
 \begin{aligned}
 R_2(Y)&=(28/231)I+(7/20)D A_1+A_2,\\
 R_3(Y)&=(56/1540)I+(21/190)D^2 A_1/2+(6/18)D A_2+A_3
 \end{aligned}
$$
where $CA_i=0$ by applying $C$. Moving lifts across the inner product gives orthogonality and squared norms of $DA_1,D^2A_1/2,DA_2$ equal to $20v,190v,18\|A_2\|_{\rm HS}^2$. Hence
$$
 p_3\ge56^2/1540+(441/190)v+2(p_2-28^2/231-49v/20).
$$
Since $\sum u^2/d\ge28^2/120>6$ by Cauchy–Schwarz, subtract $6F$ and decrease $F$ to $F_0$. Using $p_2=\sum u^2$ yields, with $\sigma=122/133$,
$$
 \begin{aligned}
 \sum_g \left[F_0u^2/d-2u^2+\sigma u(t-8/11)\right]&\le M,\\
 M&=6F_0+16-9\cdot32/11-56^2/1540+2\cdot28^2/231 .
 \end{aligned}
 \tag{7}
$$

## Contradiction and one-variable verification

For each summand in (7) we claim the lower bound
$$
 a+bu+h(t-8/11)-k d-e(2u-d)_+,
 \qquad
 (a,b,h,k,e)=(0.03605,2.520,0.1638,0.3247,0.233)
 \tag{8}
$$
with exact decimals. Then (6) gives a contradiction because
$$
 231a+28b-120k-32e/11-M=86183/660000>0.
$$

To verify (8), if $d=0$, use $t\le1/2$ and $a<5h/22$. For $d>0$ put
$$
 w=\sigma u-h,\qquad U=h/\sigma,\qquad V_0=a+bu+2u^2 .
$$
Use $e(2u-d)_+\ge\epsilon e(2u-d)$ for either $\epsilon=0$ or $1$. Bound $w t$ below by $w(md+n)$ using the following rows of (5):
$$
\begin{array}{c|c|c|c}
 &\text{range}&md+n&\epsilon\\\hline
1 &[0,U] &(d+1)/2 &0\\
2 &[U,2.584] &(35d+8-27u)/43 &0\ (u\le1),\ 1\ (u\ge1)\\
3 &[2.583,32/11] &2(d+u-171/(16u))/3&1
\end{array}
$$
Either choice works at overlaps. The gap, summand minus (8), is therefore at least
$$
 F_0u^2/d+A d-B,\quad
 A=k+mw-\epsilon e,\quad B=V_0+w(8/11-n)-2\epsilon e u .
$$
All $A>0$.

* In row 1 up to $\delta=3/10000$, $-B>0$. In the remainder of row 1 and in row 2 up to $2/5$, $4F_0 u^2 A-B^2>0$, so use AM–GM.
* For the remainder of row 2 and for row 3 respectively, combining the displayed bounds on $t$ with $d\le8-7t$ gives
$$
 d\le D_*=1+21u/32\quad\text{or}\quad
 d\le D_*=(24-14u+14\cdot171/(16u))/17 .
$$
Here $F_0u^2-A D_*^2$ and $F_0u^2+A D_*^2-B D_*$ are positive. Thus $F_0u^2/d+A d$ is decreasing up to $D_*$ and exceeds $B$ there.

Here are full subdivision instructions for the signs. Clear row 3 by multiplying by $u^2$. Split the AM–GM test in row 1 at $(3\delta+U)/4,(\delta+U)/2$ and in row 2 at $(U+2/5)/2$. Split the last two tests of row 2 at $1$. For each resulting polynomial $G$ on $[l,r]$ expand
$$
 (1+s)^N G((l+rs)/(1+s)),
$$
using $N=2$ for $-B$, $4$ for AM–GM, and $3,5$ for the two tests in rows 2, 3 respectively. All 56 coefficients in the 12 expansions are positive (scalar22.py checks by exact interpolation), covering both endpoints.

This forces $P=1$. The norming equation for $X$ then gives a phased $P_3$ by complementing $Y^2$, and $F=F_0$. For an arbitrary maximizing triple polarization gives a maximizing diagonal triple with the same $X$. With this $X$ fixed, the paired levels above give a simple top singular value since all relative factors $R_{44,l}$ for $l>0$ are at most $4/7$. Thus both eight-forms are phased $P_4$ in the same basis.

# Two mixed triples: the other implications

Use $X,Y,Z$ of degrees $4,2b,2c$ at any maximum, with $b+c=9$. Write $F=F_{2bc}$, $F_0=f_{2bc}$. The rows below correspond to the second and third implications, respectively:
$$
\begin{array}{cc|cc|cc|l}
 b&c& F_0&\text{upper bound on }F&L_1&L_2&\text{hypothesis}\\\hline
 4&5&63/11&221/33&32/27&35/27&r_{245}\ge r_{344}\\
 3&6&56/11&680/121&1&4/3&r_{335}=1 .
\end{array}
$$

## Transfer and the large singular value branch

For a unit two-form $g$, let $x,y,z$ be the squared removal norms from $X,Y,Z$ respectively. Write
$$
 \begin{aligned}
 t&=\operatorname{Tr}(\rho_g\rho_X),\quad v=\operatorname{Tr}(\rho_g\rho_Y),\quad
 a=\|gX\|^2=1+x-t,\\
 B_g&=\|gY\|^2=1+y-v,\qquad C_g=\|gZ\|^2=t+v-1+z
 \end{aligned}
$$
by (1), (3). We have $x/5\le t\le2$. For the lower bound each output two-subset from removal in paired coordinates touches at least one pair. As for (5), at most ten removed pairs are possible, giving $x\le10t/2$. For the upper bound $\rho_X\le I$ by single-orbital occupation.

The norming equations for $Y,Z$ give
$$
 Fy=\|(gX)Z\|^2\le L_1 F a,\qquad
 Fz=\|(gX)Y\|^2\le L_2 F a .
$$
Indeed the first row uses $F_{335}\le(32/35)F_{344}$ and $F_{344}\le(35/27)F$; the second uses $F$ itself and $F_{335}=224/33$. Hence
$$
 B_g+C_g=t+y+z\le t+(L_1+L_2)a=M .
 \tag{9}
$$

Now take an orthonormal Takagi basis of the complex symmetric split $X_2$, i.e. $X_2\bar g=s g$ with $s\ge0$. Thus $R_2(X)g=s^2g$, $s=\langle g^2,X\rangle$ and
$$
 x=s^2\le\|g^2\|^2=2(1-\sum_i r_i^4)\le20/11
$$
in paired coordinates with coefficients $r_i$ of $g$. Equality forces equal $r_i$ and $X$ a phased $P_2$. Testing the $X$ functional on $g^2$ gives
$$
 F_0 x\le F x=|[(gY)(gZ)]|^2\le B_g C_g .
 \tag{10}
$$
Write $r=s/\sqrt{20/11}\le1$. Using the two-particle bound $B_g\le (b+1)(11-b)/11$ and weighted AM–GM, the respective rows require
$$
\begin{aligned}
 2520r/11 &\le 2\sqrt{1260}\lambda s\le36B_g+35C_g\le35/11+35M,\\
 2240r/11 &\le 2\sqrt{1120}\lambda s\le35B_g+32C_g\le96/11+32M .
\end{aligned}
$$
Replace $t$ in $M$ by $x/5$ to increase the right side. The resulting right minus left expressions are
$$
 140(r-1)(295r-191)/297,\qquad64(r-1)(62r-43)/33 .
$$
If any $r=1$, equality throughout forces $F=F_0$ and $X$ paired. Otherwise all $r\le191/295$ or all $r\le43/62$, respectively. Thus
$$
 0\le x\le x_*=\begin{cases}77/100& b=4,\\9/10& b=3.\end{cases}
 \tag{11}
$$
We will exclude this latter branch.

## A shifted square

Put $T_j=\operatorname{Tr}(R_j(X)R_j(Y))$, $T=T_1\le4$, $P=T_2$, $B=T_4=\|L_X^*Y\|^2$. Write $u=L_X^*Y$, $u_i=L_{\iota_i X}^*Y$. From the columns of $X_3$, $T_3=\sum_i\|u_i\|^2$. Since $\sum_i(\iota_i X)e_i=-4X$, $\sum_i\iota_i u_i=-4u$. Pair this with $u$ and use $\sum_i\|e_i u\|^2=(26-2b)B$. Thus $16B\le(26-2b)T_3$, and (1) gives
$$
 F=1-T+P-T_3+B,\qquad
 P\ge F-1+T-\gamma B,\qquad \gamma=1-16/(26-2b).
 \tag{12}
$$

Put $h_g=L_g^*Y$. By (1)–(2),
$$
 S=\sum_g\|X h_g\|^2
 =\sum_{i=0}^4(-1)^i\binom{2b-i}2 T_i
 = A-lT+jP-kB+nF
$$
where the last equality eliminates $T_3$ by (12). The parameters and weights for our square are
$$
\begin{array}{c|ccccc|cc|cc}
 b&A&l&j&k&n&\alpha&\beta&q&K\\\hline
4&18&11&5&4&10&3/2&1/4&85/63&16/25\\
3&12&7&3&2&3&1&1/5&13/14&1/3 .
\end{array}
$$

Testing the $Y$ functional on $g h_g$ gives $\lambda y\le\sqrt{C_g}\|Xh_g\|$. Consequently, even when $C_g=0$,
$$
 2(\alpha x+\beta)y-(\alpha x+\beta)^2 C_g\le \|X h_g\|^2/F .
$$

Define $p=\alpha^2 x+2\alpha\beta$, $W=\sum_g x p C_g$. In the Takagi basis $\sum xy=P$ and
$$
 Y_*=\sum y=\binom{2b}2,\qquad C_*=\sum C_g=\binom{4+2b}2
$$
by counting removals and insertions. Summing the square gives
$$
 W\ge(2\alpha-j/F)P+2\beta Y_*-\beta^2 C_*-A/F-n+(lT+kB)/F .
$$
Here $2\alpha-j/F>0$. Insert (12); the resulting coefficient $k/F-\gamma(2\alpha-j/F)$ of $B$ is positive even at the upper bound on $F$ in the first table. Drop this term. The remaining expression increases in $F$: its derivative is $2\alpha+(A-j-(l-j)T)/F^2>0$ for $T\le4$ and $F\ge F_0$. This proves
$$
 \begin{aligned}
 W&\ge H+3qT,\qquad 3q=2\alpha+(l-j)/F_0,\\
 H&=(2\alpha-j/F_0)(F_0-1)+2\beta Y_*-\beta^2 C_*-A/F_0-n.
 \end{aligned}
 \tag{13}
$$

We prove below that
$$
 t(p C_g-qv)\le K(1-t).
 \tag{14}
$$
In this basis $\sum x=6$, $\sum xv=3T$ (three partners of each occupied orbital), and $\sum x/t\le33/2$ with $0/0=0$. For the latter, let $D$ be the sum of the two orbital actions of $\rho_X$ on two-forms, so $t=\langle g,Dg\rangle$. For $\delta>0$, by Cauchy–Schwarz on each eigenvector of $R_2(X)$,
$$
 \sum_g\frac{x}{t+\delta}\le\operatorname{Tr}\big(R_2(X)(D+\delta I)^{-1}\big)
 =\sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}\le\frac{3\cdot22}4.
$$
Here $n_i,p_{ij}$ are single and joint occupations of $X$ in an orbital eigenbasis of $\rho_X$. Use $\sum_{j\ne i}p_{ij}=3n_i$, omit zero occupations and apply $4/(n_i+n_j)\le1/n_i+1/n_j$, then let $\delta$ decrease to zero.

Multiply (14) by $x/t$ and sum, valid at $t=0$ because then $x=0$. This gives $W\le(21/2)K+3qT$, contradicting (13), since
$$
 H-(21/2)K=\begin{cases}9283/138600&b=4,\\3431/3080&b=3.\end{cases}
$$

## The finite polynomial check of (14)

Use only (9)–(11), $0\le t\le2$, $t\ge x/5$, $a\ge0$, $v\ge0$ and the transfer bounds. Define
$$
 d=t-1+L_2 a,\quad b_*=1+L_1 a,\quad
 D_0=K(1-t)-tpd,\quad L=K(1-t)-tqd,\quad J=t(p-q).
$$
Then $C_g\le d+v$, $B_g\le b_*$, and $C_g(M-C_g)\ge F_0x$, in particular $M^2\ge4F_0x$. The cut $x_0$ where $p=q$ is $151/567$ or $37/70$, respectively.

* If $x\le x_0$, the gap in (14) is at least $D_0+t(q-p)v$. Because $v\ge C_g-d\ge F_0 x/b_*-d$ with $b_*\ge1$, it suffices to check that at least one of
$$
 D_0,\qquad G=b_* D_0+t(q-p)(F_0x-b_*d),\qquad G-\rho a
$$
is nonnegative, with $\rho=1/2$ or $1/3$, respectively. The last test implies $G\ge0$ on the feasible set and can simplify the box check.
* If $x\ge x_0$, the gap is at least $L-J C_g$. Since $J\ge0$, it suffices to check **both**
$$
 2L-JM\ge0,\qquad L^2-LJM+J^2 F_0 x\ge0 .
$$
Indeed these imply $2L-JM\ge J\sqrt{M^2-4F_0x}$ and $2C_g\le M+\sqrt{M^2-4F_0x}$. There is no division by $J$.

Here is the complete rational procedure (boxes22.py). All test polynomials have degree at most four in each variable.

1. Start with $[0,x_0]$ and $[x_0,x_*]$ separately, both with $t\in[0,2]$. Map the unit square affinely to each box. For a resulting polynomial $\sum c_{ij}u^i w^j$ compute the array
$$
 A_{rs}=\sum_{i\le r,j\le s}c_{ij}
 \frac{\binom ri\binom sj}{\binom4i\binom4j},\qquad 0\le r,s\le4 .
$$
These are Bernstein coefficients by binomial expansion. The minimum is a lower bound on the closed square since the basis is nonnegative and sums to one.
2. Exclude if any of $-a,x/5-t,4F_0x-M^2$ has strictly positive minimum coefficient. Otherwise certify if one lower-branch test, or both upper-branch tests, have nonnegative minimum coefficients on the appropriate branch.
3. Otherwise bisect the box, alternating coordinates starting with $t$. Along each line of coefficients in that coordinate, take successive neighbor averages down to one entry. First entries in order and last entries in reverse order give the two new coefficient lines, by substitution of $w/2,(1+w)/2$ or likewise for $u$. Positive rescaling of a whole array is immaterial.

For $b=4,3$ this ends with 364 and 97 terminal boxes, maximum depths 17 and 11. An independent replay (replay22.py) recovers degree-five Bernstein coefficients on each box by interpolation and starts by splitting $x$. It proves 271 and 60 boxes and excludes 318 and 97, respectively. Neither method accepts undecided boxes. The rational signs here and in (8) are the finite certificate steps; check22.py supplies separate example checks, not proof by sampling.

## Equality

The only remaining branch has $X=P_2$ up to basis and phase, and $F=F_0$. In the paired-level calculation above with fixed $P_2$, take $i=b,j=c$, normalizing now by $\sqrt{f_{2bc}}$. Only level zero can realize the norm: the first squared relative factor is $bc/((11-b)(11-c))<1$, all subsequent factors are smaller, and unmatched levels vanish. This forces both $Y,Z$ to be the corresponding paired powers up to phases. This proves the last two implications and completes the theorem.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/f456c0af0bbc6805dd5ff22d18dd0575b62912a8) of [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [C] [Comparison for 335 and 344](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/compare22.pdf), including the dimension bounds. [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/extension.pdf). [S] [Split formula and phase variation](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/six.pdf). [T] [Paired levels, nearest overlap and weighted removal](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/twenty.pdf). [A] [Two eight-forms in twenty orbitals](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/equal8.pdf). For the earlier mixed argument, including the reciprocal occupation estimate and the box method, see [degrees four, six and ten](https://github.com/DelicateNorman/pc-90157/blob/f456c0af0bbc6805dd5ff22d18dd0575b62912a8/mixed20.pdf).

Together these results cover all cuts through 22 orbitals. The unrestricted dimension conjecture is not asserted.
