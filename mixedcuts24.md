---
title: "Two comparisons reduce Yang pairing in 24 orbitals to two cuts"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · reduction and improved bounds"
---

# Result

For positive integers $a,b,c$ of sum twelve, let $F_{abc}$ be the maximum of $|[XYZ]|^2$ for complex unit forms of degrees $2a,2b,2c$ on $\mathbb C^{24}$. Use ordinary exterior products, increasing determinants orthonormal, brackets for the coefficient of unit volume, and inner product linear in the second argument. Write
$$
 f_{abc}=\frac{\binom{a+b}a\binom{12-b}a}{\binom{12}a},\qquad
 R_{abc}=F_{abc}/f_{abc},\qquad E_{abc}=R_{abc}-1 .
$$
Counting partitions gives $R_{abc}\ge1$ using the unit pairing powers $P_j=\omega^j/(j!\sqrt{\binom{12}j})$ in a common orthonormal basis, $\omega=\sum_i e_{2i-1}e_{2i}$. All competitors are allowed. For $(a,b,c)=(k,n-k,12-n)$ this is the squared volume formulation of [Q], by signed conjugate complementation in the third slot. Indeed the complemented slot is the physical state, and optimizing the other two takes the operator norm of its split matrix. Thus $F_{abc}$ is the maximum possible largest eigenvalue at trace $\binom{2n}{2k}$, and the three entries may be permuted.

**Theorem.** Define $\Phi_m(R)=R(m R-2)/(6R+9)$. Then
$$
 \begin{aligned}
 R_{237}+\tfrac75 R_{336}&\ge\Phi_{38}(R_{237}),\\
 \tfrac65 R_{336}+\tfrac75 R_{345}&\ge\Phi_{41}(R_{246}).
 \end{aligned}
 \tag{1}
$$
Equality in either line requires all ratios on that line to be one. In that case all maximizing triples for the respective mixed case $(2,3,7)$ or $(2,4,6)$ are simultaneous pairing powers, up to a common unitary and separate phases.

In particular,
$$
 \frac{60}{11}\le F_{237}<5.7241,\qquad \frac{70}{11}\le F_{246}<6.9186 .
 \tag{2}
$$
More generally, together with the previous comparison [T] this gives
$$
 E_{237}\le\frac{105}{223}E_{336},\qquad
 E_{246}\le\frac{90E_{336}+105E_{345}}{322},\qquad
 E_{255}\le\frac{20}{33}E_{345}.
 \tag{3}
$$

Consequently, if there is any strict violation in 24 orbitals, the largest relative excess is attained at $(3,3,6)$ or $(3,4,5)$; the three excesses on the left of (3) are each at most $20/33$ of this maximum. Indeed $105/223$ and $195/322$ are both smaller than $20/33$, and all other triples have an entry one [R], two entries two [E], or are balanced [B]. Sharpness in those two remaining cases would settle the values for every cut in 24 orbitals, with paired equality for the three reduced cases by (1) and [T]. We do not prove sharpness for the two remaining cases.

To see the consequences of (1), take the tangents at one. The first derivatives of $\Phi_{38},\Phi_{41}$ there are $298/75,322/75$, and their second derivatives are $236/(2R+3)^3,254/(2R+3)^3$. Use also [T, (1)]:
$$
 R_{345}\ge R_{255}(21R_{255}-1)/(8R_{255}+12),
$$
whose right side is convex for $R_{255}\ge1$ with slope $33/20$ at one. This gives (3). For (2) we use the stronger nonlinear tests directly. Write $F=F_{2bc}$, $F_0=f_{2bc}$, $R=F/F_0$, $c=10-b$. Our data are
$$
\begin{array}{cc|cc|cc|c}
 b&c&m& F_0&\text{cap on } F&\text{cap on }R&h\\\hline
 3&7&38&60/11&19380/3289&323/299&5.7241\\
 4&6&41&70/11&19950/2783&285/253&6.9186 .
\end{array}
$$
The caps follow from [C, (1)] by multiplying the 22-orbital maxima $56/11,63/11$ for $(2,b,c-1)$ from [A] by
$\binom{20}2\binom{24-2b}2/(\binom{24}2\binom{2c}2)$.
The additional inputs from [S, (2)] are
$$
 F_{336}<169/20,\qquad F_{345}\le980441/93150 .
 \tag{4}
$$
By (1), $F_0\Phi_m(R)$ is at most $F+F_{336}$ or $F_{336}+F_{345}$, respectively. Subtract $F$ from both sides in the first row. Both left sides are then increasing in $F\ge F_0$ by the derivatives above. At $F=h$ they exceed the upper bounds from (4) on the right by $1954439/11472382500$ and $1197823993/5623297830000$, respectively. This proves (2) given (1).

# Proof of the comparisons

Fix a row and **assume the reverse weak inequality** in (1) for that row. Equivalently,
$$
 l_1+l_2\le\Lambda(R)=\frac{mR-2}{6R+9},\qquad
 l_1=\frac{F_{3,b-1,c}}F,\qquad l_2=\frac{F_{3,b,c-1}}F.
 \tag{5}
$$
Indeed the two numerators are $F,F_{336}$ in the first row, and $F_{336},F_{345}$ in the second. We will force equality with $R=1$ and classify every maximizing triple for $F$.

## Two-form tests

Let $X,Y,Z$ be such a triple, phased to have $[XYZ]=\lambda=\sqrt F$. In each slot the volume functional equals $\lambda$ times inner product against that input, by Cauchy–Schwarz. Thus $F=\|XY\|^2$ and similarly by permutation. Applying the functionals to the occupied part of each input at an arbitrary orbital counts each volume term once, giving $\rho_X+\rho_Y+\rho_Z=I$.

Here $\rho_U=R_1(U)$, $R_i(U)=U_i U_i^*$ with $(U_i)_{I,J}=\langle e_I e_J,U\rangle$ for increasing indices of sizes $i,\deg U-i$. Write $L_g$ for multiplication by $g$. We use [A, (1)–(2)]:
$$
 \begin{aligned}
 \|UV\|^2&=\sum_{i=0}^{\min(\deg U,\deg V)}(-1)^i
 \operatorname{Tr}(R_i(U)R_i(V)),\\
 \sum_g R_i(L_g^*U)&=\binom{\deg U-i}2 R_i(U)\quad(i\le\deg U-2).
 \end{aligned}
$$
The second sum uses any orthonormal basis of two-forms: removal is antilinear, and in a determinant basis one counts choices of the removed indices in each split column.

For a unit two-form $g$ put $x=\|L_g^* X\|^2=\langle g,R_2(X)g\rangle$ and similarly $y,z$ for $Y,Z$. Put $t=\operatorname{Tr}(\rho_g\rho_X)$ and $v=\operatorname{Tr}(\rho_g\rho_Y)$. Then
$$
 \begin{aligned}
 a&=\|gX\|^2=1+x-t,\\
 B_g&=\|gY\|^2=1+y-v,\qquad C_g=\|gZ\|^2=t+v-1+z .
 \end{aligned}
$$
We have $2x/11\le t\le 2$. Indeed in the unitary skew normal form of $g$ with pair coefficients $r_i$, each output two-subset touches at least one of the twelve pairs. Squaring its removal sum costs at most eleven by Cauchy–Schwarz. Summing yields $x\le11\sum_i |r_i|^2\,\Pr_X(\text{pair }i\text{ both occupied})\le11t/2$. For the upper bound $\rho_X\le I$.

Testing the $Y$ functional on $g$ times arbitrary forms gives $Fy=\|(gX)Z\|^2$ by duality; similarly for $Z$. Hence
$$
 y\le l_1a,\qquad z\le l_2a,\qquad B_g+C_g=t+y+z\le t+\Lambda(R)a.
 \tag{6}
$$
Yang's two-particle theorem [R] with binomial trace gives
$$
 B_g\le B=\frac{(b+1)(12-b)}{12},\qquad
 C_g\le C=\frac{(c+1)(12-c)}{12},\qquad
 B\le C,\quad BC=11F_0/6 .
$$

## Dichotomy for the four-form

Take an orthonormal Takagi basis of the complex symmetric matrix $X_2$: $X_2\bar g=s g$, $s\ge0$. Thus $x=s^2$, $\langle g^2,X\rangle=s$, and testing the $X$ functional on $g^2$ gives
$$
 Fx=|[(gY)(gZ)]|^2\le B_g C_g .
 \tag{7}
$$
Set $r=s/\sqrt{11/6}$. Then $0\le r\le1/\sqrt R$. By weighted AM–GM and (6),
$$
 2BC\sqrt R\,r\le C B_g+B C_g\le B(C-B+t+\Lambda(R)a).
$$
Since $\Lambda=\Lambda(R)>1$, replacing $t$ on the right by $2x/11$ only increases it. This gives
$$
 0\le C-B+\Lambda+(1/3+3\Lambda/2)r^2-2C\sqrt R\,r .
 \tag{8}
$$
The right side vanishes at $1/\sqrt R$ since $\Lambda(R)(R+3/2)=(C+B)R-1/3$. It is strictly negative at $r=\sqrt{6/11}$: the difference of squares
$$
 (6R+9)^2\left(\frac{24C^2R}{11}
 -\left(C-B+\frac{2}{11}+\frac{20\Lambda}{11}\right)^2\right)
$$
equals
$$
 \begin{cases}
 (6R-11)(17600R^2-20006R+11)/121,&b=3,\\
 (6R-11)(77616R^2-98622R+11)/484,&b=4 .
 \end{cases}
$$
Both factors are negative on the respective ranges $[1,1.10]$, $[1,1.13]$ by convexity and endpoint evaluation. These ranges contain all possibilities by the caps above. Strict convexity in (8) thus excludes $\sqrt{6/11}\le r<1/\sqrt R$.

If a basis element realizes $r=1/\sqrt R$, then (7) forces $B_g=B,C_g=C$. In particular $gY/\sqrt B,gZ/\sqrt C$ are paired powers in suitable bases by the equality case for Yang optimizers [R, Theorem 5.5]. To make the common basis explicit, fix the slot of half-degree $11-b$ at the signed conjugate complement of $gY/\sqrt B$ and use [A, paired levels] with twelve pairs. For the two slots of half-degrees $1,b$, the squared singular values relative to the top are $1$ on the paired line and $b/(11(12-b))<1$ on level one, with unmatched levels zero. Indeed the level formula in [A] substitutes twelve for eleven in the commutator and string lengths. The volume realizes $\sqrt B$ so only the top line occurs. Thus $g$ is a phased $P_1$ and $Y$ proportional to $g^b$. Similarly $Z$ is proportional to $g^c$. The $X$ functional then forces a phased $P_2$, so $R=1$. The other ratios on that line of (1) equal one by (5) and the trials.

It remains to rule out the case where **every** basis element has $0\le x\le1$.

## A sum of squares

We adapt [A, (12)–(14)] with parameters depending on a band for $R$. Use
$T_i=\operatorname{Tr}(R_i(X)R_i(Y))$, $T=T_1\le4$, $P=T_2$, $B_4=T_4=\|L_X^*Y\|^2$.
With $\iota_i=L_{e_i}^*$, put $u=L_X^*Y$ and $u_i=L_{\iota_i X}^*Y$. Then $T_3=\sum_i\|u_i\|^2$ by the split columns and $\sum_i\iota_i u_i=-4u$ since $\sum_i(\iota_i X)e_i=-4X$. Pair with $u$ and use $\sum_i\|e_i u\|^2=(28-2b)B_4$ to get $16B_4\le(28-2b)T_3$. Hence
$$
 F=1-T+P-T_3+B_4,\qquad
 P\ge F-1+T-\gamma B_4,\qquad \gamma=1-\frac{16}{28-2b}.
 \tag{9}
$$
For $h_g=L_g^*Y$, apply the two split identities and eliminate $T_3$ by (9):
$$
 \sum_g\|Xh_g\|^2
 =\sum_{i=0}^4(-1)^i\binom{2b-i}2 T_i
 = A-lT+jP-kB_4+nF .
$$
Use these constants and weights:
$$
\begin{array}{c|ccccc|ccc}
 b&A&l&j&k&n&\alpha&\beta&\rho\\\hline
 3&12&7&3&2&3&4/5&1/5&1/3\\
 4&18&11&5&4&10&3/2&1/4&1/2 .
\end{array}
$$
Test the $Y$ functional on $g h_g$ to obtain $\sqrt F y\le\sqrt{C_g}\|Xh_g\|$. Completing a square gives
$$
 2(\alpha x+\beta)y-(\alpha x+\beta)^2 C_g\le\|Xh_g\|^2/F .
$$
Put $p=\alpha^2x+2\alpha\beta$, $W=\sum_g xp C_g$. Since our basis diagonalizes $R_2(X)$, $\sum xy=P$. Counting removals and insertions gives $Y_*=\sum y=\binom{2b}2$, $C_*=\sum C_g=\binom{4+2b}2$. Therefore
$$
 W\ge(2\alpha-j/F)P+2\beta Y_*-\beta^2 C_*-A/F-n+(lT+kB_4)/F .
$$
Insert (9) since $2\alpha-j/F>0$. The new coefficient $(k+j\gamma)/F-2\alpha\gamma$ of $B_4$ is positive even at the respective caps, where it is $1787/42636,389/3990$. Drop this term. The remaining expression has positive derivative $2\alpha+(A-j-(l-j)T)/F^2$ since $T\le4$, $F\ge F_0$.

On a band $u\le R\le w$ put $f=uF_0$. Then
$$
 \begin{aligned}
 W&\ge H+3qT,\qquad 3q=2\alpha+(l-j)/f,\\
 H&=(2\alpha-j/f)(f-1)+2\beta Y_*-\beta^2 C_*-A/f-n .
 \end{aligned}
 \tag{10}
$$
Set $K=(H-1/10)/12>0$ (evaluate at $f=F_0$ and use the derivative at $T=0$). The next section proves for each basis element
$$
 t(p C_g-qv)\le K(1-t) .
 \tag{11}
$$
We have $\sum x=6$ and $\sum xv=3T$: the one-body contraction of $R_2(X)=\sum_g x gg^*$ counts three partners of each occupied orbital, also after changing orbital basis. Further, with $0/0=0$,
$$
 \sum_g x/t\le18 .
$$
Indeed let $D$ act on two-forms by the sum of the two orbital actions of $\rho_X$, so $t=\langle g,Dg\rangle$. By Cauchy–Schwarz with $\delta>0$,
$$
 \sum_g\frac{x}{t+\delta}\le\operatorname{Tr}(R_2(X)(D+\delta I)^{-1})
 =\sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}\le\frac{3\cdot24}{4}.
$$
Here $n_i,p_{ij}$ are single and joint occupations of $X$ in an orbital eigenbasis of $\rho_X$. Omit orbitals of zero occupation, use $4/(n_i+n_j)\le1/n_i+1/n_j$ and $\sum_{j\ne i}p_{ij}=3n_i$, then let $\delta$ decrease to zero. Multiply (11) by $x/t$ and sum (at $t=0$ also $x=0$). This gives $W\le12K+3qT$, contradicting (10) by $1/10$.

## Rational certificate for (11)

Take successive endpoints from the appropriate list:
$$
 \begin{array}{c|l}
 b&\text{endpoints}\\\hline
 3&(100,102,104,107,110)/100\\
 4&(200,202,204,206,208,210,211,212,213,214,215,216,217,218,226)/200 .
 \end{array}
$$
Let $\ell=\Lambda(w)$ and take upper bounds $L_i$ on $l_i$ as follows:
$$
\begin{array}{c|cc}
 b & L_1&L_2\\\hline
 3&1&\min(\ell-1,(169/20)/f)\\
 4&\min(\ell-7/(5w),(169/20)/f)&
 \min(\ell-6/(5w),(980441/93150)/f).
\end{array}
$$
These follow from (4), (5), monotonicity of $\Lambda$ and, in row two, the opposite numerator's trial lower bound. Put
$$
 \begin{aligned}
 M&=t+\min(\ell,L_1+L_2)a,\quad d=t-1+L_2a,\quad b_*=1+L_1a,\\
 D_0&=K(1-t)-tpd,\quad L=K(1-t)-tqd,\quad J=t(p-q).
 \end{aligned}
$$
Then $C_g\le d+v$, $B_g\le b_*$, and $C_g(M-C_g)\ge fx$ by (6)–(7). Split at $x_0=(q-2\alpha\beta)/\alpha^2\in(0,1)$.

* For $x\le x_0$, the gap in (11) is at least $D_0+t(q-p)v$. Since $v\ge0$ and $v\ge C_g-d\ge fx/b_*-d$, it suffices that one of the following be nonnegative:
$$
 D_0,\quad G=b_*D_0+t(q-p)(fx-b_*d),\quad G-\rho a,\quad G+2D_0 .
$$
Indeed $b_*\ge1$, $a\ge0$ and the last test implies that at least one of $G,D_0$ is nonnegative.
* For $x\ge x_0$ the gap is at least $L-JC_g$, with $J\ge0$. We check both
$$
 2L-JM\ge0,\qquad L^2-LJM+J^2 fx\ge0.
$$
They give $2L-JM\ge J\sqrt{M^2-4fx}$, enough since $2C_g\le M+\sqrt{M^2-4fx}$. This works at $J=0$ as well.

Here is the complete box procedure (bands24.py). All polynomials have degree at most four in each variable.

1. Start with $[0,x_0]$, $[x_0,1]$ separately, both with $0\le t\le2$. Map the unit square affinely onto each box. For the resulting polynomial $\sum c_{ij}U^i V^j$ form the Bernstein array
$$
 A_{rs}=\sum_{i\le r,j\le s}c_{ij}
 \frac{\binom ri\binom sj}{\binom4i\binom4j},\quad 0\le r,s\le4 .
$$
By binomial expansion this represents the polynomial in the product Bernstein basis, nonnegative and summing to one. Thus the minimum entry is a lower bound on the closed square.
2. Exclude if any of $-a,2x/11-t,4fx-M^2$ has strictly positive minimum entry. Otherwise certify if one lower-branch test or both upper-branch tests, according to the branch, have nonnegative minimum entries.
3. Otherwise bisect, alternating coordinates starting with $t$. For each line of coefficients in this coordinate repeatedly average neighbors until one remains. First entries in order and last entries in reverse order form the two new lines, by substitution of $V/2,(1+V)/2$ or likewise for $U$. A common positive scaling of each array is harmless.

For $b=3,4$ this terminates with 381 and 4374 boxes, maximum depths 11 and 20, respectively. A separate replay (replay24.py) interpolates degree-five Bernstein coefficients on each box using an exact six-by-six grid and splits $x$ first. It proves 158 and 2898 boxes and excludes 514 and 3817, respectively. Neither program accepts undecided boxes. These finite arithmetic checks complete (11), hence the proof. The complex examples in checkmixed24.py are separate diagnostics.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [C] [Dimension recurrence](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/compare22.pdf); [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/sharp22.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/extension.pdf); [B] [Balanced 24-orbital theorem](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/balanced24.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/ten24.pdf); [S] [Stability and bounds](https://github.com/DelicateNorman/pc-90157/blob/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b/stability24.pdf).
