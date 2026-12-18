---
title: "Sharp Yang pairing for every even cut in 26 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · simultaneous comparison and spectral tests"
---

# Result

Let the exterior powers of $\mathbb C^{26}$ have increasing determinants orthonormal, inner product linear in the second entry and ordinary exterior multiplication. Use brackets for the coefficient of a fixed unit volume. For positive integers $i,j,k$ of sum 13 write $F_{ijk}$ for the maximum of $|[ABC]|^2$ over unit complex inputs of degrees $2i,2j,2k$. There is **no restriction** on these inputs.

**Theorem.** For all these triples,
$$
 F_{ijk}=f_{ijk}:=\frac{\binom{i+j}i\binom{13-j}i}{\binom{13}i}.
$$
All maximizers are the normalized pairing powers $P_i,P_j,P_k$ in a common orthonormal basis, up to individual phases, where
$$
 P_i=\omega^i/\left(i!\sqrt{\binom{13}i}\right),\qquad
 \omega=\sum_{s=1}^{13}e_{2s-1}e_{2s}.
$$
They give the lower bound by counting. By signed conjugate complementation in any one slot and taking the norm of the remaining bilinear split, this is exactly the maximum largest reduction eigenvalue in [Q], at trace $\binom{2(i+j)}{2i}$ for the displayed cut. It also gives the pure state equality cases by complementation.

Together with [H] this covers every even cut through 26 orbitals. The dimension-independent conjecture remains open here. Our seven new values, after sorting and abbreviating triples by their three digits, are
$$
\begin{array}{c|ccccccc}
 &238&247&256&337&346&355&445\\\hline
 F&75/13&90/13&98/13&1200/143&1470/143&1568/143&1764/143 .
\end{array}
$$

# Compare all triples at once

The triples containing a one are known by [R] (for equality, the complemented state is paired and the other two slots are then fixed by the paired levels below); those containing two twos are covered by [E]. Take **any** of the seven triples with largest ratio $R=F/f$ among all triples, writing $F,f$ for its maximum and trial. We show that every maximizer for it is paired. Since $R\ge1$, this proves sharpness everywhere (if none of the seven has largest ratio then all ratios would be one, a contradiction). All seven are then eligible in this same argument, giving equality throughout. In comparisons we allow a zero half-degree with maximum and trial both one.

For two equal degrees it suffices to treat maximizers in which the corresponding two forms are identical. Indeed fix the third slot and use the polarization of the symmetric bilinear form, $4U V=(U+V)^2-(U-V)^2$, and the parallelogram law. A diagonal maximum exists for that same third slot. Once it is paired, the paired levels below give a simple top singular direction for the other two slots, so the original maximizer is paired too.

Suppose therefore that a nonpaired maximizing triple exists, with this diagonal convention. From now on label inputs by **actual degree**. Write $A,B,C$ in any order with degrees $a,b,c$, and $X_i$ for the input of actual degree $i$ when indexed. The list of three degrees $D$ is sorted and includes repetitions. With phases fixed to have volume $\sqrt F$, norming each slot gives
$$
 [WBC]=\sqrt F\langle A,W\rangle,\quad \|BC\|^2=F,\qquad
 \rho_A+\rho_B+\rho_C=I .
$$
The last identity tests occupation of an arbitrary orbital in each slot, counting each volume term once. Here $R_s(A)=A_s A_s^*$ for the split $(A_s)_{I,J}=\langle e_I e_J,A\rangle$ into increasing subsets of sizes $s,a-s$, and $\rho_A=R_1(A)$. Write $L_g$ for multiplication by $g$, $\iota_I=L_{e_I}^*$.

# A gap at the assumed maximum

Our bounds for the three slots in sorted order are as follows. In the first numerical column divide by 1000, in the next three by 100 and in the last three by 1000.
$$
\begin{array}{c|r|rrr|rrr}
 &\sigma &\multicolumn{3}{c|}{h}&\multicolumn{3}{c}{D_*}\\\hline
238&775&79&71&58&2540&3060&3390\\
247&748&80&64&56&2540&3280&3470\\
256&735&80&60&57&2540&3420&3480\\
337&700&69&69&52&3050&3050&3450\\
346&647&68&60&51&3040&3260&3450\\
355&625&68&54&54&3040&3292&3292\\
445&556&57&57&51&3240&3240&3380
\end{array}
$$
For a slot $B$ of half-degree $k$ the claims are
$$
 |\langle P_k,B\rangle|<h,\qquad
 \|gB\|^2\le D_*(b)
 \quad\text{for every basis and every unit two-form }g .
 \tag{1}
$$
In 355 at half-degree five we will also have squared overlap $<23/250$ and $\|L_g^* B\|^2\le3262/1000$.

## Simultaneous overlaps

We detail the dimension changes in the simultaneous test [H]. In half-degree $i$ the levels are images of primitive $2l$-forms $p$ ($L_\omega^*p=0$) by the isometries
$$
 p\longmapsto \frac{\omega^{i-l}p}{(i-l)!\sqrt{\binom{13-2l}{i-l}}},\quad
 0\le l\le\min(i,13-i).
$$
This follows by splitting off kernels of lowering and using $[L_\omega^*,L_\omega]=13-\deg$. With a paired third slot, the volume on the other two slots $i,j$, divided by $\sqrt f$, vanishes between different levels. On a common level it is
$$
 r_{ij,l}\left[pq\frac{\omega^{13-2l}}{(13-2l)!}\right],
 \qquad r_{ij,l}=\sqrt{\frac{\binom il\binom jl}{\binom{13-i}l\binom{13-j}l}} .
$$
Substitute the isometries and use the isometry to the top of each primitive string. The bracket is unitary symmetric. Positive-level factors are less than one and decrease by $i+j<13$. These statements also hold for $i>13/2$ with the indicated level cutoff.

Maximize the sum of the real parts of the three paired coefficients over bases of fixed volume and phases of product one. Denote the coefficients at this maximum by $x_i+\mathrm i y_i$, with separate positions even at repeated degrees. Opposite phase changes give all $y_i$ equal. In the primitive two-form coordinates at level one write the components as $t_i+n_i$ in the positive and negative real eigenspaces of the real part of the bracket. Then
$$
 \sum_i\sqrt{i(13-i)}\,t_i=0 .
$$
Indeed the positive space is tangent to the $SU(26)$ orbit of $\omega$ by the calculation in [H]: twice differentiate the constant top power and norm. The stabilizer dimension is $13^2+13\cdot14=351$, leaving $675-351=324$ dimensions, half the real primitive dimension. The derivative factors of the paired powers are $\sqrt{\binom{11}{i-1}/\binom{13}i}$.

Let $K_l$ have zero diagonal and off-diagonal $r_{ij,l}$ on these three positions. $K_1$ has eigenvalue one on the vector of the displayed weights, and the other eigenvalues are negative and at least $-\sigma$: their sum is $-1$, product $2\prod_i i/(13-i)$, so check $\sigma^2-\sigma+2\prod_i i/(13-i)\ge0$. Also $\sigma I-K_2$ is positive definite by the leading minors. Thus the sum of the real pairings on the positive levels is at most $\sigma/2$ times their total squared norm. At level one use the tangent constraint for the $t_i$ terms and the lower spectral bound for the negative of the $n_i$ terms; at higher levels bound by $K_2$ applied to the list of norms, with missing levels zero.

Test each slot on its paired power, divide by $\sqrt f$, take real parts and sum. With $\mu=\sum_i x_i/3$,
$$
 3\sqrt R\,\mu\le3\mu^2+(3\sigma/2)(1-\mu^2).
$$
Indeed the constant term is $\sum_{i<j}(x_i x_j-y_i y_j)$ on positions, and $\sum x_i^2\ge3\mu^2$. As $\mu=1$ was excluded, $\mu\le\sigma/(2-\sigma)$.

In any fixed basis arrange the chosen coefficient real $x\ge0$ by the allowed phases. With $y,z$ the other coefficients and $r=r_{ij,1}$ their factor, testing the chosen slot gives $x\le r+(1-r)\operatorname{Re}(yz)$ by Cauchy–Schwarz. If $x\ge h$, varying the remaining phases oppositely gives a sum at least
$$
 h+2\sqrt{(h-r)/(1-r)}>3\sigma/(2-\sigma)
$$
since $|y+\bar z|\ge2\sqrt{\operatorname{Re}(yz)}$. The strict numerical tests here and below are rational after squaring, as in verifysharp26.py. This proves the first part of (1).

## A stronger diagonal exclusion for 355

Write the two repeated inputs as $X$, the other as $Y$. Use a nearest basis for $X$ and phases giving $\langle P_5,X\rangle=\sqrt P\ge0$ while retaining the positive volume. Suppose $P\ge P_0=23/250$. If $P=1$, testing that slot on itself with the paired levels forces the other two slots paired. Otherwise let $w$ be the fraction of $1-P$ in level one. By nearest-point orthogonality just for $X$, its primitive two-form lies in the negative space above, so its bracket with itself is minus its squared norm.

Put $\lambda=\sqrt R$, $q=\langle P_3,Y\rangle$ and $x=\lambda\operatorname{Re} q$. Test the $Y$ slot on $P_3$ and an $X$ slot on $P_5$. The repeated-input factors at the first two levels are $5/8,5/14$, and the mixed squared factors are $3/16,1/42$. Consequently
$$
 \begin{aligned}
 x&\le B=P+(1-P)b,\quad b=(1-w)5/14-w5/8,\\
 P|\lambda-q|^2&\le v(1-P)(1-|q|^2),\quad v=(1-w)/42+3w/16 .
 \end{aligned}
$$
The second uses Cauchy–Schwarz with the level weights placed on $X$. Since $x\le B<1$, we have $x^2<R$ by this inequality and
$$
 v(1-P)\ge P\frac{(R-x)^2}{R-x^2}
 \ge P\frac{(R-B)^2}{R-B^2}\ge P\frac{1-B}{1+B}.
$$
Indeed the fraction decreases in $x<1$ in its domain, and increases in $R\ge1$ at $B$ since $B\ge P_0-(1-P_0)5/8>-1/2$. Thus $P(1-b)(1-v)\le v(1+b)$, impossible: already at $P_0$ left minus right has constant $3737/147000$ and discriminant $-435479/1128960000$ as a quadratic in $w$.

## Creation and removal

Let $H_k=h^2$ from the relevant row, except $H_5=23/250$ in 355. Take a top eigenvector of the form $\|g B\|^2$ in unit two-forms $g$, with eigenvalue $d$. Put it in paired coordinates with nonnegative weights $r_i$ of squared sum one [R] and let $S=\sum_i r_i$. Testing at $\omega/\sqrt{13}$ and retaining the eigenvector gives
$$
 d S^2/13\le d_0-1+H_k,\qquad d_0=(k+1)(13-k)/13 .
$$
Indeed on the levels of $B$ the top squared raising factors are $d_0,d_0-1$. The phase of the equal pairing form does not affect this argument.

As in [H], $d\le 1+k S^2/(4(k+1))$. To see this, sample an input determinant with probabilities the squared coefficients. Let $J,Q$ sum $r_i,r_i^2$ respectively over occupied pairs, counting singletons as half. Weighted Cauchy–Schwarz at each output in pair addition charges the summand adding an empty pair $i$ at most $r_i(J+r_i)$ times the input probability, since $J+r_i$ bounds the sum of eligible weights. Sum over empty pairs to get at most $J(S-J)+1-Q$. Use $J^2\le kQ$ and maximize in $J$.

Thus $4(k+1)d(d-1)\le13k(d_0-1+H_k)$, and also $d\le d_0$ by [R]. These imply the table. Applying the same argument to the signed conjugate complement (absolute paired overlap unchanged) at $k=8$ gives the stated removal bound for ten-forms in 355.

# Linear coordinates and matrices

Write
$$
 T_s(A,B)=\operatorname{Tr}R_s(A)R_s(B),\qquad
 S_r(A,B)=\sum_{|I|=r}\|A\iota_I B\|^2 .
$$
We use actual degrees interchangeably with the corresponding inputs. The coordinates are the constant $e=1$ and blocks of nonnegative weights of sum one. For each unordered pair $p\le q$ of distinct **or identical** degrees in $D$, use one block with indices
$$
 \max(0,p+q-26)\le j\le p,\qquad j\ \text{even if }p=q .
$$
For either order $a,c$ of $p,q$ the coefficients in this block, zero in other blocks, are
$$
 \begin{aligned}
 T_i(a,c):&\quad \sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c):&\quad \binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
 \end{aligned} \tag{2}
$$
Binomials outside range are zero. These are the two-copy formulas in [D, H]. In particular $S_0(a,c)=\|AC\|^2$. For the dimension cutoff, $E=\sum L_{e_i}\otimes\iota_i$ has commutator $[E^*,E]=c-a$ in this bidegree. Recursively splitting off $\ker E^*$ gives orthogonal strings from first degree $j$ and second degree $p+q-j$, which must be at most 26. The weights are the squared component norms. On a starting vector $v$, $E^*E^s v=s(p+q-2j-s+1)E^{s-1}v$. Thus applying $E^{c-r}/(c-r)!$ gives the second coefficient after squaring; fixing the second output determinant gives the definition of $S_r$. The expansion $S_r(a,c)=\sum_i(-1)^i\binom{c-i}r T_i(a,c)$ follows by the split formula and counting removals in each column. Inversion as in [D, (6)] gives the first coefficient and shows the weights are the same in either order. For identical inputs $T_p=1$ has coefficient $(-1)^j$, forcing the asserted parity. No such deletion is made on mixed blocks.

The matrices
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}
 \frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}{\binom{26-2l}{i-l}}M_l(a,c)
 \tag{3}
$$
are positive semidefinite for $0\le i\le8$, indexing distinct degrees $a$ with $i\le\min(a,26-a)$. This is the lift in [D, (7)]: take the Gram of components in the kernel of common-index contraction $\mathcal C(K)=\sum_i\iota_i K\iota_i^*$. Indeed $\mathcal C R_i(A)=(a-i+1)R_{i-1}(A)$ and $[\mathcal C,\mathcal C^*]=26-2l$ on degree $l$. The divided lift $(\mathcal C^*)^{i-l}/(i-l)!$ of a kernel component has squared norm factor $\binom{26-2l}{i-l}$ and coefficient $\binom{a-l}{i-l}/\binom{26-2l}{i-l}$ by contracting back. Moving adjoints gives orthogonality across starting levels. This proves (3).

## Scalar transfers

Use $\phi(a,b,c)=f_{a/2,b/2,c/2}$ for even actual degrees. For any even $r$ with $0<r\le a$ and unit $r$-form $g$, norming the $A$ slot and using the largest ratio gives
$$
 F\|L_g^*A\|^2=\|gBC\|^2\le R\,\phi(a-r,b+r,c)\|gB\|^2 .
 \tag{4}
$$
Test against all $r$-split columns of $X_i$ for $i\ge r$. Dividing by $R$ gives
$$
 f T_r(a,i)\le\phi(a-r,b+r,c) S_{i-r}(b,i) .
$$
The index $i$ may equal any of the slot degrees satisfying the size condition.

## Joint matrices

For designated $B$ sort the other slots as $a\le c$. Take $r\in\{1,2,4,6\}$ with $r\le a$. Use Hilbert–Schmidt inner products between the three matrices of columns
$$
 H_A(I)=(\iota_I A)C/\sqrt F,\quad H_C(I)=A(\iota_I C)/\sqrt F,\quad V(I)=\iota_I(AC)/\sqrt F .
$$
With $n=(\binom ar,\binom cr)^t$ and $d_0=\binom{26-b}r$, their Gram matrix is
$$
 \mathcal A=\begin{pmatrix}G/F&n\\n^t&d_0\end{pmatrix},\qquad
 G=\begin{pmatrix} S_r(c,a)&g_0\\g_0&S_r(a,c)\end{pmatrix},\qquad
 g_0=\sum_{i=r}^a(-1)^i\binom ir T_i(a,c).
 \tag{5}
$$
The Gram $Z$ after applying $V^*$ on the left has upper block $(T_r(i,j))_{i,j=a,c}$ (both positions even if equal) and
$$
 Z_{13}=S_{a-r}(b,a),\quad Z_{23}=S_{c-r}(b,c),\quad
 Z_{33}=\sum_{i\le\min(b,r)}(-1)^i\binom{26-b-i}{r-i}S_{b-i}(b,b).
$$
These identities are [H, Joint contraction matrices]. The proofs there use only even degrees, slot norming and the ambient dimension in the binomials. In detail, $V^*H_A=\overline{R_r(A)}$ by moving removal to multiplication in $\langle\iota_I(AC),(\iota_J A)C\rangle/F$ and norming, and similarly for $C$. Also $V^*V=\overline{R_r(AC/\sqrt F)}$ with $AC/\sqrt F$ the signed conjugate complement of $B$. Thus its unbarred reduction paired against $R_r(X_i)$ gives $S_{i-r}(b,i)$ by summing squared creation norms. Pairing against itself and expanding the corresponding $S_{26-b-r}$ by the alternating formula gives $Z_{33}$. Tracing gives the last column of $\mathcal A$.

For the cross entry the determinant expansion of $\langle(\iota_I A)C,A(\iota_I C)\rangle$ matches four blocks of sizes $a-r-k,k,r+k,c-r-k$ in order on the left, interchanging the middle two on the right. Reordering the two $A$ coefficients to put their $r+k$ split indices first gives sign exponent $k(r+k)+(a-r-k)(r+2k)\equiv r+k\bmod 2$. Sorting the $r$ removed indices with the $k$ crossing indices contributes the same sign twice. Choosing those $r$ indices gives $\binom{r+k}r$, leaving the trace $T_{r+k}$, as in [H, (6)].

Set $J=G-Fnn^t/d_0\succeq0$ by projection off $V$, and $W=vv^t/d_0$ with $v=(n^t,d_0)^t$. Then the following **linear** matrix is positive semidefinite:
$$
 P_{br}=\delta\left(\frac{J\oplus0}{f}+\tau W\right)-Z,\qquad
 (\delta,\tau)=
 \begin{cases}
 (1,e)&r=1,\\
 (D_*(b),e)&r=2,\\
 (\phi(b,r,26-b-r),F/f)&r=4,6.
 \end{cases} \tag{6}
$$
Indeed $Z\preceq\|V\|_{\rm op}^2\mathcal A$ and the squared norm is the maximum of $\|gB\|^2$ for unit $r$-forms by complementation. For $r=1,2$ use the elementary one-orbital bound or (1), then replace $J/F$ by $J/f$. For $r=4,6$ use the largest ratio bound $R\delta$ on the squared norm; multiplication by $R$ makes the top denominator $f$ and the remaining factor $\tau=F/f$.

# Spectral test

In 337, 346, 355 and 445 we add one inequality. The spectator $b$ and constants are as follows, in actual degrees.
$$
\begin{array}{c|ccc|ccc}
 &a&b&c&L&K&U\\\hline
337&6&14&6&49/40&26.1893&33/13\\
346&6&12&8&96/85&28.8456&73/26\\
355&10&6&10&11/16&33.196&3.262\\
445&8&10&8&1&31.2237&40/13
\end{array}
$$

Take an orthonormal eigenbasis $g$ of $Y=(R_2(A)+R_2(C))/2$. For each member put
$$
 u=\langle g,Yg\rangle,\qquad d=\|gB\|^2,\qquad
 t=\operatorname{Tr}\rho_g(\rho_A+\rho_C)/2,\qquad z=\|L_g^* B\|^2 .
$$
Then $0\le u\le U$ by [R] averaged on the two slots, except in 355 where we use the stronger bound following (1). Write $m=(a+c)/2$ in this section only. By the split identity, $d=2t-1+z$, since $\operatorname{Tr}(\rho_g\rho_B)=2-2t$. We claim
$$
 \begin{aligned}
 d&\le m-(m-1)t,\\
 d&\le L-1+(2-L)t+Lu,\\
 d&\le t+K/(4u)\qquad (u>0).
 \end{aligned} \tag{7}
$$
For the first estimate use paired coordinates for $g$ as before. Each determinant after removal from $B$ touches at least $b/2-1$ pairs. Cauchy–Schwarz over at most $m+1$ eligible removed pairs gives $z\le(m+1)(1-t)$ since each joint occupation is at most the mean of the two occupations. For the second, apply (4) with $B$ losing two indices, and $A$ or $C$ gaining them. Add after dividing by the two trial ratios, obtaining
$$
 z\le L(1-t+u),\qquad
 L=\frac{2}{f/\phi(a+2,b-2,c)+f/\phi(a,b-2,c+2)}.
$$
Here the mean squared creation on the receiving slots is $1-t+u$ by the split identity.

Finally let $S$ be the sum of weights in $g$. At the equal two-form in its paired basis, retain the eigenvector $g$ of $Y$. The squared lowering factors for half-degree $i$ on levels $l$ are $(i-l)(14-i-l)/13$. Thus
$$
 u S^2\le K=\frac12\sum_{i=a/2,c/2}\big(i(14-i)-13(1-H_i)\big)
$$
with both positions counted. For removal from $B$, let $W,V_0$ be the sums of weights and squared weights over whole pairs in a sampled determinant. Weighted Cauchy–Schwarz gives $z\le\mathbb E[(S-W)W+V_0]\le S^2/4+1-t$: on removing $i$ the eligible weight sum at the output is at most $S-W+r_i$ and $\mathbb E V_0\le1-t$. This proves (7).

In particular
$$
 d\le 1+\alpha u,\quad d\le1+\beta/u\ (u>0),\qquad
 \alpha=\frac{(m-1)L}{m+1-L},\quad \beta=\frac{(m-1)K}{4m},
 \tag{8}
$$
by combining the first bound of (7) with the other two.

## The summed inequality

Let $\nu=(\binom a2+\binom c2)/2$, $d_0=\binom{a+c}2$. Use $G$ from (5) at $r=2$. Then
$$
 \sum_g \frac{u^2}{d}\ \le\
 \frac{\sum_{i,j=1}^2G_{ij}}{4 f}
 -\left(\frac Ff-e\right)\frac{\nu^2}{d_0}.
 \tag{9}
$$
For each $g$, evaluate the three maps at its conjugated coordinates. The inner product of the last output with the mean of the first two is $u$, and the last squared norm is $d$. In particular $d=0$ forces $u=0$ and we set $0/0=0$.
 By Cauchy–Schwarz, summing gives an upper bound $\sum G_{ij}/(4F)$. Its excess over $\nu^2/d_0$ is nonnegative by $J\succeq0$. Multiplying just the excess by $F/f$ gives (9).

We need lower estimates for the left side. In each row below divide the eight integers by $10^7$ to give $p,q,v,z',g',h',w,i'$ respectively. Use row ending in 1 if at most one $u$ is at least $6/5$, and row ending in 2 otherwise. For 355 always use 3552, whose last coefficient is zero.

~~~
3371  -749 3663058 -330397 0 3129997 -665707 0 -3036680
3372  -469 3663611 -333950 0 1932207 -384783 0 965793
3461  -1585 4026227 -394907 0 3188016 -758226 0 -4037364
3462  -607 3968079 -391048 0 1936515 -419902 0 998846
3552  17347 639406 -210258 -74329 5700582 -4360308 5863526 0
4451  -1489 3889964 -369271 0 3091304 -701899 0 -4309520
4452  -864 3986631 -393403 0 2052380 -451483 0 1202644
~~~

For each direction we have
$$
 \frac{u^2}{d}\ge
 p+qu+vd+z't+g'u^2+h'ud+wut+i'{\bf1}_{u\ge6/5}.
 \tag{10}
$$
Here are the finite details. The coefficient of $t$ is zero except in 3552. In that case, when $z'+wu\le0$, substitute the lower bound $(d+1-L-Lu)/(2-L)$ on $t$ from (7). For the other sign use $(1+d)/2$ on $0\le d\le1$ (since $z\ge0$) and $(10-d)/9$ on $d\ge1$ by (7). This increases the right side to $B(u)-A(u)d$. Split $[0,U]$ at $6/5$ and in 3552 also at $-z'/w$, with each side's formula fixed up to both endpoints. At $d=u=0$ the indicated $B(0)$ is negative.

It remains to check $G_0(d)=u^2+A d^2-B d\ge0$ for $d>0$. Let $l$ be the lower endpoint (zero or one). Test $G_0(l)\ge0$ and at least one of:

* $A\ge0$ and either $2Al-B\ge0$ or $4u^2 A-B^2\ge0$;
* for some upper bound $D$ in (8), or $D=1$ when in the branch $d\le1$, $G_0(D)\ge0$ and either $A\le0$ or $2AD-B\le0$.

These suffice by the minimum of a quadratic on an interval. Clear denominators for $1+\beta/u$ by $u^2,u$ respectively. For each polynomial sign on $[s,t_0]$, use nonnegative coefficients in
$$
 (1+x)^4 P((s+t_0 x)/(1+x)).
$$
At $u=0$ the reciprocal bound is not needed: for $d>0$ take the limit from positive $u$ with fixed $d\le1$. Degree is at most four. When the tests do not yet certify a whole interval, bisect and retry on each half. In the displayed row order (both branches counted for the positive $t$ coefficient) the numbers of terminal intervals are $29,31,24,27,26,30,32$. The largest depth is 14. The program scalar26.py does these steps by interpolation at 0 through 4 and subdivision of Bernstein coefficients.

Thus (9)'s right side minus the dot product of this row with
$$
 \left(
 325 e,\ \nu e,\ d_0 e,\ \frac{25(a+c)}2 e,\
 \frac14\sum_{i,j=a,c}T_2(i,j),\
 \frac12\sum_{i=a,c} S_{i-2}(b,i),\
 \frac14\sum_{i=a,c}(i-1)(i e-T_1(i,b)),\ j_* e
 \right)
$$
is nonnegative. Here $j_*$ is the final digit of the row label.
 Indeed the first seven entries sum the corresponding monomials over the eigenbasis, counting repeated slots twice. For $ud$ pair $Y$ with the reduction of the complemented spectator. For $ut$ use $\rho_A+\rho_C=I-\rho_B$ and count $i-1$ partners per occupied orbital in a two-split; the unweighted sum of one-body matrices of a two-form basis is $25 I$. The last term is a lower bound after multiplication by the signed coefficient, by the count convention. Call this linear inequality **atom**.

# Separation by integer matrices

The accompanying **sharp26.json** gives ten lists of terms. The first three digits are the triple, followed by the spectral row digit (0 for the three cases without this test). We specify the entire arithmetic; no optimization is needed to check it.

In linear expressions set $F=S_0(D_1,D_2)$, using the first two actual degrees. Each term is a name followed by its integer arguments in the order below and then a multiplier. The following two expressions vanish and have unrestricted integer multipliers:

* **one** $a$: $\sum_{i\in D}T_1(a,i)-a e$, counting all three positions;
* **f** $a,b$: $S_0(a,b)-F$ for two slots.

These scalar expressions are nonnegative with nonnegative integer multipliers:

* **F**: $F-fe$; **t** $a,b,i$: $T_i(a,b)$;
* **tr** $a,b,r,i$: $\phi(a-r,b+r,c)S_{i-r}(b,i)-fT_r(a,i)$ by (4);
* **diag** $a$: $\phi(a,a,26-2a)F/f-S_0(a,a)$ by the largest ratio;
* **atom**: the spectral inequality just obtained.

Finally **M** $i$ and **P** $b,r$ stand for (3) and (6). For **M** order the eligible distinct degrees increasingly. For **P** use the two remaining slots in increasing degree order followed by the product, retaining three positions even with repetitions. Each multiplier here lists the upper triangle of a symmetric integer matrix in row order; take the trace of the product, counting off-diagonal terms twice. All these integer matrices have positive leading principal minors, checked by determinant expansion.

Add all the terms for a list; the result must be nonnegative. Compute the coefficients $c_0,c_{pqj}$ by evaluating this sum on each coordinate vector using (2), with only the chosen coordinate one, all others zero, including $e=0$ on weight coordinates. The first column of numbers counts the weights, the second gives the floor of
$$
 -c_0-\sum_{p\le q}\max_j c_{pqj}
$$
over the blocks. These floors are positive:
$$
\begin{array}{c|r|r}
2380&30&1518682320929\\
2470&34&14538802826758\\
2560&37&26437254264461\\
3371&18&27739950280472\\
3372&18&51290995179503\\
3461&39&3984622739782\\
3462&39&7563544974134\\
3552&17&1816082561722\\
4451&20&12923827927194\\
4452&20&34066041234130
\end{array}
$$
Since $e=1$ and the nonnegative weights sum to one **in each block**, this forces a strictly negative value. That is the required contradiction in every case.

The proof files are sharp26.json, verifysharp26.py and scalar26.py. The Python scripts use exact fractions and assertions. The auxiliary replaysharp26.py (SymPy) rebuilds all 282 coordinates by triangular inversion, a signed string coefficient and lifted complement traces, checks the interval inequalities using real roots and tests mutations. The determinant diagnostics in checksharp26.py are additional checks. The proof does not rely on the numerical search for the integers.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7. For the recent asymptotic bound see [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/f046672a851d285e71670ec622f0d29aa079c15b) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/f046672a851d285e71670ec622f0d29aa079c15b/extension.pdf); [D] [Reduction and two-copy formulas](https://github.com/DelicateNorman/pc-90157/blob/f046672a851d285e71670ec622f0d29aa079c15b/reduction24.pdf); [H] [Sharp 24-orbital result](https://github.com/DelicateNorman/pc-90157/blob/f046672a851d285e71670ec622f0d29aa079c15b/sharp24.pdf).
