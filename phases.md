---
title: "A phase test for Yang pairing and five improved bounds in 24 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · finite-dimensional partial result"
---

# Results

Use ordinary complex exterior multiplication, ordered determinants orthonormal, brackets for the coefficient of a unit volume vector and inner product linear in the second argument. Let $F_{abc}$ denote the maximum of $|[XYZ]|^2$ on unit forms of degrees $2a,2b,2c$ in $\mathbb C^{24}$, $a+b+c=12$. These are the sharp largest eigenvalues in [Q] for $(k,n-k,12-n)=(a,b,c)$ in any order, at trace $\binom{2n}{2k}$, by signed conjugate complementation in one slot. Write
$$
 P_j=\omega^j/\left(j!\sqrt{\binom{12}j}\right),\qquad
 \omega=\sum_{i=1}^{12}e_{2i-1}e_{2i}
$$
in any orthonormal basis. No pairing restriction is imposed on the competitors.

**Stability theorem.** Put $H=980/99$, the sharp value of $F_{444}$ from [B]. For a unit eight-form $W$ let $c=|[W^3]|/\sqrt H$ and $P=\max_{\rm bases}|\langle P_4,W\rangle|^2$. We prove
$$
 c\ge193/200 \quad\Longrightarrow\quad P>47/50 .
 \tag{1}
$$
This extends the range of [S, (1)] from $c\ge39/40$. We use the same moment method but now test a family of paired powers with variable phases. For $P\ge1/2$ we retain the estimate [S]
$$
 c\le g(P)=\sqrt P\,(9/14+5P/14)+(1-P)^{3/2}.
 \tag{2}
$$

**Bounds theorem.** In the five remaining cases in 24 orbitals:
$$
\begin{array}{c|c|c|c}
 (a,b,c)&\text{paired trial}&\text{new bound on }F_{abc}&
 \text{previous bound [S, M]}\\\hline
 (3,4,5)&98/11&\le31028417/3036000&\le980441/93150\\
 (3,3,6)&84/11&<8.3&<8.45\\
 (2,5,5)&147/22&<7.27&<7.4\\
 (2,3,7)&60/11&<5.675&<5.7241\\
 (2,4,6)&70/11&<6.817&<6.9186
\end{array}
$$
Decimals are exact. We do not prove sharpness in these cases.

# Reduction to a stationary eight-form

We use the paired levels of [B, S]. In degree eight the level $l$ for $\omega$ is the image of the isometry
$$
 U_l p=\frac{\omega^{4-l}p}{(4-l)!\sqrt{\binom{12-2l}{4-l}}},\qquad
 L_\omega^*p=0,\quad \deg p=2l ,
$$
where $L$ denotes exterior multiplication by the subscript. The levels for $0\le l\le4$ are orthogonal and exhaustive by $[L_\omega^*,L_\omega]=12-\deg$. Level zero is the paired line. We recall two consequences from [B]:

* The squared lowering factor of $L_{\omega/\sqrt{12}}^*$ on level $l$ is $(4-l)(9-l)/12$.
* Orienting volume to this basis, $[P_4 W^2]/\sqrt H$ for $W=\sum_l U_l p_l$ is
$$
 p_0^2+\frac12 C(p_1,p_1)+E,\quad
 C(p,q)=\left[pq\frac{\omega^{10}}{10!}\right],\qquad
 |E|\le\frac3{14}\sum_{l\ge2}\|p_l\|^2 .
 \tag{3}
$$
Indeed unequal levels vanish and the factors at positive levels are $\prod_{j=0}^{l-1}(4-j)/(8-j)$ times unitary symmetric forms. In a nearest basis after rephasing $W$ so $p_0=\sqrt P>0$, $C(p_1,p_1)=-\|p_1\|^2$ by the tangent calculation in [B].

If (1) fails, maximize $c$ on the compact region $P\le47/50$. As in [S], (2) is convex on $[1/2,47/50]$ with both endpoint values below $193/200$. This maximum is interior relative to the sphere and has $P<1/2$. Rephase and take the first variation in arbitrary complex orthogonal directions as in [S, (4)]. We obtain
$$
 [W^2 A]=\lambda\langle W,A\rangle,\qquad
 F=\|W^2\|^2=\lambda^2\ge F_*=\frac{1825201}{198000},\qquad
 \rho_W=I/3 .
 \tag{4}
$$
Here $\lambda=c\sqrt H$ and $\rho_W$ is the one-body matrix at trace eight. For the last identity, testing the occupied part of $W$ at a given orbital counts this orbital once in three equal positions. The modulus version of the slot identity is independent of phase or volume orientation.

In fact
$$
 \sqrt P<17/50 .
 \tag{5}
$$
When $P>0$, in a nearest basis (3) and (4) give
$c\sqrt P\le\max\{P+3(1-P)/14,(1-3P)/2\}$.
Dividing by $\sqrt P$, the first expression is convex in $\sqrt P$, the second decreasing, and both are below $193/200$ at $\sqrt P=17/50,1/\sqrt2$.

# A bound in every paired basis

Fix **any** paired basis and put $x=|p_0|^2$, $y=\|p_1\|^2$, $z=1-x-y$. We claim
$$
 36x+24y+14z\le123/5 .
 \tag{6}
$$
Suppose otherwise. Then
$$
 1/20<x<(17/50)^2,\qquad z<(6/5)x-3/50<2/25 .
$$
By (3)–(4) we have
$$
 |C(p_1,p_1)|/2\ge c\sqrt x-x-3z/14 .
$$
The sign in the nearest basis is not assumed here.

## Extracting a real direction

Let $J$ be the real matrix sending each $e_{2i-1}$ to $e_{2i}$ and $e_{2i}$ to $-e_{2i-1}$. Write $\mathcal J$ for the induced antilinear map on two-forms of $v\mapsto J\bar v$. This is an antiunitary involution fixing $\omega$. For primitive two-forms $C(p,q)=-\langle\mathcal J p,q\rangle$. Indeed on determinants the formula before imposing primitivity has the extra term $\langle\omega,p\rangle\langle\omega,q\rangle$: whole pairs must be distinct, and two singles require their respective partners with the sorting sign.

After multiplying $W$ by a phase we can assume $\langle\mathcal J p_1,p_1\rangle$ is real nonnegative. Write $p_1=D+iE'$ with $D,E'$ fixed by $\mathcal J$ and primitive. Then $\langle D,E'\rangle=0$, and
$$
 R^2:=\|D\|^2=(y+|C(p_1,p_1)|)/2
 \ge1/2-3x/2+(193/200)\sqrt x-5z/7>(77/100)^2 .
$$
For the last inequality use $z<(6/5)x-3/50$, concavity and the two endpoints for $x$ (at $1/20$ use $\sqrt x>11/50$).

With $\omega$ unchanged we may write
$$
 D/R=\sum_{i=1}^{12} d_i e_{2i-1}e_{2i},\qquad
 d_i\in\mathbb R,\quad\sum d_i=0,\quad\sum d_i^2=1 .
$$
Indeed for its skew coefficient matrix $B$, $J\bar B J^T=B$. Thus $BJ$ is Hermitian and commutes with $v\mapsto J\bar v$. In each eigenspace pair a unit vector with $J$ times its conjugate; these are orthogonal and the orthogonal remainder is invariant. This unitary change preserves $\omega$ (matrix $-J$) and puts $B$ in the claimed form. The coefficients of $E'$ on these twelve pairs are real since $\mathcal J E'=E'$.

## Testing the phases

Use the uniform distribution on four-subsets $I$ of $\{1,\ldots,12\}$. Put
$$
 \sigma^2=8/33,\quad S(I)=\sum_{i\in I}d_i/\sigma,\quad
 v=\sqrt{\sum_i d_i^4-1/12}\in[0,1].
$$
A function $a(I)$ represents the form supported on whole pairs with coefficient $a(I)/\sqrt{495}$ on $I$. Its squared norm is $\mathbb E |a|^2$. In these coordinates $1$ represents $P_4$ and $S$ represents $U_1(D/R)$, since $120/495=\sigma^2$. We have
$$
 \mathbb E S=0,\quad \mathbb E S^2=1,\quad
 |\mathbb E S^3|\le(13/16)v,\quad k:=\mathbb E S^4=11/4-(33/20)v^2,\quad |S|\le\sqrt{11}.
 \tag{7}
$$
For details, the probability that $j$ specified indices occur is $p_j'=\binom{12-j}{4-j}/495$. Thus the variance before standardizing is $p_1'-p_2'$, and the third moment is $(p_1'-3p_2'+2p_3')\sum d_i^3$. After standardizing this factor becomes $\sqrt{33/50}<13/16$; use $\sum d_i^3=\sum d_i(d_i^2-1/12)$. With $b=\sum d_i^4$, grouping by distinct indices gives the unscaled fourth moment
$$
 b p_1'+(3-7b)p_2'+6(2b-1)p_3'+(3-6b)p_4' .
$$
The maximum bound follows by Cauchy–Schwarz against the centered indicator of $I$, of squared length $8/3$.

Take $\tau=3/4$. The two functions $\exp(\pm i\tau S)$ represent unit paired powers: multiply pair $i$ by $\exp(\pm i\tau d_i/\sigma)$. Their difference divided by $2i$ represents $T=\sin(\tau S)$, so (5) gives $|\langle T,W\rangle|<17/50$.

Write $\mu=\mathbb E T$, $w=\mathbb E(ST)$. Taylor bounds give
$$
 \begin{aligned}
 |\mu|&\le M=\tau^3(13/16)v/6+\tau^5 k/36,\\
 \tau&\ge w\ge w_0=\tau-\tau^3 k/6,\\
 \|T-w S\|^2&=\|T-\tau S\|^2-(\tau-w)^2\le\tau^4 k/9-(\tau-w)^2 .
 \end{aligned}
$$
Indeed $|\tau S|<5/2$, so $\sin a$ differs from $a-a^3/6$ by at most $|a|^5/120$, and $\mathbb E|S|^5\le(10/3)k$. Also for $0\le a\le5/2$,
$$
 0\le a-\sin a\le a^3/6-a^5/120+a^7/5040\le a^2/3 .
$$
For $a>0$, after dividing by $a^2$, the polynomial is increasing and its endpoint suffices.

Since $T$ is real and supported on whole pairs, the contribution of $i U_1 E'$ has zero real part. The terms on levels at least two are orthogonal to $S$. Therefore
$$
 \begin{aligned}
 \operatorname{Re}\langle T,W\rangle
 &\ge Rw-\sqrt x|\mu|-\sqrt z\,\|T-wS\|\\
 &\ge (77/100)w-(17/50)M
    -\tfrac12\{\tau^4 k/9-(\tau-w)^2+2/25\}.
 \end{aligned}
$$
The last bound increases in $w\ge w_0>0$ since $\tau<77/100$. At $w=w_0$, subtracting $17/50$ gives
$$
 \frac{441045v^4+6527466v^2-1272960v+839125}{65536000}>0 .
$$
The quadratic part including the constant has negative discriminant. This contradicts (5) and proves (6).

# The moment contradiction

We give the substitutions into [S, Moment contradiction]. For each element $g$ of an orthonormal eigenbasis of the two-body reduction of $W$, at trace $28$, write $u=\|L_g^*W\|^2$ for its eigenvalue. Use paired coordinates for this unit two-form [R], with nonnegative weights summing to $s$. In this basis
$$
 u s^2\le 12\|L_{\omega/\sqrt{12}}^*W\|^2\le36x+24y+14z\le123/5 .
$$
The first inequality retains just the eigenvector $g$; the second uses the lowering factors. By [B, An upper bound on removal], $u\le2s^2/9+1/3$ since $\rho_W=I/3$. Hence $u(u-1/3)\le(2/9)(123/5)$ and $u<2511/1000$.

The moment inequality in [S] needs only (4). Namely, with $f(u)=F u^2/(u+1/3)-(11/5)u^2$,
$$
 \sum_g f(u)\le M(F)=6F-8-56^2/2024+(9/5)28^2/276 .
$$
Use $h=711/10000$. Directly
$$
 f(u)-f(h)-(u-h)f'(h)
 =(u-h)^2\left(\frac F{(1+3h)^2(u+1/3)}-\frac{11}5\right).
$$
The parenthesis is positive at $F=F_*$ and $u=2511/1000$, hence positive throughout. But
$$
 276f(h)+(28-276h)f'(h)-M(F)
$$
is increasing affine in $F$, and exceeds $1/1000$ at $F_*$. This contradicts the moment bound, proving (1).

# From the cubic to the mixed triple

In $\mathbb C^{22}$ fix a unit six-form $A$ and put $K=245/33=3H/4$. On eight-forms the symmetric bilinear form $b(U,V)=[AUV]/\sqrt K$ has norm $d\le1$ by [A]. We claim
$$
 |\langle U,V\rangle|\le5/12
 \quad\Longrightarrow\quad |b(U,V)|\le193/200
 \tag{8}
$$
for unit inputs. If $d<193/200$ this is immediate. Otherwise take the applicable row, dividing **all entries by 1000**:
$$
 \begin{array}{cc|ccc}
 l&r&p&a&e\\\hline
 965&975&940&908&939\\
 975&985&960&939&881\\
 985&1000&976&960&830 .
 \end{array}
$$
Here $l\le d\le r$. By Takagi factorization some unit $V_0$ has $|b(V_0,V_0)|=d$. Adjoin two orthonormal orbitals $i,j$, and take the unit form
$$
 W=ij A/\sqrt3+\sqrt{2/3}\,V_0 .
$$
Then $c=d$ by expansion. We have $P>p$ by (1)–(2), convexity and $g(p)<l$ in each row.

Let $\alpha$ be the maximum absolute overlap of $A$ with a normalized third pairing power in 22 orbitals. The two-orbital calculation of [S, A bilinear gap] gives $\sqrt P\le(\alpha+2)/3$. Thus $\alpha>3\sqrt p-2>a$. Restricting one argument of $b$ to the orthogonal complement of the fourth paired power in a nearest basis for $A$ gives norm at most
$$
 (4/7)\alpha+\sqrt{1-\alpha^2}\le (4/7)a+\sqrt{1-a^2}<e .
$$
This uses the paired relative factors in [A] and the full bound on the remainder as in [S].

For any two orthonormal inputs the sum of absolute diagonal values is therefore at most $d+e$. Indeed rephase to make both diagonals nonnegative. Make a unitary change in the first arguments putting one of them in the restricted subspace, and the conjugate change in the second arguments; bilinearity preserves the sum. Rephase $U,V$ to have $s=\langle U,V\rangle\in[0,5/12]$. The normalized sum and difference are orthonormal. Their absolute diagonal values enter the polarization upper bound with weights $(1+s)/2,(1-s)/2$; the first value alone is at most $d$. As $e<l$,
$$
 |b(U,V)|\le \frac{1+s}2 d+\frac{1-s}2 e
 \le(17r+7e)/24<193/200 .
$$
This proves (8).

Now take a maximizing triple $X,Y,Z$ in 23 orbitals of degrees $6,8,9$ with squared volume $J$. By [S, An intermediate odd dimension], choose an orbital basis with simultaneous occupations $6/23,8/23,9/23$. Write $X_{\bar i},Y_{\bar i}$ for projections avoiding orbital $i$ and $Z_i$ for its removal. The $Z$ slot functional gives
$$
 |[X_{\bar i}Y_{\bar i}Z_i]_{i^\perp}|^2=J(9/23)^2,
$$
and the three squared norms are $17/23,15/23,9/23$. Since
$\sum_i|\langle Y_{\bar i},Z_i\rangle|^2=\|L_Y^*Z\|^2\le1$,
the mean squared normalized overlap of the last two forms is at most $23/135<(5/12)^2$. Take just **one** orbital with overlap at most $5/12$ and apply (8) after normalization. Thus
$$
 J\le K\frac{17\cdot15}{23\cdot9}\left(\frac{193}{200}\right)^2 .
$$
Returning to 24 orbitals by the single projection in [S] gives
$F_{345}\le J(18\cdot16)/(24\cdot10)\le31028417/3036000$.

# The other four bounds

## Two six-forms

We specify the new rational certificate for the last argument of [S, Two six-forms and Scalar certificate]. If $F_{336}\ge H'=83/10$, the upper bound just proved gives
$L=(31028417/3036000)/H'=31028417/25198800$.
For the reduction in [S] take a diagonal maximizing triple of degrees $6,6,12$. With $u,t,d$ as there (not the cubic variables above), the bounds [S, (6)] apply:
$$
 0\le u\le5/2,\qquad
 2t-1\le d\le6-5t,\quad
 d\le L-1+(2-L)t+Lu,\quad d\le t+21/(4u)\ (u>0).
$$
Indeed the overlap estimate only requires $H'>84/11$, and only the transfer uses $L$. For $f=(u-d/5)^2/d$, zero at the origin, the sums over the two-body eigenbasis in [S] yield
$$
 \begin{aligned}
 &\sum u=15,\quad \sum d=66,\quad \sum(t-1/2)=0,\quad\sum u(t-1/2)=5v,\\
 &\sum f\le(3-4v+p)/H'-9/25,\quad
 p=\sum u^2\ge p_0+Cv,\quad v\ge0,\quad p_0=973/132,\quad C=80/63 .
 \end{aligned}
$$
Here $v$ is the one-body squared deviation in [S], $p_0=75/11+(5/6)(H'-84/11)$.

Use row $j=1$ if at most one $u$ is at least $127/100$, row $j=2$ otherwise. Divide the six coefficients by $10^6$:
$$
 \begin{array}{c|rrrrrr}
 j&b&c&h&k&r&e\\\hline
 1&-99960&11730&11498&129300&251220&-234190\\
 2&-64990&8035&7785&83950&150170&114945 .
 \end{array}
$$

We have
$$
 f\ge bu+cd+(h-ku)(t-1/2)+ru^2+e\,{\bf1}_{u\ge127/100}.
$$
Here is the exact scalar check, specializing [S, Scalar certificate]. For $d=0$ one has $u=0,t\le1/2$. For $d>0$ write
$$
 w=ku-h,\quad U=h/k,\quad V=(2/5+b)u+ru^2+e\,{\bf1}_{u\ge127/100}.
$$
Then the gap is $u^2/d+(1/25-c)d-V+w(t-1/2)$. When $w\le0$ use $t\le(d+1)/2$; when $w\ge0$ use respectively $t\ge(d-L+1-Lu)/(2-L)$ and $t\ge d-21/(4u)$. The resulting lower bounds are $u^2/d+A d-B$:
$$
 \begin{array}{c|c|c|c}
 & \text{range}&A&B\\\hline
 1 &[0,U]&1/25-c+w/2&V\\
 2 &[U,2.02467]&1/25-c+w/(2-L)&V+wL(1+2u)/(2(2-L))\\
 3 &[2.02465,5/2]&1/25-c+w&V+w(1/2+21/(4u)).
 \end{array}
$$
All $A$ are positive. In range 1 check $4A-(2/5+b+ru)^2>0$, and in range 2 through $1/2$ check $4u^2A-B^2>0$. Hence AM–GM suffices there. Above $1/2$, combining the respective lower bounds on $t$ with $d\le6-5t$ gives
$$
 d\le D=1+5Lu/(7-L)\quad\text{or}\quad d\le D=1+35/(8u)
$$
in ranges 2 and 3. Check $u^2-AD^2>0$ and $u^2+AD^2-BD>0$: the expression $u^2/d+Ad$ decreases up to $D$ and exceeds $B$ there.

For reproducibility, subdivide $[U,1/2]$ at
$0.14,0.15,0.155,0.16,0.17,0.18,0.20,0.30$.
Split the rest of range 2 at $1.27$, using each indicator value on its own closed interval. Multiply the two range 3 tests by $u^2$. For each test polynomial $G$ on $[a,b']$ expand
$$
 (1+s)^n G((a+b's)/(1+s)).
$$
Use $n=2,4$ for the two AM–GM tests and $n=3,4$ for the endpoint tests in ranges 2 and 3 respectively. All 74 coefficients per row are positive (verifyphases.py); this also covers both endpoints.

The indicator contributions sum to at least $je$, and $r>1/H'$. Hence after summation the lower bound exceeds the upper by at least
$$
 15b+66c+je+rp_0-(3+p_0)/H'+9/25+
 \left(C(r-1/H')+4/H'-5k\right)v .
$$
The constant and linear coefficients both exceed $1/1000$ in both rows. This contradiction proves $F_{336}<8.3$.

## Three four-form cases

For $R=F_{255}/(147/22)$ use [T, (1)]:
$$
 (98/11)R(21R-1)/(8R+12)\le F_{345}.
$$
Its left side increases for $R\ge1$ and at $F_{255}=7.27$ it exceeds the new upper bound by $258000883/28875396000$. For $\Phi_m(R)=R(mR-2)/(6R+9)$ use [M, (1)]:
$$
 \begin{aligned}
 (60/11)\Phi_{38}(F_{237}/(60/11))-F_{237}&\le F_{336},\\
 (70/11)\Phi_{41}(F_{246}/(70/11))&\le F_{336}+F_{345}.
 \end{aligned}
$$
The left sides increase above their trial inputs by [M]. At $5.675,6.817$ respectively they exceed the new bounds on the right by $23/182910$ and $132548837/36429368800$. This finishes the proof.

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/a93f827796d53f920ff53637f0bab7b42788b69b) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/a93f827796d53f920ff53637f0bab7b42788b69b/sharp22.pdf); [B] [Balanced 24-orbital theorem](https://github.com/DelicateNorman/pc-90157/blob/a93f827796d53f920ff53637f0bab7b42788b69b/balanced24.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/a93f827796d53f920ff53637f0bab7b42788b69b/ten24.pdf); [S] [Stability and bounds](https://github.com/DelicateNorman/pc-90157/blob/a93f827796d53f920ff53637f0bab7b42788b69b/stability24.pdf); [M] [Two mixed comparisons](https://github.com/DelicateNorman/pc-90157/blob/a93f827796d53f920ff53637f0bab7b42788b69b/mixedcuts24.pdf).
