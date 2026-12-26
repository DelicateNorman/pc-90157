---
title: "Yang pairing for every even split of 34 fermions in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Exact value

On $\mathbb C^{56}$ use ordinary exterior multiplication with increasing determinants orthonormal. For a complex unit $N$-form $Z$ use $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ with $|I|=h, |J|=N-h$, linear in $Z$. Write $R_h(Z)=Z[h]Z[h]^*$ of trace $\binom Nh$ and $M(N,h)=\max_Z\lambda_{\max}(R_h(Z))$ [Q].

**Theorem.** For every $1\le k<17$,
$$
 M(34,2k)=\binom{17}k\binom{11+k}k\bigg/\binom{28}k.
$$
The new case, including the two complementary formulations, is
$$
 M(N,h)=\frac{285532}{483},\qquad
\begin{array}{rr|r}
 N&h&\operatorname{Tr} R_h\\\hline
 34&16,18&2203961430\\
 38&16,22&22239974430\\
 40&18,22&113380261800
\end{array}
$$
For these six entries equality holds precisely for paired powers up to basis and phase. This closes the half-percent gap in [H]. The general finite conjecture remains open here. See [F] for leading asymptotics.

For half-degrees $j=(8,9,11)$ let $F$ be the maximum squared modulus of the coefficient of a fixed unit volume in $A_0 A_1 A_2$ over unit inputs of degrees $2j_i$. Norming a split and taking signed conjugate complementation in the other slot identifies each entry in the table with $F$. Each maximizing state extends this way to a maximizing triple. The paired powers are
$$
 P_k=\omega^k/(k!\sqrt{\tbinom{28}k}),\qquad
 \omega=\sum_{i=1}^{28}e_{2i-1} e_{2i}
$$
in an orthonormal basis. They are preserved up to phase and complementary degree by signed conjugate complementation. Counting disjoint paired subsets gives
$$
 F\ge f=f(j)=\frac{\prod_i(28-j_i)!}{28!\prod_i j_i!}=\frac{285532}{483}.
$$
All other cuts at 34 follow by symmetry and [L,B,A], for $k\le5, k=6,k=7$ respectively.

Suppose a maximizing triple is not simultaneously paired up to phases in a common basis. We use [H] with threshold $b_*=f$. Its overlap estimates from [S,I,P] need only this nonpairing hypothesis and $F\ge f$. With positive volume, for distinct $i,s,t$,
$$
 A_s A_t=\sqrt F\, *A_i,\qquad \sum_i R_1(A_i)=I,\qquad
 \sum_i|\langle P_{j_i},A_i\rangle|^2\le P=.37. \tag{1}
$$
The first two identities follow from norming and orbital variation [A]. The last inequality holds in **every** common frame. The six two-body caps, $\sigma=.569273096$, individual amplitude bounds $\eta=(.595,.560,.504)$ and simultaneous overlap tree of [H] are checked again. All decimals are exact.

# Active spaces

Let $U=\sum_i R_2(A_i)/3$. In an arbitrary pairing frame leave $d=1,2,3,4$ pairs outside and put $n=28-d$. Write $\omega_n$ for the active sum. We prove
$$
 \langle\omega_n,U\omega_n\rangle<C_d,\qquad
 (C_1,C_2,C_3,C_4)=(155.22,151.14,143.51,134.32).\tag{2}
$$
The main change is a joint estimate at $d=3$ which keeps the relative phases of two contributions to each outside four-form.

Use the components of [H] indexed by $(i,w,l)$ with $0\le w\le 2d$ outside particles, active primitive degree $l= w\bmod 2,w\bmod 2+2,\ldots,2j_i-w$ and raising index $r=j_i-(w+l)/2$. The active lift of a primitive $T$ is
$$
 \omega_n^r T/(r!\sqrt{\tbinom{n-l}r}),\qquad
 \iota_{\omega_n} T=0
$$
where $\iota$ denotes adjoint multiplication. Use $y_{iwl}$ for the norm of the entire component with its outside tensor. The squared norms sum to one in each slot and $\sum w y_{iwl}^2=2d$ by (1). Three times the left side of (2) is $\sum r(n-l-r+1)y_{iwl}^2$.

For $a=(i,w,l)$ with $l=0,1$ take $b=(s,u,p),c=(t,v,q)$ in cyclic slot order, $w+u+v=2d$, $|p-q|=l$. Write $r,h,k$ for the raising indices and $D=\max(p,q)$. Then $r+h+k=n-D$. Use
$$
 y_a\le\sum_{b,c}K_{abc}y_b y_c,\qquad
 K_{abc}^2=\frac{\binom{n-D}{r,h,k}^2\,\gamma B}
 {f\binom{n-l}r\binom{n-p}h\binom{n-q}k}.\tag{3}
$$
Here $\gamma=1$ for $l=0$, otherwise $\gamma=D$ except for $D=2$ with outside count zero or $2d$ at primitive degree two, when $\gamma=1$. For the sorted outside counts use
$$
 B(2,2,2)=B(2,3,3)=4/3,\qquad B(2,2,4)=3/2,
$$
and $B=1$ otherwise.

Indeed [H, Additional norming tests] proves (3) by collecting the divided powers. For $l=0$ the active primitive complement matches equal degrees isometrically. At $l=1$ each active $D$-set has at most $D$ choices of the one index, giving $\gamma$ by Cauchy even with correlated outside tensors. In the exception one uses the operator norm of a unit skew form as in [H]. The same proof works at $d=4$ once the outside volume norm is bounded by $\sqrt B$. A count zero or one costs at most one, and the two-particle theorem [Q] gives the even cases. For $(2,3,3)$ put the two-form in canonical pairs. Its multiplication on three-forms preserves the set of singly occupied pairs and their occupied indices, hence the corresponding blocks are orthogonal also in the output. Three singles allow at most one pair addition. One single leaves a two-form input on three remaining pairs, with multiplier norm at most one before exterior multiplication, giving squared product at most $4/3$ by [Q]. This covers all counts.

# A common derivative on six outside orbitals

Fix $d=3$. At $l=0$ denote the outside forms at $w=0,2,4$ by $B_{iw}$, multiplying the normalized active powers. Define
$$
 \beta_{iw}=\binom{25}{j_i-w/2}/\binom{28}{j_i},\qquad
 a_i=\sqrt{\beta_{i0}} B_{i0},\qquad X_i=\sqrt{\beta_{i2}} B_{i2},
$$
$$
 Z_i=|a_i|^2,\quad D_i=\|X_i\|^2,\quad A=\sum_i Z_i.
$$
These letters are local to this estimate. We claim
$$
 \left\|\sum_i\overline{a_i} X_i\right\|^2\le g(A),\qquad
 g(A)=A(P-A)^2/P,\quad 0\le A\le P.\tag{4}
$$
For any outside sum $\Omega$ of three orthogonal coordinate pairs, use the full pairing $\omega_{25}+\bar z\Omega$ on $|z|=1$. The three amplitudes form a vector polynomial $b(z)$ of degree at most three with constant $a$ and linear entries $\langle\Omega,X_i\rangle$. Its norm is at most $\sqrt P$ on the circle by (1), hence also inside by scalar projections. For $A>0$ the scalar polynomial $\langle a,b(z)\rangle/\sqrt{AP}$ maps the disk to the closed unit disk. Its derivative at zero has modulus at most $1-A/P$ by composing with the disk automorphism taking its constant to zero and using Schwarz's lemma. At $A=P$ it is constant by the maximum principle. Thus the squared overlap of the form in (4) with $\Omega$ is at most $g(A)$. In the canonical frame of this form take all three pair phases aligned. The sum of its nonnegative canonical coefficients dominates its norm. At $A=0$ the claim is immediate.

Write $Y_i=y_{i,4,0}$, and $E_i$ for the sum in (3) for this component restricted to positive equal primitive degrees $p=q>0$. Define
$$
 c_{is}=\frac{K_{(i,4,0),(s,0,0),(t,2,0)}}
 {\sqrt{\beta_{s0}\beta_{t2}}},\qquad r_i=(c_{is}c_{it})^{-1}.
$$
Use the symmetric formula for $K$ on these paired lines in either slot order. The norming equation projected onto the whole outside four-form space gives
$$
 Y_i\le\|c_{is}a_s X_t+c_{it}a_t X_s\|+E_i.\tag{5}
$$
Indeed apply the same isometric outside complementation to both paired terms. The active and outside degrees in them are even, so the two products enter with the same sign. The remaining terms have norm bounded by testing against an arbitrary unit outside form as in (3). The common factor $\sqrt{f/F}$ is at most one.

In a box with $Y_i\le R_i$, (5) implies $Y_i^2-2R_i E_i$ is at most the squared norm in (5), by squaring the positive part of $Y_i-E_i$. Multiply by $r_i$ and sum. The mixed terms are exactly those of the square on the left of (4). The factorials give $c_{is}/c_{it}=(26-j_t)/(26-j_s)$, so
$$
 \sum_i r_i(Y_i^2-2R_i E_i)+\sum_s Z_sD_s
 -\sum_{s\ne t}\frac{26-j_t}{26-j_s} Z_sD_t \le g(A).\tag{6}
$$
In particular the coefficient of $Z_sD_t$ for $s\ne t$ uses the slot of count zero first. All $r_i$ are rational, as follows also from this ratio and (3).

# Checking the four bounds

Read **sharp56.json.gz** in the order $[\mathcal T,\mathcal B,W,D',J',Y']$ of [H]. In $\mathcal B$ use [C] for $d=0,5,6$ and the tree format of [H] for $d=1,2,3,4$. We give the precise rules here, including the 40 new prices only at $d=3$.

Order components by $i,w,l$ and the tested components by $i,w$. For each tested norm use an initial interval starting at zero. Its upper endpoint is 1 for $l=1$. For $l=0$ use the maximum $K$ from (3) rounded up by $(1+\lfloor 10^4 K\rfloor)/10^4$, since the two lists match one-to-one and Cauchy applies. Read each tree in preorder. A pair of integers $[a,h]$ splits tested index $a$ (zero-based) at $h/10^4$, strictly inside its current interval, using closed children, lower first.

At a leaf $[m,z]$ take the prices $m/10^{11}$, the first four unrestricted and the others nonnegative. Use the first 19 rows of [H] in order, with the twentieth row [C, (2)] at $d=2$ only. These are the four mass identities, two overlap tests per slot, then nine moves on powers of the active pairing, then the optional four-orbital bound. Each move of one or two pairs uses $f(j')/f$ for its destination $j'$ as in [C]. Append three rows per test for its interval $[L,R]$,
$$
 y_a^2\le R^2,\qquad -y_a^2\le-L^2,\qquad
 y_a^2-(L+R)\sum_{b,c}\widehat K_{abc}y_b y_c\le-LR .
$$
These follow from $(y_a-L)(y_a-R)\le0$ and (3), using upper rounding $\widehat K=(1+\lfloor 10^{14}K\rfloor)/10^{14}$.

At $d=3$ add the following rows.

* For $s,t=0,1,2$ in lexicographic order put $u=Z_s,v=D_t$. Their bounds $[x,y],[q,r]$ are the squared component intervals scaled by $\beta_{s0},\beta_{t2}$ respectively. Add $-(u-x)(v-q)\le0$, $-(u-y)(v-r)\le0$, $(u-x)(v-r)\le0$, $(u-y)(v-q)\le0$ in that order.
* Add (6) four times, replacing $K$ in $E_i$ by $\widehat K$ and $g(A)$ by $g(p)+g'(p)(A-p)$ at $p=P/3,.15,.17,P/2$ in order. Each tangent exceeds or equals $g(A)$ since the difference is $(A-p)^2(2P-2p-A)/P$.
* After weighting all rows, move constants to the right. Eliminate each product with coefficient $b$ on the left by adding $\max(0,-b)$ to the right and dropping the product, since $0\le Z_sD_t\le1$.

Subtract the sum of gains from the left, representing each mixed term by equal halves in a symmetric matrix $Q$. Check the right side is strictly below $3C_d$. All off-diagonal entries are nonpositive. The direct check verifies $z>0$ and $Qz>0$, hence strict diagonal dominance after scaling both sides by $\operatorname{diag}(z)$. The replay reconstructs $r_i$ by exact square roots and checks positive pivots independently, rounding down at scale $10^{25}$ initially and after each Schur update as in [H]. This proves (2).
$$
\begin{array}{c|rrrr}
 d&\text{components}&\text{couplings}&\text{leaves}&\text{pivots}\\\hline
 1&87&209&31&2697\\
 2&137&523&64&8768\\
 3&181&947&89&16109\\
 4&219&1455&14&3066
\end{array}
$$

# Spectral and terminal comparisons

Use [H,C] with $H=5.8855,\ x=1.086,\ \tau=19/21$. For a leading eigenvalue $y\ge H$ of $U$, let $w_i$ be the nonnegative canonical coefficients of a unit eigenmode multiplied by $\sqrt y$, in decreasing order. The direction test bounds each by $\sqrt{HG(H)}$, where
$$
 G(t)=\frac{1/3+\tau t}{1/2-t+(3/2+3\tau)t^2}.
$$
Both $G,tG$ decrease above $x$ by expansion at $x$. The square of the first $n$ terms' sum is at most $\langle\omega_n,U\omega_n\rangle$ by the spectral expansion. Use (2) and the other three prefix rows as specified above. The two concave majorant calculations of [C], rounding roots upward at eight and ten places, both give a sum of squared increments below $H-.00032$. Indeed if the increments are $v_i$, summation by parts gives $y=\sum w_i^2\le\sum w_i v_i$, contradicting Cauchy.

For $s\ge2$ modes above $x$ with sum $T\ge H+(s-1)x$ and $V=T+s/3$, the orbital estimate [A, (2)] as in [C] would give
$$
 3T^2/28+3V^2/56\le T+s/9+s(T+V)/28+(B_s-s^2/28)/4.
$$
Use $B_2=3(.0724)+.3002$ and $B_s=.3002s^2$ otherwise since $G(x)<.3002$ and $G((H+x)/2)<.0724$. At $s=2,T=H+x$ the left minus right is $3777569/2016000000$ with derivative $65487/56000$. For $s\ge3$ the six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay checks the sharper comparison from [C] for every count. Hence $\sum(y_i-x)_+\le H-x$ for the eigenvalues of $U$. At $p=119/1134$ this implies
$$
 \operatorname{Tr}[(U-pI)^2(U-xI)]\le(H-p)^2(H-x).
$$

Finally use the exact linear comparison of [P,C] with $b_*=f$ and these $H,x$. The rows apply since $F\ge f$. The three permutation moves have ratio one and all other moves use $f(j')/f$ at their solved destinations. No move to $(8,10,10)$ or $(9,9,10)$ is used. Multiply the entries of $Y'$ outside the zero-based list $J'$ by $D'$. The first five prices are free. Both calculations verify 855 entries, 228 positive definite blocks including scalars, 397 positive pivots and 114 vanishing coefficients including the constant. This is impossible since all terms are nonnegative with a strictly positive price on the constant one. Thus every maximizing triple is simultaneously paired, proving the theorem.

# Reproduction

Keep earlier modules and the compressed certificate in place. Use Python 3.10+ with assertions enabled. The first two commands verify the proof. The last two run controls, including corrupted records, small exterior products and tests of the complex conjugation in (4).

~~~sh
python3 -B verifysharp56.py
python3 -B replaysharp56.py
python3 -B checksharp56.py
python3 -B checkdisk56.py
~~~
# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477) and [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/percent56.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/cov56.pdf).
* [M] [A whole primitive-one space](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/middle82.pdf).
* [H] [Half-percent bound and interval tests](https://github.com/DelicateNorman/pc-90157/blob/0d788939aaa675b494ff415f6923406cec351df8/half56.pdf).
