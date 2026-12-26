---
title: "A half-percent bound on all even splits of 34 fermions in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# The bound

Use ordinary exterior multiplication and orthonormal increasing determinants in $\mathbb C^{56}$. For a unit complex $N$-form $Z$ put $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$, linear in $Z$, with $|I|=h$, $|J|=N-h$. Write $R_h(Z)=Z[h]Z[h]^*$ and $M(N,h)=\max_Z\lambda_{\max}(R_h(Z))$. Its trace convention is $\operatorname{Tr}R_h=\binom Nh$ [Q].

**Theorem.** For $1\le k<17$ set $f_k=\binom{17}k\binom{11+k}k/\binom{28}k$. Then
$$
 f_k\le M(34,2k)<\frac{201}{200}f_k.
$$
For $k\notin\{8,9\}$ the left endpoint is attained as the maximum. In the other case, including its two complementary formulations, we obtain
$$
 \frac{285532}{483}\le M(N,h)<\frac{4782661}{8050}.
$$
$$
\begin{array}{rr|r}
 N&h&\operatorname{Tr} R_h\\\hline
 34&16,18&2203961430\\
 38&16,22&22239974430\\
 40&18,22&113380261800
\end{array}
$$
The relative upper gap in [C] was $0.75\%$. The new gap is $0.5\%$. Whether the paired trial is sharp in the table remains open here. See [F] for leading asymptotics.

## Setup

Use the reduction in [P]. Signed conjugate complementation and maximizing over both inputs of a split identify each row with a single volume problem. Write $F$ for the maximum of $|[A_0 A_1 A_2]|^2$ on complex unit forms of degrees $2j_i$, where brackets take the coefficient of a fixed unit volume and $j=(8,9,11)$. For triples of sum 28 put
$$
 f(j)=\frac{\prod_i(28-j_i)!}{28!\prod_i j_i!},\qquad f=f(j)=285532/483 .
$$
Counting splits of paired subsets gives the trial $f$. All other cuts of 34 follow from [L,B,A] as in [P].

Assume $F\ge b_*=(201/200)f$. Fix a maximizing triple. It cannot be simultaneously paired. Adjust phases so the volume coefficient is positive. For distinct $i,s,t$ we have
$$
 A_s A_t=\sqrt F\,*A_i,\qquad \sum_i R_1(A_i)=I
$$
by norming and the one-orbital derivation on volume [A]. Put $U=\sum_i R_2(A_i)/3$.

We use [C] with $H=5.92$, $x=1.06$ and the same $\tau=19/21$. We keep $\sigma=.569273096$, $\eta=(.595,.560,.504)$ and $P=.37$. The six two-body caps $W$ and the simultaneous overlap tree $\mathcal T$ from [C] are checked again. The tree bounds the sum of squared paired amplitudes by $P$ in every common frame. The proof of [C, (2)] still applies because it requires only $F\ge f$ and the overlap bounds. All decimal constants are rational.

# Additional norming tests

For $d=1,2,3$ leave $d$ outside pairs and let $n=28-d$. Fix an orthonormal frame, and let $\omega_n$ be the sum of the $n$ active coordinate pairs. Write $\omega_n^{(r)}=\omega_n^r/r!$. Resolve each $A_i$ by outside particle count $w$ and active primitive degree $l$. On this component the active part is the isometric lift
$$
 T\longmapsto \omega_n^{(r)} T/\sqrt{\binom{n-l}r},\qquad
 r=j_i-(w+l)/2 .
$$
Here $T$ is killed by the adjoint of multiplication by $\omega_n$. The orthogonal strings and their normalizations follow by the pair commutator as in [I,M]. Use all $0\le w\le 2d$ and all $0\le l\le2j_i-w$ of the same parity as $w$. These have $0\le r\le n-l$. Write $y_{iwl}$ for the nonnegative norm of the full component, including its outside tensor. Thus
$$
 \sum_{w,l} y_{iwl}^2=1,\qquad \sum_{i,w,l}w y_{iwl}^2=2d.
$$

Test the component $a=(i,w,l)$ with $l=w\bmod 2$, so $l=0$ or 1. For the other slots $s,t$ in cyclic order use components $b=(s,u,p)$ and $c=(t,v,q)$. Require $w+u+v=2d$ and $|p-q|=l$. Write the raising indices in order as $r,h,k$ and put $D=\max(p,q)$, so $r+h+k=n-D$.

The following test is the ungrouped version of [M, A whole primitive-one space]:
$$
 y_a\le\sum_{b,c}K_{abc}\,y_b y_c,\qquad
 K_{abc}^2=
 \frac{\binom{n-D}{r,h,k}^2\,\gamma B}
 {f\binom{n-l}r\binom{n-p}h\binom{n-q}k}.\tag{1}
$$
Take $B=4/3$ if $w=u=v=2$, otherwise $B=1$. For $l=0$ use $\gamma=1$. For $l=1$ use $\gamma=D$, except that $\gamma=1$ if $D=2$ and the outside count of the degree-two primitive is zero or $2d$.

To verify (1), test the norming equation on the normalized component in slot $i$. The zero component already satisfies (1). For a paired active test, equal primitive degrees couple by isometric primitive complementation. For a primitive one-form the degrees must differ by one. Indeed multiplying a primitive by a one-form gives only a primitive and a single lift, since lowering twice gives zero. Collecting the divided powers gives the multinomial in (1), and division by $\sqrt F$ costs at most $1/\sqrt f$.

For the outside part, if any count is zero or one the volume norm is at most one by complementation and exterior multiplication by a one-form. The only other case is three two-forms in six orbitals, with squared norm $4/3$ by the two-particle theorem [Q]. This proves the outside bound including the endpoints.

For $l=1$, take the active product of the one-form and the smaller primitive. Each active $D$-set receives at most $D$ terms. Apply Cauchy on each such set using the outside bound, then sum the squares. Each disjoint choice of one index and a $(D-1)$-set occurs once. Project onto the active primitive space and pair isometrically with the remaining tensor, giving the factor $D$ even for correlated active and outside inputs. In the exceptional case the last tensor has a one-dimensional outside space. Its active primitive gives a skew bilinear form of operator norm at most one by the canonical form of a unit two-form [Q]. Expand the other two tensors in its left and right singular bases and apply Cauchy on matching terms. This gives $\gamma=1$. For $l=0$ the same matching argument on equal primitive spaces suffices.

# Three bounds on partial sums

We prove
$$
 \langle\omega_n,U\omega_n\rangle
 =\frac13\sum_{i,w,l} r(n-l-r+1)y_{iwl}^2<C_d,
 \qquad (C_1,C_2,C_3)=(155.5,151.5,145.7).\tag{2}
$$
The equality uses the lowering factors [C]. We specify the exact calculation to establish the strict inequalities.

For $l=0$, the two lists in (1) match one-to-one. Thus $y_a\le\max K_{abc}$ by Cauchy. Start its interval at zero with upper endpoint $(1+\lfloor10^4\max K_{abc}\rfloor)/10^4$. For $l=1$ use $[0,1]$. In a box where $y_a\in[L_a,R_a]$ we have the three inequalities
$$
 y_a^2\le R_a^2,\qquad -y_a^2\le-L_a^2,\qquad
 y_a^2-(L_a+R_a)\sum_{b,c}\widehat K_{abc}y_b y_c\le-L_aR_a .\tag{3}
$$
The last follows from $(y_a-L_a)(y_a-R_a)\le0$ and (1). Here $\widehat K=(1+\lfloor10^{14}K\rfloor)/10^{14}$. Upper rounding preserves (3) since the variables are nonnegative.

Read **half56.json.gz** as $[\mathcal T,\mathcal B,W,D',J',Y']$. For $d=0,4,5,6$ use exactly the prefix rows of [C]. In the three other entries of $\mathcal B$ read the following trees in preorder.

* Order components by $i,w,l$ increasing. Order the tested components by $i,w$ increasing. A pair of integers $[a,h]$ splits the interval of the zero-based tested index $a$ at $h/10^4$ into closed children, lower first. Check that the split is strictly internal.
* At a leaf $[m,z]$ divide the integers of $m$ by $10^{11}$. Take first the 19 coefficients in the prefix order of [C] (20 for $d=2$, including the covariance row). The different scale here applies to the entire leaf. Append the three prices of (3) per tested component, in the displayed order. The first four multipliers are free. Check all others nonnegative.
* Specifically the first four rows are the squared-mass identities above. Then take the two paired overlap bounds per slot and nine transfer tests from [C]. For $d=2$ add [C, (2)]. These rows are diagonal in the squared component norms. The row formulas and right sides are those of [C], including the two-pair moves and unit ratios on permutations. We recompute the multipliers in each leaf.

Write all inequalities with the constant on the right. Sum with the listed multipliers, including (3), and subtract the diagonal matrix of gains $r(n-l-r+1)$ from the resulting quadratic form. Call its symmetric matrix $Q$. Each mixed term of (3) contributes half its coefficient in each reflected entry. Check that the combined right side is strictly below $3C_d$.

The off-diagonal entries of $Q$ are nonpositive. The direct check verifies $z>0$ and $Qz>0$ entrywise, so scaling on both sides by $\operatorname{diag}(z)$ gives strict diagonal dominance with positive diagonal. The replay also checks positive pivots independently, rounding the upper triangle down at scale $10^{25}$ and rounding down after each Schur update. For a symmetric matrix with nonpositive off-diagonals this preserves a lower bound on the quadratic form on nonnegative vectors. Equivalently, as long as the pivots are positive, smaller entries give smaller Schur complements entrywise. Thus (2) follows.

$$
\begin{array}{c|rrrr}
 d&\text{components}&\text{couplings}&\text{leaves}&\text{pivots}\\\hline
 1&87&209&7&609\\
 2&137&523&16&2192\\
 3&181&947&1&181
\end{array}
$$

# Applying the bounds

For a top eigenvalue $y\ge H$ of $U$, let $w_i$ be the decreasing nonnegative canonical pair coordinates of its unit mode multiplied by $\sqrt y$. As in [C] their first $n$ entries sum to at most $n\sqrt{HG(H)}$ with
$$
 G(t)=\frac{1/3+\tau t}{1/2-t+(3/2+3\tau)t^2}.
$$
Here $G,tG$ decrease above $x$ by expansion at $x$. Also the squared prefix sum is at most $\langle\omega_n,U\omega_n\rangle$. Use (2) at the three specified prefixes and the other four bounds from [C]. Both concave majorants of [C], with roots rounded upward at eight and ten places, give squared sums of increments below $H-.0014$. This contradicts $y\ge H$ by summation by parts.

Use the orbital inequality [A, (2)] as in [C]. For $s\ge2$ modes above $x$ with sum $T\ge H+(s-1)x$ and $V=T+s/3$, we would have
$$
 3T^2/28+3V^2/56\le T+s/9+s(T+V)/28+(B_s-s^2/28)/4.
$$
Take $B_2=3(.073)+.310$, $B_s=.310s^2$ otherwise, since $G(x)<.310$ and $G((H+x)/2)<.073$. The left minus right at $s=2,T=H+x$ is $5623/630000$ with derivative $1641/1400$. For $s\ge3$ all coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay checks the value and derivative for every count with the sharper test from [C]. This is impossible. With the leading bound this gives $\sum (y_i-x)_+\le H-x$, hence [C]'s cubic trace estimate at $p=119/1134$.

Finally take the terminal comparison of [P,C] with $b_*,H,x$ above. The three permutations still have ratio one. Other permitted moves use $f(j')/b_*$ at their solved destinations. No move to $(8,10,10)$ or $(9,9,10)$ is used. With the scaling of $D',J',Y'$ in [C], the two calculations verify 855 entries, 228 positive definite blocks, 397 positive pivots and 114 zero coefficients including the constant. This contradicts the strictly positive multiplier of the constant one. Therefore $F<b_*$.

# Reproduction

Keep the previous modules and compressed certificate in place. Use Python 3.10+ with assertions enabled.

~~~sh
python3 -B verifyhalf56.py
python3 -B replayhalf56.py
python3 -B checkhalf56.py
python3 -B checkstring56.py
~~~

The first two commands check the proof. The controls check six paired spectra and 37 move quantities and reject 168 changes. Additional controls count assignments for every coupling, verify 743 small string examples directly on determinants and check 69 examples with correlated outside factors.

\newpage

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477) and [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/percent56.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/cov56.pdf).
* [M] [A whole primitive-one space](https://github.com/DelicateNorman/pc-90157/blob/a77ba599886b5b28af585c6cc7dd577c18418fb3/middle82.pdf).
