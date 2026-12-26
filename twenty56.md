---
title: "The 16/20 and 20/20 Yang pairing bounds in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Two more cuts

Use ordinary exterior multiplication on $\mathbb C^{56}$ with increasing determinants orthonormal. For an arbitrary complex unit $N$-form $\Psi$, take $\Psi[h]_{I,J}=\langle e_I e_J,\Psi\rangle$ at $|I|=h, |J|=N-h$, linear in $\Psi$. Write $R_h(\Psi)=\Psi[h]\Psi[h]^*$ and $M(N,h)=\max_\Psi\lambda_{\max}(R_h(\Psi))$ [Q].

**Theorem.**
$$
 M(36,16)=M(36,20)=M(40,20)
 =\frac{\binom{18}8^2}{\binom{28}8}
 =\frac{495924}{805}.
$$
The traces are $7307872110$ at 36 and $137846528820$ at 40. Equality holds exactly for the normalized pairing powers
$$
 P_{N/2}=\frac{\omega^{N/2}}{(N/2)!\sqrt{\tbinom{28}{N/2}}},
 \qquad \omega=\sum_{a=1}^{28}e_{2a-1}e_{2a},
$$
up to orthonormal basis and phase. Thus the only even cut still left here in 56 orbitals at any particle number is the volume triple of half-degrees $(9,9,10)$, equivalently 18/18 at 36 particles or 18/20 at 38. The general finite question is open here. See [F] for leading asymptotics.

Indeed by maximizing against both sides of the split and taking signed conjugate complementation in the third slot, all three maxima of the theorem are the same maximum $F$ of the squared volume coefficient of $A_0 A_1 A_2$ for unit inputs of degrees $2j_i$, $j=(8,10,10)$. Each maximizing state extends to such a triple. For triples of sum 28 write
$$
 f(j)=\frac{\prod_i(28-j_i)!}{28!\prod_i j_i!}.
$$
Counting paired subsets gives $F\ge f=f(j)$, the stated value. Any sorted triple with largest entry at least 11 is settled by [L] or [D], as its two smallest entries sum to at most 17. With largest entry 10 only the two triples above are possible.

Suppose a maximizing triple is not simultaneously paired. Fix $A_0$ and polarize the symmetric product of the other two inputs as in [B]. Indeed $4AB=(A+B)^2-(A-B)^2$ and the parallelogram identity give a diagonal maximum with $A_1=A_2$. It remains nonpaired. If $A_0$ were paired, the other slots would be forced onto the paired lines in its basis. In fact, after division by $\sqrt f$, the primitive pairing factors for those slots at level $l$ are $\binom{10}l/\binom{18}l$ by [I], equal to one only at zero. Conjugate complementation preserves the pairing powers up to phase.

# Comparisons

Take the diagonal maximum with positive volume. Norming is still valid under independent variations. Use [A,S] with
$$
 U_i=R_2(A_i),\quad U=\sum_i U_i/3,\quad
 A_s A_t=\sqrt F\, *A_i,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,t,i$. Read **twenty56.json.gz** as $[\mathcal T,\mathcal B,W,D',J',Y']$ in the notation of [C]. All decimals are exact.

Use [S, (4)] and [I, simultaneous overlap test] as in [D] with
$$
 \sigma=.555555557,\qquad \eta=(.591,.524,.524),\qquad P=.35 .
$$
The six two-body caps $W$ use cases II, II, II, III, III, III. The tree $\mathcal T$ has 83 leaves below threshold and 851 quadratic tests, including the phase and level checks. Consequently in every common pairing frame, $|\langle P_{j_i},A_i\rangle|\le\eta_i$ and the sum of their squares in modulus is at most $P$.

For $j'=j+q(e_c-e_a)$ we use
$$
 R_{2q}(A_a)\preceq\frac{f(j')}{f} R_{2q}(*A_c)
$$
for the following moves, writing $ac$ for donor and destination.

* One pair uses $01,02,12,21$. In particular both transfers between the repeated slots require $(8,9,11)$, now supplied by [D].
* Two and three pairs use $01,02,10,12,20,21$. At two pairs $10,20$ are permutations and have ratio one.

Indeed for a test $g$ and remaining slot $s$, norming gives $F\|\iota_g A_a\|^2=\|g A_c A_s\|^2\le F_{j'}\|g A_c\|^2$, where $\iota_g$ is adjoint multiplication and $F_{j'}$ is the corresponding volume maximum. Every listed nonpermutation has largest entry at least 11. We exclude both moves to $(9,9,10)$.

## Mean eigenvalues

Set
$$
 H=\frac{137}{21}-.558=\frac{62641}{10500},\quad x=1.1,\quad \tau=19/21,
 \quad G(t)=\frac{1/3+\tau t}{1/2-t+(3/2+3\tau)t^2}.
$$
The direction count of [A,E] is at most $29-\min j_i=21$. Both $G,tG$ decrease above $x$ by expansion at $x$. If the top eigenvalue $y$ of $U$ were at least $H$, the decreasing canonical coefficients of its unit mode times $\sqrt y$ would each be at most $\sqrt{HG(H)}$. Their first $n$ terms have squared sum (square after summation) at most $\langle\omega_n,U\omega_n\rangle$ for the corresponding active sum of pairs.

For $d=0,\ldots,6$, $n=28-d$ use [C, Prefixes] without its covariance row. Divide row $d$ of $\mathcal B$ by $10^9$, taking three free constants $a_i$ and a free slope $u$, then nonnegative entries consisting of three consecutive pairs $(Z_s,W'_s)$ and the ten move prices in the order above for $q=1,2$.

At outside particle count $v$ and active primitive degree $l$, put $z=j_i-(v+l)/2$, $t=n-l-z$. The squared removal and creation factors on the normalized pairing power of order $q$ are
$$
 L_q=\binom zq\binom{t+q}q/\binom nq,\qquad
 R_q=\binom tq\binom{z+q}q/\binom nq .
$$
Check the unnormalized gain $z(t+1)$ is at most $a_i+vu$ plus the following.

* At $l=0$ put $\beta=\binom nz/\binom{28}{j_i}$. Add $\beta\sum_s Z_s$ at $v=0,2d$, or $\beta Z_i$ at $v=2$ outside those endpoints. Also add $\beta W_i'$ once at $v\in\{0,2,2d\}$.
* For each move add its price times $\mathbf1_{i=a} L_q-\mathbf1_{i=c}R_q f(j')/f$.

The 1183 component inequalities, summed against their squared masses and divided by three, give the bound
$$
 \frac13\left(\sum_i a_i+2du+P\sum_s Z_s+\sum_s \eta_s^2 W_s'\right)
$$
on the square of the prefix sum. Indeed the total expected outside count is $2d$, and the paired charges use the outside phase average in [E]. As in [C], the two concave majorant calculations, rounding roots up at eight and ten places, give sums of squared increments below $H-.0015$. Summation by parts and Cauchy contradict $y\ge H$.

For $s\ge2$ modes above $x$, if their sum $T$ is at least $H+(s-1)x$, the orbital inequality [A, (2)] as in [C] requires, with $V=T+s/3$,
$$
 \frac{3T^2}{28}+\frac{3V^2}{56}
 \le T+s/9+s(T+V)/28+(C_s-s^2/28)/4.
$$
Use $C_2=3(.073)+.318$, $C_s=.318s^2$ otherwise since $G((H+x)/2)<.073$ and $G(x)<.318$. At $s=2,T=H+x$ the left minus right has value $671050829/6174000000$ and derivative $117573/98000$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay uses [C]'s sharper test at every count. This gives $\sum(y_i-x)_+\le H-x$ for the eigenvalues of $U$, hence
$$
 \operatorname{Tr}[(U-pI)^2(U-xI)]\le(H-p)^2(H-x),
 \qquad p=118/1134 .
$$

# Terminal comparison

Use [A, The exact linear comparison] with the order of [P] and lower threshold $f$. Here are all changes for these degrees.

* After the five equations, $F-f$ and one, insert $\operatorname{Tr}(R_{20}(A_1)R_{20}(A_2))-1$, zero by the diagonal choice. Keep all mixed transfer weights and rectangular projections through the smaller degree.
* Use the two- and three-pair moves above in order of $ac$, then $q$, then test position. Use $f(8,8,12)-\|A_0^2\|^2$ by [L], then all even self weights. No self projection above degree 20 is needed. Use the square projection Grams on positions 0 and 1 at one, on all three at 2 through 16, then on 1 and 2 through 20.
* Use the compressed order-two and full order-four and order-six matrices at each slot. In particular [L] supplies the higher multiplication bounds since $j_i+3\le13$. Retain all three centered joint Grams and the five trace sandwiches per slot. At destinations 1 and 2 append the one-pair sandwiches from both other positions in increasing order. Use none at destination 0.
* End with the uncentered mean sandwich and the cubic comparison above.

Multiply entries of $Y'$ outside the zero-based list $J'$ by $D'$. The first five are unrestricted. Read the remaining prices by lower triangles, with off-diagonal products counted twice. The two exact calculations verify 865 entries, 234 positive definite blocks, 405 positive pivots and 116 vanishing coefficients including the constant. This is impossible because all terms are nonnegative and the constant one has a strictly positive multiplier. This excludes the nonpaired maximum and proves the theorem.

Keep previous modules and the compressed certificate in place. With Python 3.10+ and assertions enabled run the two proof checks and then the controls.

~~~sh
python3 -B verifytwenty56.py
python3 -B replaytwenty56.py
python3 -B checktwenty56.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477) and [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/percent56.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/552ce74c806745345b7a96851f892585128e3467/sharp56.pdf).
