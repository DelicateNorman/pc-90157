---
title: "A six-orbital phase inequality and the 14/18 split in 74 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication with increasing determinants orthonormal and inner product linear in the second argument. For a $P$-form $Z$ write $R_j(Z)=Z[j]Z[j]^*$ with $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$, $|I|=j$, $|J|=P-j$. For a unit input the trace is $\binom Pj$ as in [Q].

**Theorem.** For every complex unit 32-form $Z$ on $\mathbb C^{74}$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{28}7\bigg/\binom{37}7 .
$$
Equality holds exactly for the normalized sixteenth power of the pairing form $\omega_{37}=\sum_{i=1}^{37}e_{2i-1}e_{2i}$, up to phase and orbital unitaries. All complex competitors are allowed.

With [S] this covers the 14/18 split of 32 fermions at 34–58 and from 74 orbitals onwards, in even dimensions. This leaves 14/18 at 60–72 and 16/16 at 56–88 (even) at this particle number. The general conjecture is open.

We isolate an analytic inequality on the last six orbitals. It controls two complementary sectors simultaneously by changing two signs while preserving the determinant phase. This removes the need for nested matrix tests in this dimension. The rest of the proof gives an exact comparison as in [S], specifying the changes below.

# A six-orbital phase inequality

Let $A,D$ be complex scalars, $B$ a two-form and $C$ a four-form on a complex six-space with unit volume element $V$. Put $E_i=e_{2i-1}e_{2i}$ in any orthonormal frame. Suppose
$$
 \left| A+\left\langle B,\omega\right\rangle+
 \left\langle C,\omega^2/2\right\rangle+D\langle V,\omega^3/6\rangle\right|\le 1
$$
for every $\omega=\sum_{i=1}^3 z_i E_i$ with $|z_i|=1$. The pairing is linear in the second slot. Set $a=|A|$, $z=|D|$, $u=\|B\|^2$ and $v=\|C\|^2$.

**Claim.** One has
$$
 16a^2+15u+12v+2z^2\le16 .
$$
The bound is attained for $a=1$, all other inputs zero.

Write $C'=*C$ for the signed conjugate complement relative to $V$. If $d=\langle V,E_1E_2E_3\rangle$, $b_i=\langle B,E_i\rangle$ and $c_i=\langle C',E_i\rangle$, then $\langle C,E_j E_k\rangle=d\bar c_i$ for complementary indices. Indeed $E_iE_jE_k=dV$ in any order. Putting $\eta=d z_1z_2z_3$, the constrained expression becomes
$$
 A+\sum b_i z_i+\eta\sum\overline{c_i z_i}+\eta D .
$$

## The two middle terms together

Keep $\eta$ fixed at either $1$ or $-1$. Choose $z_1,z_2$ arbitrarily and set $z_3=\eta/(d z_1z_2)$. Subtract the value with both $z_1,z_2$ negated, keeping $z_3$ unchanged, and divide by two. The modulus is at most one; the real part is
$$
 \operatorname{Re}\sum_{i=1}^2(b_i+\eta c_i)z_i .
$$
Thus $|b_1+\eta c_1|+|b_2+\eta c_2|\le1$. Take the frame canonical for $B+\eta C'$ with descending nonnegative canonical coefficients $x_1,x_2,x_3$. Since $x_1+x_2\le1$, we have $x_3^2\le2x_1x_2$ and $\|B+\eta C'\|^2\le1$. Averaging the two signs proves $u+v\le1$. This comparison does not require simultaneous diagonalization of $B,C'$.

## Incorporating the endpoint terms

Restrict all phases to $z_i=t w_i$ with $|w_i|=1$ fixed and $|t|=1$. Average over multiplication of $t$ by cube roots of unity to retain the two endpoints. Varying $t$ gives $a+z\le1$. Taking even and odd parts instead, and choosing canonical bases and phases for $C'$ and $B$ respectively, gives
$$
 v\le(1-a)^2,\qquad u\le(1-z)^2 .
$$
In fact the sums of the respective canonical coefficients are at most $1-a,1-z$. For any frame, average over $z_2,z_3$ independently to get $|A+b_1 z_1|\le1$, hence $|b_1|\le1-a$. Together these imply
$$
 u\le1-a,\qquad u\le (1-a)^2+a^2\quad(0\le a\le1/2).
$$
The first follows by the largest coefficient times the sum. For the second, the coefficients are weakly majorized by $(1-a,a,0)$: the first partial sum is bounded by $1-a$ and all sums by 1. Alternatively, if the maximum is at most $1/2$ the squared sum is at most $1/2$; otherwise bound the remaining squares by the square of one minus the maximum.

For $a\le5/14$ bound $15u+12v\le12+3u$. If $z\le a$, the claimed left side is at most $15-6a+24a^2$. If $a<z\le1-a$, use $3u+2z^2\le3-6z+5z^2$ and the larger endpoint value at $z=a$ to obtain the same upper bound. For $5/14\le a\le1/2$, use $u\le(1-a)^2+a^2$ and $v,z^2\le(1-a)^2$. For $a\ge1/2$ replace the bound on $u$ by $1-a$. The three resulting quadratics
$$
 15-6a+24a^2,\qquad 29-58a+60a^2,\qquad 29-43a+30a^2
$$
are convex and bounded by 16 at the endpoints of their respective intervals. This proves the claim.

## Application at 37 pairs

Suppose a unit complex 32-form $Z$ on 74 orbitals has absolute overlap at most $K>0$ with every normalized sixteenth pairing power. Fix the pairing form $\omega_{34}$ on the first 68 orbitals. Project $Z$ at each outside degree $2j$ onto the active unit paired power of half-degree $16-j$, leaving an outside form of squared norm $X_j$. Use the six-orbital claim with the four projected forms scaled by $\sqrt{w_j}/K$ (conjugating the scalars where required), where
$$
 w_j=\binom{34}{16-j}/\binom{37}{16},
 \qquad (w_0,w_1,w_2,w_3)=(19,16,12,8)/111.
$$
In fact writing $P_r^{(n)}$ for a normalized power of half-degree $r$ on $n$ pairs, the full paired test vector is
$$
 P_{16}^{(37)}=\sum_{j=0}^3\sqrt{w_j}\,P_{16-j}^{(34)}\,\omega^j/j!
$$
where $\omega$ is the outside pairing form. Taking its inner product against $Z$ gives the hypothesis after division by $K$. Thus
$$
 19X_0+15X_1+9X_2+X_3\le111 K^2.
$$
Here $\iota_\omega$ denotes adjoint multiplication by $\omega$. At fixed outside particle number $w$ the active primitive degree $u$ gives squared lowering gain $l(35-u-l)$ for $l=(32-w-u)/2$ by the divided-power formula [J]. On the four active paired lines the squared lowering gains by $\omega_{34}$ are $304,300,294,286$. At outside degrees $1,3,5$ they are at most $285,280,273$ respectively, and at even degrees off the active paired lines the gain decreases by at least 34. Consequently
$$
 \|\iota_{\omega_{34}} Z\|^2\le285+111 K^2 . \tag{1}
$$

# Proof of the theorem

Take $m=37$, half-degrees $j=(7,9,21)$ and unit inputs $A_i$ of degree $2j_i$. As in [U,S], maximize $F=|[A_0 A_1 A_2]|^2$ where brackets give the volume coefficient. For fixed $A_2$ the maximum is the common top eigenvalue in the theorem at $Z=*A_2$, by the singular value characterization. The trial of common normalized pairing powers gives $f$. Suppose a maximizing triple is not simultaneously paired. Normalize volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Use the norming equations and the moves of [S]: one to three pairs $0\to1,0\to2,1\to2$, and just two or three pairs $1\to0$. Moves to 2 have short sum at most 15 [C]. Between the other slots the minimum becomes 4, 5 or 6 [U], except for the exchange of 7 and 9. Thus no 16/16 estimate is assumed. The self test at slot 0 uses [C].

## Overlap and full sum

Use [S, Two overlap tests] as at 38 and 39 pairs with
$$
 \begin{gathered}
 \sigma=0.730488613,\quad \eta_0=0.735518710,\quad\eta_1=0.676442718,\\
 K=0.277,\quad e=0.039,\quad L_m=0.3078,\quad \delta=0.413 .
 \end{gathered}
$$
All decimals are exact. We detail how the dimension-dependent tests are checked. Use the same six initial caps and sum bound $T=3\sigma/(2-\sigma)$ with the inequalities on $\sigma,\eta_0,\eta_1$ of [S,A]. For the degree-11 polynomial of [K,U], $16(m-16)/m<(13/4)^2$. Use inclusion weights $\binom{16}i/\binom mi$ and divide the costs for the constant, second and remaining levels by $1/10,(m-12)/(5m),(7m-36)/(5m)$ respectively. The two exact expansions agree on 254 coefficients. The four-draw Bernstein minimum rounded down in billionths is 307891636. Both this and the independent orthant test use 135751 sorted indices. The fourth moment of the standardized subset sum is below $(43/25)^2$ by the negative slope and the power sum bound of [U], checked also with contrasts of sizes 1 and 18.

Use exactly the prices $B_l$ of [S] with the negative cross term at $l=1$, positive at $2\le l\le9$ and zero prices above. Each Schur denominator is positive. The interpolation weight $(B_1-B_2)/(1+(m-12)/(5m))$ is positive and the common price dominates all adjusted costs from level three on. For a maximum last overlap $y>K$ the necessary quartic inequality in [S] fails by degree-four Bernstein coefficients on eight closed equal subintervals of $[K,1]$, and separately by endpoint bounds on 4096 closed equal subintervals. For the effective loss use $V=(K+1/5000)^2/L_m$ and check
$$
 K^2-a^2+\tfrac56[1-11a^2/10-V-\min(V,86(K-a)/25)]>\delta
$$
at $a=0,K-25V/86,K$. The function is concave on both pieces. These are the tests in [S, (4)], so in **every** frame
$$
 |\langle P_{16},Z\rangle|\le K,\qquad
 \|\iota_{\omega_{37}}Z\|^2\le U=315+37(K^2-\delta)
$$
where $P_{16}$ is the normalized sixteenth power.

## Conditional bounds

Set $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/37$, $\Delta=\operatorname{Tr}(\rho-\mu I)^2$. Use each closed interval $\alpha\le\Delta\le\gamma$ in the table, with a zero upper entry indicating no upper bound.
$$
\begin{array}{rrrrr}
 1000\gamma & h & 100x & 1000\alpha & 10000t\\\hline
0&0&535&1200&380\\
1200&960&430&490&130\\
490&991&397&305&189\\
305&1013&383&204&235\\
204&1028&375&147&205\\
147&1036&371&105&174\\
105&1044&366&76&148\\
76&1050&363&53&126\\
53&1056&360&34&105\\
34&1061&359&16&85\\
16&1068&359&0&59
\end{array}
$$

Let $d$ be the initial cap on $D$ for the first row and $16-240/37-h/37^2$ otherwise. As in [S, (5)] we need
$$
 D\preceq d I,\qquad \sum_i(\lambda_i(D)-x)_+\le d-x . \tag{2}
$$
At $h=0$ use the initial and ordinary spectral tests of [U], checking both polynomial coefficients and individual counts. Else use only the upper bound on $\Delta$ for (2).

## Partial sums of a leading mode

Suppose a top eigenvalue is at least $d$. In the canonical frame let $a_i$ be the decreasing nonnegative coefficients of its unit eigenmode. Write $S_j=\sum_{i\le j}a_i$ and $\omega_j=\sum_{i\le j}E_i$. By testing $D$ on $\omega_j$,
$$
 dS_j^2\le\|\iota_{\omega_j} Z\|^2 .
$$
Use the bound $U$ for $j=37$ and **(1)** for $j=34$. For $1\le j<37$ put
$$
 P=\mu+\sqrt{\gamma(37-j)/(74j)},\qquad \tau=10/11,\quad
 f_y(p)=\frac{(p+\tau y)p(1-p)}{y^2[\tau+(1-\tau)p]-(2y-1)p^2}.
$$
The first $j$ pair occupations have average at most $P$ by centered Cauchy. Use [S, (1),(2)] at $q=22$:
$$
 S_j\le j\sqrt{f_d(P)}\quad(P\le13/25),\qquad
 S_j\le j\sqrt{21/[88(d-1)]}\quad\text{otherwise}.
$$
In the first case check the increasing majorizing tangent by the double-root test at $P$, independently by concavity on $[0,1]$ and positive derivative at $13/25$ as in [S]. Apply Cauchy after averaging.

For $4\le b\le11$ put $n=37-b$ and $G_j=(16-j)(n-15+j)$, $0\le j\le b$. For $0\le i<b$ set $s=(G_{i+1}-G_i)/2$, $A=G_i-2is$. Then
$$
 d S_n^2\le A+32sb/37+|s|\sqrt{2\gamma bn/37}.
$$
Indeed, on outside degree $w=2j$ the greatest squared lowering gain on the active $n$ pairs is $G_j$, and on $w=2j+1$ it is $(15-j)(n-15+j)$, at most $(G_j+G_{j+1})/2$. The affine function $A+sw$ dominates all gains by discrete concavity. The mean outside occupation differs from $32b/37$ by at most the displayed root by centered Cauchy. The replay tests $l(n+1-u-l)-sw$ directly at every admissible primitive degree $u$, $2l+u=32-w$, $l,u\ge0$, $l+u\le n$.

Take suffix minima with $S_0=0$. Pool increasing adjacent slopes as in [S], and independently take the largest forward secants. This gives decreasing nonnegative $v_i$ with $\sum_{i\le j}v_i\ge S_j$. The two grids for rounding roots upwards are as in [S], with spacings $10^{-10}$ and $2^{-42}$. The first moves $1/j$ outside the root in $P$, takes $j$ outside the next root, and rounds the occupation root before multiplying by $|s|$. The second puts $j^2$ inside the root in the sum bound, takes $P$ as written and rounds the occupation root with $s^2/d^2$ inside. With either convention the greatest $\sum v_i^2$, rounded up to ten decimals, is 0.9998648924. This contradicts
$$
 1=\sum_{i=1}^{37}(a_i-a_{i+1})S_i\le\sum_i v_i a_i\le\sqrt{\sum_i v_i^2},
 \qquad a_{38}=0 .
$$

## Excess and shifted tests

Use the recurrence of [S, The excess above $x$] at $m=37,q=22,c_m=21/88$, without further changes. In detail, on failure of the second part of (2) there are $2\le s\le496/x$ modes above $x$ with sum $T_0>t_1=d+(s-1)x$. At the first removal [V] and the sharp mode estimate of [S] give the constants
$$
 \begin{aligned}
 e'&=(21/88)[1/(d-1)+(s-1)/(x-1)],\\
 z_0&=32s/37+\sqrt{2s\gamma(e'-s/37)},\\
 L_*&=\min\{16e',s-1+42/[11(t_1/s-1)]\},\qquad
 c=2[1+(s-1)x/d]/37 .
 \end{aligned}
$$
The sum of one-body mode reductions has norm at most $e'$ by the upper chord. The initial normalized occupation is at most $z_0$. After one removal it is at most $z_0-c+L_*\sqrt{v/t_1}$ by the covariance identity with normalized variance $v$ as in [V,S]. With $b_i'=1-2(i+1)/[i(22+i)]$ use the descending degree-31 and ascending degree-32 recurrences of [S] including the gain from $v$ only at step one. The two subdivisions and roundings in [V] give positive lower bounds through ratio 17 for all 1307 counts on 1430 and 1509 intervals respectively. This contradicts zero mass after 17 removals, proving (2).

With $p=240/(37\cdot36)$ use $J=\Gamma(\rho-\mu I)/2$, half the summed one-body action on two-forms. The rows at $a=0,33/50$ are
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]\ge0 . \tag{3}
$$
As in [S, (7)], use (2) and bound the squared action on a unit mode $g$ at $y>x$ by $(d-p+a t)^2$. This is immediate for $a=0$. At $a=33/50$ check
$$
 (y-p)^2-2a(y-p)r(y)+a^2 u\le(d-p+a t)^2 ,
$$
with $r(y)$ a lower bound on the expectation of $J$ and $u$ an upper bound on that of $J^2$. Use $r(y)=y/22-\mu$ from $x$ to $y_0=d-1/20$ or all the way to $d$ for the first row, $u=\gamma/[8(x-1)]$ or $(21/37)^2$ for the first row [H,S]. On $[y_0,d]$ in the last seven rows use the centered bound of [S],
$$
 r(y)=-\sqrt{\gamma(21/[88(y_0-1)]-1/37)/2}.
$$

For the first three bounded rows set $s=f_d'(\mu)>0$, $b=(d/U-f_d(\mu))/s$ and use the modified slope
$$
 r(y)=b-\tfrac23(d-y)\qquad(y_0\le y\le d).
$$
Indeed the canonical coefficients of $g$ satisfy $\sum a_i^4\ge y/U$ by Hölder and $y(\sum a_i)^2\le U$. Weight [S, (2)] by $a_i^2$ and sum with the upper tangent of $f_d$ at $\mu$ to obtain
$$
 y/U\le f_d(\mu)+s\langle g,Jg\rangle+(2s/3-1/U)(d-y).
$$
Here use $-\partial_y f_y(z)\le2s/3-1/U$ on the same interval and $0\le z\le1$, verified as in [S] by tensor Bernstein coefficients of degrees $(4,5)$ after clearing the squared denominator, and separately by 64 closed occupation intervals. These are exactly [S]'s derivative tests with $s/3$ replaced by $2s/3$. Since $1-4a/3>0$, all action bounds remain convex in $y$; test interval endpoints, using monotonicity for the constant negative bound. This proves (3).

# Final comparison

Use [U, Integer certificates] at $r=7$ with (3) and the conditional cap $d$ exactly as in [S]. In **six74.jsonl.gz** the eleven records have format
$$
 [37,1000\gamma,h,100x,1000\alpha,10000t,V,W,D',J',Y].
$$
Here $V/10^9$ gives $\sigma,\eta_0,\eta_1,K$ and $W$ gives the six initial caps as numerator and denominator pairs in the order of [S]. Replace the third by $d$ for the bounded rows. Take the five norming equations, $F-f$, 1, the mixed weights and projections, two- and three-pair moves and the self test. Use $Z$ as the last self input. Append the mixed matrices, removal matrices and cubic groups with the indicated one-pair directions. Finish with (3) and, if $\alpha>0$, $\Delta-\alpha$.

Multiply entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are free. Read the rest as lower triangles by rows, reflecting for the trace pairing. The raw and transfer calculations check positive definiteness by opposite elimination orders and exact cancellation in all coordinates including constants. There are 8865 multipliers, 2474 positive definite blocks, 4201 positive pivots and 1254 zero coordinates. This is impossible with a strictly positive contribution from the constant 1 and all other terms zero or nonnegative. The common paired trial thus maximizes, and all maximizing triples are simultaneously paired, proving the theorem.

## Reproduction

Keep the preceding programs in the same directory and the certificate compressed. Use Python 3.10+ with assertions enabled. The second verification optionally uses gmpy2; the last control uses NumPy.

~~~sh
python3 -B verifysix74.py
python3 -B replaysix74.py
python3 -B checksix74.py
python3 -B checkouter74.py
~~~

The controls test 8855 ordinary paired entries, 297 determinant moves, 11 shifted cases, 10 purity cases, 110 cap differences, 30 boundary cases and eight direct projections (1644 tuples). They reject 52 record or coverage alterations, two changed polynomials and two stronger cap tests (increase the last $h$ by 15). These last rejections concern the procedures only. The outer-sector check tests the six rational endpoint slacks and all lowering gains used in (1), then compares 60 phase differences with direct complex minors and detects 90 changes of orientation, conjugation or sign. Numerical tests and searches are not used to infer inequalities.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/complete30.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/covar32.pdf).
* [J] [Joint prefix tests and the 16/16 split in 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/joint90.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/9500287ff18a5ef5aa11da89fbcd8dca14ff367a/sharp14.pdf).
