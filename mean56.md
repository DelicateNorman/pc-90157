---
title: "Yang pairing for the 14/20, 14/22 and 20/22 splits in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Three reductions, one maximum

In $\mathbb C^{56}$ take increasing determinants orthonormal, use exterior multiplication and write brackets for the coefficient of a fixed unit volume. In an orthonormal basis put $\omega=\sum_{i=1}^{28}e_{2i-1}e_{2i}$ and $P_k=\omega^k/(k!\sqrt{\binom{28}k})$. Let $m=28$, $j=(7,10,11)$ and $b_i=2j_i$.

**Theorem.** Over arbitrary complex unit forms $A_i$ of degrees $b_i$,
$$
 F=\max |[A_0 A_1 A_2]|^2=f_j=\frac{\binom{17}7\binom{18}7}{\binom{28}7}
 =\frac{60112}{115},\qquad f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Equality holds exactly for the three $P_{j_i}$ in a common basis, up to independent phases.

For a unit $N$-form $Z$ define $R_h(Z)=Z[h]Z[h]^*$ with $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ at $|I|=h$, $|J|=N-h$, linear in the second entry. Thus the sharp maximum of $\lambda_{\max}(R_h(Z))$ is $60112/115$ in all six orientations below.
$$
\begin{array}{rr|r}
 N & h & \operatorname{Tr}R_h\\\hline
 34&14,20&1391975640\\
 36&14,22&3796297200\\
 42&20,22&513791607420
\end{array}
$$
Indeed norming the split against two unit vectors gives the trilinear problem with the signed conjugate complement $*Z$ in the other position [Q,A]. Complementation preserves paired powers up to phase. Counting paired subsets gives the trial value $f_j$. The general finite question remains open [Q,F].

We use the earlier exact comparisons [S,J] and prove a spectral estimate for a mixture of three particle numbers. In particular we do not require the inputs to have a common two-body eigenvector. All decimals are exact.

# The mean removal matrix

Assume a maximizing triple is not simultaneously paired. Adjust phases to give positive volume. By norming in each position and differentiating the volume under orbital changes [A],
$$
 A_s A_t=\sqrt F\,*A_i,\qquad
 \sum_i\rho_i=I,\qquad \rho_i=R_1(A_i)
$$
for distinct $i,s,t$. Write $U_i=R_2(A_i)$, $D_i=R_2(*A_i)$, $U=\sum_i U_i/3$. Our estimates for the decreasing eigenvalues $y_a$ of $U$ are
$$
 y_1\le H,\qquad \sum_a(y_a-x)_+\le H-x,\qquad
 H=\frac{542}{84}-.455=\frac{25189}{4200},\quad x=6/5.\tag{1}
$$

## Leading mode

We give the parameters for applying [S,I,E] and the exact checks. Read **mean56.json.gz** as $[\mathcal T,\mathcal B,W,D',J',Y']$.

1. Use [S, Caps at order two] with $\sigma=.601727991$, $\eta=(.643,.541,.517)$. Each position has paired amplitude below $\eta_i$ in every basis. The six numerator-denominator pairs in $W$ bound $D_0,D_1,D_2,U_0,U_1,U_2$, respectively. The direct calculation checks tests II, II, II, III, III, III of [S, (4)]. The independent one maximizes the corresponding occupation parabolas.
2. Use [I, A simultaneous overlap test] with $P=11/20$ and tree $\mathcal T$. This proves
$$
 \sum_i |\langle P_{j_i}, A_i\rangle|^2<P
$$
   in every common frame. In detail, maximize the sum and make the three coefficients $a_i$ nonnegative by phase choices. The common first-level tangent has weights $(m-j_i)a_i/18$ in the scaled primitive variables of [I, (2)]. The phase of the product after rephasing is parameterized by $(2t,1-t^2)/(1+t^2)$, $-1\le t\le1$, after conjugating if needed. Bisect the box $[0,\eta_0]\times[0,\eta_1]\times[0,\eta_2]\times[-1,1]$ in preorder, lower half first, with split coordinates numbered from zero. Sixteen null leaves have squared upper endpoints summing to less than $P$ in the first three coordinates. At 56 other leaves the 16 integers give the quadratic form and scalar test of [I]. Check the level-one form at the eight corners, the level-two form and the high-level criterion $\sum_i g_i g_{i-1}<1$ with $g_i=(j_i-2)/(m-j_i-2)$, indices cyclic. Here higher levels also follow by diagonal increase on the remaining positions since all $j_i<m/2$. The scalar contradiction uses the 27 tensor Bernstein coefficients and both arc endpoints. The replay checks every present level and the whole phase interval by quadratic extrema.
3. For any unit mode $g$ of $U$ at $u\ge x$, [E, Simultaneous overlaps and directions] gives
$$
 R_1(g)\preceq G(u)I,\quad
 G(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2},\qquad \tau=1-2/(m+1-7)=10/11 .
$$
   Indeed the count after two pair removals with one distinguished pair excluded is at most $m+1-j_i\le22$. The mean occupation of every orbital is $1/3$. Equivalently sum [C, (3)] and use Cauchy with the three occupations summing to one. The denominator is positive and $G,uG$ decrease above $x$ by expansion in $u-x$.
4. Suppose $y_1\ge H$. Put its unit eigenvector in paired coordinates [Q], multiply the decreasing nonnegative coefficients by $\sqrt{y_1}$ and denote the results by $w_i$. Their first $n$ entries sum to at most $n\sqrt{HG(H)}$. For $n=m-d$, $0\le d\le6$, also use [E, Partial sums of pair weights]. In each row of $\mathcal B$ divide by $10^7$ to obtain the ten coefficients in the order there. For clarity, at outside particle count $v$ and $t=j_i-v/2$ the active removal factor is at most $t(n+1-t)/n$ on the paired line. Subtract $1$ off that line for even $v$, or $1/2+1/(4n)$ for odd $v$. Bound these by $A_i'+vC'$ plus the paired-line charges from [E], counting the endpoints and $v=2$ only once each. The total outside count in expectation is $2d$. Thus the squared prefix sum is at most
$$
 \frac n3\left(\sum_i A_i'+2dC'+P\sum_i Z_i+\sum_i\eta_i^2 W_i'\right).
$$
   The direct check covers 147 position and count combinations. The replay enumerates the active primitive levels. Round square roots upward at eight decimal places, take suffix minima of the bounds and form their least concave majorant including the origin. Its increments $v_i$ satisfy $\sum v_i^2<H-.0053$. The independent replay uses ten places and a largest-slope construction. By summation by parts against $w_i+v_i$ we have $y_1=\sum w_i^2\le\sum v_i^2$, a contradiction.

# An orbital estimate for the rest of the spectrum

Take $s$ orthonormal eigenvectors $g_a$ of **the mean** $U$. Put $G_a=g_a[1]$, $E_a=G_aG_a^*$, $E=\sum E_a$, $P'=\sum y_a E_a$, $T=\sum y_a$, $V=T+s/3$. We claim
$$
 \frac{3T^2}{m}+\frac{3V^2}{2m}
 \le T+\frac{s}{9}+\frac{s(T+V)}m+
 \frac18\operatorname{Tr}(E-sI/m)^2 .\tag{2}
$$

Here are details of the mixed-state step. Average with equal weights over $Z=A_i$, so $\overline{R_1(Z)}=I/3$. Denote the adjoint of multiplication by $g$ by $L_g$, and summed orbital action by $\Gamma$. Use the lists from [D, proof of (1)]
$$
 X=Z[1],\qquad M_p=\sum_a (L_{e_p}g_a)\wedge L_{g_a}Z ,
$$
and $X',M'$ formed with $*Z$. Matrices have one row per orbital, with each row written in its own exterior degree. All matrix products below are taken before averaging. The cross terms are
$$
 \overline{MX^*}=P',\qquad \overline{M'X'^*}=P'+E/3.
$$
Indeed the first product is linear in the two-body matrix, with summands $G_a(U_i g_a)[1]^*$ for input $i$. For the second use $D_i=I+U_i-\Gamma(\rho_i)$ on two-forms, hence the average is $U+I/3$.

Use the commutator expansion of [D, (2)] before substituting eigenvalues. This gives
$$
 \frac12\overline{\|M\|^2+\|M'\|^2}
 =T+s/9+\operatorname{Tr}(P'E+E^2/6)-\mathcal R,
$$
where the norms are Hilbert--Schmidt and
$$
 \mathcal R=\frac12\sum_{a,b}
 \overline{\|\Gamma(G_bG_a^*)Z-(2/3)\delta_{ab}Z\|^2}\ge0 .
$$
To verify the substitution, the normally ordered pair terms for indices $a,b$ are linear expectations of a pair creation followed by a pair removal. Averaging first replaces $U_i$ by $U$ in each such expectation, giving $(y_a+y_b)\operatorname{Tr}(E_a E_b)$ in their sum for that pair. The one-body term uses $\overline{\rho}=I/3$ and $\operatorname{Tr}\sum G_a E^t G_a^*=\operatorname{Tr}E^2$. Finally the mean of the orbital action in the squared term is $(2/3)\delta_{ab}$ since $\operatorname{Tr}(G_bG_a^*)=2\delta_{ab}$. These substitutions give the displayed identity even though the degrees of $Z$ differ.

Put $B=(E-sI/m)/2$. Compare $M,M'$ to $(3T I/m+B)X,(3V I/(2m)+B)X'$ respectively. Subtracting half the mean sum of squared errors from the left side of the identity gives
$$
 3T^2/m+3V^2/(2m)+\operatorname{Tr} B(2P'+E/3)-\operatorname{Tr} B^2/2.
$$
This uses $\operatorname{Tr}B=0$ and the mean split Grams $I/3,2I/3$. Cancel the common terms to obtain (2).

If $s\ge2$ eigenvalues exceed $x$ and $T\ge H+(s-1)x$, then $E\preceq sG(x)I$, $G(x)<.27$, $\operatorname{Tr}E=2s$. Replace the last term of (2) by $s^2(.27-1/m)/4$. In left minus right, the coefficients in the order $1,r,h,r^2,h^2,rh$ for $r=s-2$, $h=T-H-(s-1)x$ are
$$
 \frac{131947169}{987840000},\quad \frac{217769}{252000},\quad
 \frac{48687}{39200},\quad \frac{521}{4200},\quad \frac9{56},\quad \frac7{20}.
$$
All are positive. The replay instead uses $G(x)$ directly and checks the value and derivative at the threshold for every $2\le s\le1540$. Taking all modes above $x$ proves (1), including the cases of zero or one such mode by the leading bound. In particular for $p=\sum_i\binom{j_i}2/(3\binom m2)=121/1134$,
$$
 \operatorname{Tr}[(U-pI)^2(U-xI)]\le(H-p)^2(H-x).\tag{3}
$$
Only the positive terms need be retained and on these $(y_a-p)^2\le(H-p)^2$.

# The exact linear comparison

Use [A,S,J] with the following rows. We detail the transfer permissions to exclude any reliance on the unresolved split $16/18$. A move of $q$ pairs from $i$ into $a$ gives $j'=j+q(e_a-e_i)$ and the operator inequality
$$
 R_{2q}(A_i)\preceq (f_{j'}/f_j)R_{2q}(*A_a).
$$
Indeed testing on a form $g$ and multiplying by $F$ gives $F\|L_g A_i\|^2=\|g A_a A_t\|^2\le F_{j'}\|g A_a\|^2$, with $t$ the unchanged position. Each destination below has its two smallest half-degrees summing to at most 16 [L], is $(6,11,11)$ [B], or is the original triple up to permutation, in which case the ratio is one by symmetry.

* Start with the three one-body equations tested at the three densities, then equality of the squared products at $02,12$ with that at $01$. Append $F-f_j$, the constant one, and the mixed transfer weights and rectangular projections in alternating order for $01,02,12$ through their smaller degrees, starting at zero.
* For $i\to a$ in the order $0\to1,0\to2,1\to0,1\to2,2\to1$, take $q=2,3$ except that $1\to0$ uses only $q=3$. Take the trace against each of the three input reductions in order. Next take $f_{7,7,14}-\|A_0^2\|^2$ by [L]. Use all even self weights on each input, then the last self projections at orders 21 and 22.
* Use the square projection Grams on positions 0 and 1 at order one, on all three from 2 through 14, and on 1 and 2 from 15 through 20. For each position take the compressed order-two matrix and the full order-four and order-six matrices of [S, (5)]. Here (5) applies at order six for **every** position, since the cap on multiplication follows from [L] at $j_a+3\le14$ pairs.
* At each position $a$ take the joint Gram and five trace sandwiches of [S, Shared cubics], centered as in [J]. Explicitly, in the list $I,U_0,U_1,U_2,L_0,L_1$ with $L_i=\Gamma(\rho_i)/2$ on pairs, subtract the identity times $\binom{j_i}2/\binom m2$ from $U_i$ and $j_i/m$ times the identity from $L_i$. From each removal column indexed by $i$ subtract the uncentered multiplication column times $\binom{j_i}2/\binom{m-j_a}2$. Then include the centered one-pair sandwiches from the two other positions in increasing order only for $a=1,2$. In particular $0\to1$ uses [B].
* Finally take the **uncentered** trace sandwich of $HI-U$ on the six generators and the right side of (3) minus its left side. These are nonnegative by (1) and (3).

Multiply entries of $Y'$ outside the zero-based list $J'$ by $D'>0$. Of these 843 multipliers the first five are unrestricted. The rest give 218 positive definite matrices, including scalars, by lower triangles in row order. Off-diagonal products count twice. Both checks certify 387 positive pivots and 112 vanishing coefficients including the constant, one in raw traces and the other in transfer coordinates. This would express zero as the sum of nonnegative terms with a strictly positive contribution from the constant one. The contradiction proves the theorem.

# Reproduction

Keep the earlier modules for imports. Use Python 3.10 or later with assertions enabled. The first two commands check the proof. The last two are controls, with NumPy needed for the last.

~~~sh
python3 -B verifymean56.py
python3 -B replaymean56.py
python3 -B checkmean56.py
python3 -B checkorbitmean56.py
~~~

The controls compare the paired spectra in all six orientations, test 843 rows at paired trial caps, check 31 move entries on disjoint determinants and reject 50 changes. The numerical test checks the squared-error identity on 36 mixtures in smaller dimensions. Numerical search and these examples are not used to infer positivity.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.

Zhang and Cui, earlier parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) and [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), including their cited lemmas.

* [A] [Volume and paired overlap](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/cross42.pdf).
* [S] [Caps and trace matrices](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/six231.pdf).
* [J] [Integer comparison and centering](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/joint90.pdf).
* [I] [Tangent and high-level comparison](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/inner30.pdf).
* [E] [Removal directions and prefix estimates](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/edges30.pdf).
* [C] [Occupation inequalities](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/complete30.pdf).
* [D] [Orbital lists and commutator expansion](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/dual64.pdf).
* [L] [Every cut through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/full32.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/bc4d9fa602a7c002111dcf5a1102b37c52a7b442/two56.pdf).
