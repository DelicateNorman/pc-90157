---
title: "Yang pairing in 60 and 62 orbitals by a degree-nine phase estimate"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result and reduction

Use ordinary exterior multiplication with increasing determinants orthonormal, inner product linear in the second argument and $R_j(Z)=Z[j]Z[j]^*$ where $Z[j]_{I,J}=\langle e_Ie_J,Z\rangle$, $|I|=j$ and $|J|=\deg Z-j$. Thus the trace on a unit input is $\binom{\deg Z}j$ as in [Q].

**Theorem.** For $m=30,31$ every complex unit 32-form $Z$ on $\mathbb C^{2m}$ satisfies
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{m-9}7\bigg/\binom m7 .
$$
Equality holds precisely at the normalized sixteenth power of $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ up to phase and orbital unitaries, with no pairing restriction on competitors.

With [S,F] this covers the 14/18 split of 32 particles in even dimensions 34–62 and from 74 onward. The gaps here for 32 particles are now 14/18 at 64–72 and 16/16 at 56–88, even only. This is a partial result on the general question.

We give the changes to the comparison proof [S]. The two dimensions are near half filling. We use one shorter phase polynomial with different projection costs, retain the phase derivative in an arbitrary pairing frame, and derive a leading-mode cap independent of one-body purity. Only three nonzero projection prices are needed across the two dimensions.

Take $j=(7,9,m-16)$, $A_i$ unit of degree $2j_i$, and maximize $F=|[A_0 A_1 A_2]|^2$ with brackets extracting volume. For fixed $A_2$ this maximum is the common top eigenvalue in the theorem for $Z=*A_2$ by signed conjugate complementation and the singular value characterization. Common paired powers give $f$. Suppose a maximizing triple is not simultaneously paired. Normalize the volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Each slot is norming.

Use [U,S] with one to three pairs moved $0\to1,0\to2,1\to2$ and only two or three pairs moved $1\to0$. Moves to 2 have remaining short sum at most 15 [C]; between short inputs they give minimum 4, 5 or 6 [U] or just exchange 7 and 9. The self test at slot 0 uses [C]. In particular no 16/16 bound enters.

# Paired overlap

Use decimal parameters exactly as given:
$$
\begin{array}{c|rrrrr}
 m&10^9\sigma&10^9\eta_0&10^9\eta_1&1000K&1000e\\\hline
 30&647441958&669337331&600509828&365&45\\
 31&662106168&680795431&613442424&349&42
\end{array}
$$
Here $\eta_0,\eta_1,K$ are the absolute paired coefficient bounds in every frame. The first two and the upper bound $T=3\sigma/(2-\sigma)$ on the real sum with the allowed phases use [A,U]. For the third use [S, Two overlap tests] as at $m=28,29$. We spell out the finite tests.

Use the orthogonal levels $l$ with primitive degree $2l$ in [U,K], and $P_{16}=\omega^{16}/(16!\sqrt{\binom m{16}})$. The paired line is level zero. For $l=1,\ldots,9$ use
$$
 p_l=\frac{\binom7l}{\binom{m-7}l},\quad q_l=\frac{\binom9l}{\binom{m-9}l},\quad
 h_l=\frac{\binom{m-16}l}{\binom{16}l},\quad
 B_l=\frac{h_l[(K+e)p_l+(K-e)q_l+2\epsilon_l p_lq_l]}{K^2-e^2-p_lq_l}
$$
with $\epsilon_1=-1$ and all others $+1$. All denominators are positive; $B_1>B_2\ge B_l$ at $l>2$. On uniform 16-subsets, let $s$ be the subset sum of real $d_i$ with $\sum d_i=0,\ \sum d_i^2=1$, $\nu=\mathbb E s^2=16(m-16)/(m(m-1))$, $S=s/\sqrt\nu$. With $a_i=\binom{16}i/\binom mi$, [U] gives
$$
 \nu^2\mathbb E S^4=3(a_2-2a_3+a_4)+(a_1-7a_2+12a_3-6a_4)\sum d_i^4 .
$$
Check negative slope and $\mathbb E S^4<(43/25)^2<1+(7/5)^2$ using $\sum d_i^4\ge1/m$. Reconstruct also from contrasts of sizes 1 and $\lfloor m/2\rfloor$.

For the maximum last overlap $y$ suppose $y>K$. We have $y<1$ since a paired last input forces simultaneous pairing [U]. At that frame the squared first-level mass is at most $y^2+7y/5$ by the curvature test of [U]. With $X=(T-y)/2$ check
$$
 \begin{aligned}
 &[K-y+(1-K+e^2/(1+K))X^2]\\
 &\quad{}\cdot[B_2(1-y^2)+(B_1-B_2)(y^2+7y/5)]<2X^2(1-y)^2
 \end{aligned}
$$
on $[K,1]$ by the quartic Bernstein test with eight subintervals and independently the endpoint enclosure with 4096 subintervals [S]. This excludes the necessary opposite inequality from the unequal-price Schur argument, so
$$
 |\langle P_{16},Z\rangle|\le K
$$
in every frame, since complementation preserves the absolute overlap.

# A shorter polynomial for the two slices

Write $W_l$ for the squared norm of level $l$ of $Z$ in an arbitrary frame. Define
$$
 g_l=\frac{15(m-16)-(16-l)(m-15-l)}m,\qquad
 H=cg_2-1,\quad J_*=cg_3-1.
$$
The parameters are
$$
 \begin{array}{c|rrrr}
 m& c & L & \delta & h_*\\\hline
 30&1.080&0.3150&0.155&560\\
 31&1.073&0.3127&0.213&639
 \end{array}
$$
Both costs are positive since $g_2=(m-2)/m,\ g_3=(2m-6)/m$, and $g_l$ increases through the last level $m-16$. We will use
$$
 \|\iota_\omega Z\|^2\le U=15(m-16)+m(K^2-\delta), \tag{1}
$$
where $\iota$ denotes adjoint exterior multiplication.

Use $t=79/50$, $\epsilon=1/2500$, and $P(s)=\sum_{i=0}^4 c_i s^{2i+1}/10^{13}$ with the following integer coefficients in ascending order:
$$
 (15798433670396,-6563765046437,810033157198,-44870628823,1078073999).
$$
Since $|s|\le\sqrt{16(m-16)/m}<2.79$ by centered Cauchy, it suffices to check $|P(s)-\sin(ts)|<\epsilon$ for $0\le s\le 2.79$. Use the Taylor polynomial for sine through degree 27 with error $(2.79t)^{29}/29!$, then bound the difference polynomial using all degree-27 Bernstein coefficients on each of 32 equal intervals. Independently use degree 25 with error $(2.79t)^{27}/27!$ and sum the absolute terms about the midpoint at the half-width on each of 128 equal intervals. The error estimates follow by taking the next even Taylor degrees with vanishing top coefficient.

Let $D_0,D_1,D_2,D_*$ be the squared projection norms of $P(s)$ on levels zero, one, two and their joint orthogonal complement on 16-subsets with probability normalization. Check
$$
 \big(\mathbb E[S P(s)]\big)^2-10D_0-D_2/H-D_*/J_*>L . \tag{2}
$$
Use the projections of [U, The full sum] at these $m$, valid also above half filling: the inclusion matrix from $j$-subsets has squared singular values $\binom{16-l}{j-l}\binom{m-j-l}{16-j}$ at $0\le l\le j$, $j=0,1,2$, by the primitive lifts. In particular $m-16\ge j$ and the normalizing binomials do not vanish. The two expansions, marked moments and the Newton recurrence, give identical polynomials with 103 terms per dimension after using the first two power sums.

For clarity, apply the four-draw certificate of [K] to the left side of (2). Write $p_j=\sum d_i^j$. A product of at most four such power sums with $j\ge3$ is the expected monomial of exponents $j-2$ on independent draws assigning mass $d_i^2$ to $d_i$, padding with zero exponents. Average over permutations of the four exponents. For each longer product subtract the absolute coefficient, since $|p_j|\le1$. Test the resulting polynomial on $[-1,1]^4$ with separate degree 20, as in [K]. The minimum Bernstein coefficients rounded down in billionths are 315154687 and 312804968 respectively. The replay uses signed substitutions $\pm u/(1+u)$, clearing denominators after subtracting $L$. Both methods use 135751 sorted indices, including endpoints via the coefficients at the top degrees. They verify (2) on the entire continuous range.

Rephase $Z$ so that its paired coefficient is $a\ge0$. Use the real structure of [K] to write $Z=X+\mathrm iY$, so the squared norms add independently on each level and $Y_0=0$. For $B=X,Y$ put
$$
 V=(K+\epsilon)^2/L,\qquad
 Q_B=\|B_0\|^2/10+H\|B_2\|^2+J_*\sum_{l\ge3}\|B_l\|^2 .
$$
Then $\|B_1\|^2\le V+Q_B$. Indeed if nonzero, diagonalize its direction as $S$ in a pairing-preserving basis [K]. The sine is the difference of two paired powers divided by $2\mathrm i$, so its pairing with $B$ has modulus at most $K$. Writing $u=|\mathbb E[S P(s)]|$, weighted Cauchy and (2) give
$$
 u\|B_1\|\le K+\epsilon+\sqrt{(u^2-L)Q_B}
 \le u\sqrt{V+Q_B}.
$$
The two directions may use different bases. Also $\|Y_1\|^2\le(86/25)(K-a)$ by [V]: the real overlap along the corresponding paired phase curve starts at $a$, has derivative $\|Y_1\|$ with choice of sign and absolute second derivative at most $\sqrt{\mathbb E S^4}<43/25$.

Adding these estimates and using $\sum W_l=1$ gives
$$
 K^2-a^2+\sum_{l\ge2}g_l W_l\ge
 K^2-a^2+\frac{1-11a^2/10-V-\min(V,86(K-a)/25)}c>\delta.
$$
For the last inequality check $0,K-25V/86,K$ by piecewise concavity. Since the squared lowering gains are $(16-l)(m-15-l)$, the gain at zero exceeds the gain at one by $m$. Thus (1) follows.

# Uniform leading-mode caps

Let $D=R_2(Z)$, $q=m-15$, $c_m=(q-1)/(4q)$ and $d_*=16-240/m-h_*/m^2$. We prove $D\preceq d_* I$ without any purity hypothesis. Suppose its top eigenvalue is at least $d_*$. Use the canonical frame of a unit top mode, with decreasing nonnegative coefficients $a_i$ of squared sum one. Let $\omega_j$ be the sum of the first $j$ canonical pairs and $S_j=\sum_{i\le j}a_i$. By [S, Theorem 1], (1) above and testing $D$ on $\omega_j$,
$$
 S_j\le j\sqrt{c_m/(d_*-1)},\qquad
 d_*S_j^2\le\|\iota_{\omega_j}Z\|^2,\qquad S_m\le\sqrt{U/d_*}.
$$
For $2\le b\le11$, $n=m-b$, use the outside test $P_b^-$ of [J,S]. At particle number $w\in\{0,2b-2,2b\}$ on the last $b$ pairs it is $\binom n{16-w/2}/\binom m{16}$ times the active paired-line projection tensored with the outside identity. Else it vanishes. Its expectation is at most $K^2$: the projected outside form in the middle sector is complementary to a two-form. Canonicalize the latter in those orbitals and average the squared paired overlap over independent signs of the outside pairs. The distinct outside subsets contribute separately, including the two endpoints.

Assign price $p$ by
$$
 p_{30,2}=5220/91,\qquad p_{30,3}=29/4,\qquad
 p_{31,2}=62
$$
and zero otherwise. At outside degree $w$ and active primitive degree $u$ set $l=(32-w-u)/2$, taking nonnegative integers with $l+u\le n$. Let $A$ be the maximum over these choices, $0\le w\le2b$, of
$$
 l(n+1-u-l)-p\,\frac{\binom nl}{\binom m{16}}\,
       1_{\{u=0,\ w\in\{0,2b-2,2b\}\}} .
$$
Then $d_*S_n^2\le A+pK^2$ by the lowering gains. As $n\ge19$, take $u=1$ for odd $w$ and $u=0,2$ for even $w$; changing 0 to 2 loses $n$ in gain but removes the price. Higher $u$ cannot help. The replay enumerates all admissible degrees.

Take suffix minima of the partial-sum bounds with $S_0=0$. Use [S]'s pooling of increasing adjacent slopes and independently its maximum forward secants. Round square roots up as $(1+\lfloor N\sqrt t\rfloor)/N$ for radicand $t$, taking $N=10^{10}$ and $j$ outside the first root or $N=2^{42}$ and $j^2$ inside it. This gives decreasing nonnegative $v_i$ whose partial sums dominate $S_i$. With either method $\sum v_i^2$, rounded up to ten decimals, is 0.9991509080 at $m=30$ and 0.9998565326 at $m=31$. This contradicts
$$
 1=\sum_i(a_i-a_{i+1})S_i\le\sum_i v_i a_i\le\sqrt{\sum_i v_i^2},
 \qquad a_{m+1}=0.
$$

# Spectral and integer comparison

Write $\rho=R_1(Z)$, $\mu=16/m$, $\Delta=\operatorname{Tr}(\rho-\mu I)^2$. Use closed intervals $\alpha\le\Delta\le\gamma$ in the following table, with zero in the upper column denoting no upper bound. Take $d$ to be the initial cap on $D$ at $h=0$ and $d_*$ otherwise. Thus $h$ is either zero or $h_*$.
$$
\begin{array}{rrrrrr}
 m&1000\gamma&h&100x&1000\alpha&10000t\\\hline
30&0&0&540&1200&530\\
30&1200&560&423&510&484\\
30&510&560&390&235&312\\
30&235&560&373&116&210\\
30&116&560&367&0&147\\
31&0&0&540&1200&530\\
31&1200&639&421&485&485\\
31&485&639&389&230&305\\
31&230&639&375&145&209\\
31&145&639&368&95&165\\
31&95&639&363&62&134\\
31&62&639&360&37&108\\
31&37&639&355&17&83\\
31&17&639&352&0&57
\end{array}
$$

Use [S, (5)] to check $\sum_i(\lambda_i(D)-x)_+\le d-x$. At $h=0$ use [U]'s ordinary spectral test by polynomial coefficients and directly at all possible integer counts. Otherwise use the recurrence of [S, The excess above $x$] without change: at $s$ eigenvalues above the cutoff take
$$
 \begin{aligned}
 t_1&=d+(s-1)x,\qquad e'=c_m[(d-1)^{-1}+(s-1)/(x-1)],\\
 z_0&=32s/m+\sqrt{2s\gamma(e'-s/m)},\quad
 L_*=\min\{16e',s-1+16c_m/(t_1/s-1)\}.
 \end{aligned}
$$
The covariance correction is $2[1+(s-1)x/d]/m$ [V]. Use $b_i'=1-2(i+1)/[i(q+i)]$ for both degrees, including the variance gain only at the first removal. The two rounding and subdivision procedures of [V,S] check every count $2\le s\le496/x$, 1561 in total on 1696 and 1786 accepted intervals. All next ratio bounds through ratio 17 are positive on the hypothesis of failure, contradicting zero mass after 17 removals.

Use both shifted rows [S, (7)] with $p=240/[m(m-1)]$, $J=\Gamma(\rho-\mu I)/2$ the half summed action on two-forms, and $a=0,33/50$. Namely
$$
 (d-p+a t)^2(d-x)+\operatorname{Tr}[(D-pI-aJ)^2(xI-D)]\ge0 .
$$
As in [S] expand in the eigenbasis of $D$. For a unit mode at $y>x$, bound the squared action of $D-pI-aJ$ by
$$
 (y-p)^2-2a(y-p)r(y)+a^2 u\le(d-p+a t)^2 .
$$
Use $r(y)=y/q-\mu$ by the restoring count [H]. For the two unbounded rows use this throughout $[x,d]$, with $u=\mu^2$ since $\mu>1/2$. Otherwise take $u=\gamma/[8(x-1)]$; use the restoring bound to $y_0=d-1/20$ then
$$
 r(y)=-\sqrt{\gamma(c_m/(y_0-1)-1/m)/2}
$$
through $d$ by [S]'s centered Cauchy bound. Check the endpoints by convexity, using monotonicity for the constant negative bound.

The 14 records of **nine62.jsonl.gz** in table order are
$$
 [m,1000\gamma,h,100x,1000\alpha,10000t,V,W,D',J',Y].
$$
Use [U, Integer certificates] at $r=7$. The entries of $V/10^9$ give $\sigma,\eta_0,\eta_1,K$ and the six integer pairs of $W$ give initial caps in the order of [S]. Replace the third cap by $d$ on the bounded rows. Take the five norming equations, $F-f$, 1, mixed weights and projections, two- and three-pair moves, and the self test. Take $A_2$ for the last self input since $m<32$. Use the mixed matrices, removal matrices and cubic groups of [U] with the permitted one-pair moves. Append the two shifted rows and, if $\alpha>0$, $\Delta-\alpha$.

Multiply the entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five entries are free. Read all others in lower triangles by rows, reflect and use trace pairing. The raw and transfer calculations verify positive definiteness including scalar blocks by opposite elimination orders, and exact cancellation including constants. There are 11225 multipliers, 3091 positive definite blocks, 5289 positive pivots and 1577 zero coordinates. The contribution of 1 is strictly positive; every other contribution is zero or nonnegative. The contradiction excludes all nonpaired maximizing triples. The paired trial and the initial reduction now give the bound and equality classification.

# Reproduction

Keep previous scripts in the same directory and leave the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional in the replay.

~~~sh
python3 -B verifynine62.py
python3 -B replaynine62.py
python3 -B checknine62.py
~~~

The controls test 11213 paired entries at ordinary caps, 378 moves on disjoint determinants, 14 shifted and 12 purity cases, 140 cap differences and 36 boundary probes. They also compare the polynomials against eight direct grouped projections per dimension (1309 and 1412 tuples respectively), and reject 82 record or coverage changes, four perturbed projection tests and two changed sine tests. The numerical search is not used in the proof.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/complete30.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/covar32.pdf).
* [J] [Joint prefix tests and the 16/16 split in 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/joint90.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/sharp14.pdf).
* [F] [The 14/18 split at 74 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6bb0bb61c379e1e852385a685183b8ea10bb6e91/six74.pdf).
