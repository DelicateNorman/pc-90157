---
title: "Separate pairing frames and the even Yang cuts of 32 fermions from 104 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge52$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We prove $m=52,53$, since [S] gives $m\ge54$. At 32 particles [T] also gives the result for $17\le m\le27$. This leaves $28\le m\le51$ for the all-cut assertion at 32 particles. The general problem is open.

The main estimate below applies to any two repeated half-degrees $k,k$ in the stated range. We maximize two overlaps in **separate** orbital bases. In either basis the missing real part at the first primitive level allows sharper estimates on the other contributions. These are overlap bounds for hypothetical nonpaired maxima, not a general proof of their exclusion.

# An overlap lemma for repeated inputs

Write $P_i=\omega^i/(i!\sqrt{\binom mi})$ in each orthonormal basis, where $\omega=\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$. Fix the unit volume form; changing the determinant of a basis does not affect the absolute overlaps in question since a common phase suffices to restore the volume. Brackets denote volume coefficient.

**Lemma.** Let $k\ge2$, $m\ge6k$. Suppose unit forms $(U,U,V)$ of half-degrees $(k,k,m-2k)$ maximize the absolute volume of the product among triples of independent unit forms of those degrees. Suppose they are not simultaneous powers of one pairing form up to phases and orbital unitaries. Then in every basis
$$
 |\langle P_k,U\rangle|\le X=1-2k/m,\qquad
 |\langle P_{m-2k},V\rangle|\le Y=1-4k/m . \tag{1}
$$

Normalize the volume to be real positive. Denote it by $\lambda\sqrt f$, where $\sqrt f$ is the volume at the three paired inputs. Thus $\lambda\ge1$. Take a basis maximizing the first absolute overlap or one maximizing the second. Multiply $U,V$ by phases $\zeta,\zeta^{-2}$ to make the corresponding coefficient real nonnegative. In the second case the remaining choice of sign of $U$ makes its coefficient have nonnegative real part. Write
$$
 u=\langle P_k,U\rangle,\quad v=\langle P_{m-2k},V\rangle,\quad
 x=\operatorname{Re}u,\quad y=\operatorname{Re}v .
$$
In either case $x\ge0$ and $\operatorname{Re}(uv)=xy$. Also $x<1$, since $U=P_k$ would force pairing of $V$ by norming the last input.

## First primitive level

Use the primitive decomposition in [L, Paired overlap] and [C, A weighted tangent test]. At half-degree $i$ use the isometric copies
$$
 z\ \longmapsto\ \frac{\omega^{i-l}z}{(i-l)!\sqrt{\binom{m-2l}{i-l}}},
 \qquad \deg z=2l,\quad \iota_\omega z=0,\quad 0\le l\le\min(i,m-i),
$$
where $\iota$ is adjoint multiplication. For coordinates on level $l$, use an orthonormal basis in which the unitary symmetric bracket $[z w\,\omega^{m-2l}/(m-2l)!]$ is the bilinear dot product. Write $z_l,w_l$ for the coordinates of $U,V$, respectively, using zeros at absent levels. Set
$$
 p_l=\binom kl/\binom{m-k}l,\qquad q_l=\binom{m-2k}l/\binom{2k}l
 \quad(1\le l\le k).
$$
Norming in a single slot and testing at its paired power give
$$
 \lambda\bar u=uv+\sum_{l=1}^k\sqrt{p_l q_l}\,z_l\cdot w_l,\qquad
 \lambda\bar v=u^2+\sum_{l=1}^k p_l\, z_l\cdot z_l . \tag{2}
$$
Indeed a unit maximizing input represents the corresponding linear functional after dividing by the maximum; the paired coefficient enters conjugated. With one slot paired only equal levels in the other two contribute, with the factors shown [L].

In the first maximizing basis $\operatorname{Re}z_1=0$; in the second $\operatorname{Re}w_1=0$. To see this directly, the special unitary orbit of $\omega$ has tangent space the real first primitive space in these bracket coordinates. A tangent $h$ is primitive by the first derivative of volume. For an orbit curve with second derivative $h'$, the second derivatives of norm squared and volume give
$$
 \operatorname{Re}\langle\omega,h'\rangle=-\|h\|^2,\qquad
 \langle\omega,h'\rangle+[h^2\omega^{m-2}/(m-2)!]=0 .
$$
Thus the bracket on $h,h$ has real part $\|h\|^2$, forcing real coordinates. The orbit has real dimension $4m^2-1-m(2m+1)=\binom{2m}2-1$ by the compact symplectic stabilizer [L], so it fills the required real tangent space. The derivative of $P_i$ in direction $h$ is the first-level lift of $h$ times $\sqrt{i(m-i)/(m(m-1))}$. At the chosen basis the real part of the maximized coefficient is maximal, proving the assertion by differentiation.

## A quadratic test

Put $s=p_1=k/(m-k)$ and $t=\sqrt{p_1q_1}$, so $2t^2=1-s$. For positive $a,b,c$ require
$$
 a\ge cs,\qquad (a+cs)b\ge1-s,\qquad (a-cp_2)b\ge2p_2 q_2 . \tag{3}
$$
Whenever $2x+cy\ge0$ we have
$$
 F_c(x,y):=a(1-x^2)+\tfrac b2(1-y^2)+c(x^2-y)-2x(1-y)\ge0 . \tag{4}
$$
Indeed take the real parts of twice the first identity of (2) plus $c$ times the second. At level one the real-real cross term vanishes. The real contribution from $z_1$ squared is at most $a\|\operatorname{Re}z_1\|^2$. The remaining contribution at level one is bounded by
$$
 -cs\,u_1^2+2t u_1 v_1\le a u_1^2+\tfrac b2 v_1^2
$$
for $u_1=\|\operatorname{Im}z_1\|$, $v_1=\|\operatorname{Im}w_1\|$. Here the minus sign uses bilinearity. For $l\ge2$, both $p_l$ and $p_lq_l$ are nonincreasing (compare successive factors, pairing $k$ with $2k$ and $m-2k$ with $m-k$ for the product). Thus (3) gives
$$
 cp_l\|z_l\|^2+2\sqrt{p_lq_l}\|z_l\|\|w_l\|
 \le a\|z_l\|^2+\tfrac b2\|w_l\|^2 .
$$
Sum using $\sum_{l>0}\|z_l\|^2=1-|u|^2$ and similarly for $w_l$. Use $\operatorname{Re}(u^2)\le x^2$, $\lambda\ge1$ and the sign hypothesis to obtain (4).

## Solving the two inequalities

Let $d=m/k\ge6$, $C_0=(1-s)/(2s)=(d-2)/2$ and $A_0=(1-s)/2=C_0 s$. Use the three choices
$$
 (a,b,c)=(1-2s,1,1),\quad (A_0,1,C_0),\quad(2A_0,1/2,2C_0).
$$
Indeed $1-2s\ge A_0$ and $C_0\ge 2$. The first two tests of (3) follow directly, and for each of the last two choices the slack in the last test equals
$$
 A_0-C_0p_2-2p_2q_2
 =\frac{(m-2k)(m-2)}{2(2k-1)(m-k)(m-k-1)}>0 ,
$$
with at least as much slack for the first choice.

Maximize the first overlap and suppose $x>X=(1-s)/(1+s)$. Then $2x+y>0$ since $X\ge2/3$. The first choice gives
$$
 0\le F_1(x,y)=2(1+s)(x-1)(x-X)-\tfrac12(y-2x+1)^2<0 ,
$$
a contradiction. Thus the first bound holds in every basis.

Now maximize the second overlap and suppose $y>Y=2X-1$. Here $0\le x\le X$. Both remaining tests apply. Their polynomials are strictly decreasing in $y$ above $Y$, since $c\ge2>2X$, and convex in $x$. At $y=Y$ the polynomial for $c=C_0$ vanishes at $X$, since $X^2-Y=s(1-X^2)$. Check it at $X/2$ and use convexity on $[X/2,X]$. For $c=2C_0$ use $[0,X/2]$. The three needed signs, dividing by $d-2$, are
$$
 \begin{aligned}
 F_{C_0}(X/2,Y)/(d-2)&=R_0/2-\frac{d-2}{8(d-1)}X^2,\\
 R_0&=\frac1{2(d-1)}+\frac4{d^2}-\frac{d-4}{2d},\\
 F_{2C_0}(0,Y)/(d-2)&=\frac1{d-1}+\frac2{d^2}-\frac{d-4}{d},\\
 F_{2C_0}(X/2,Y)/(d-2)&=-\frac{3(d^2-6d+4)}{4d(d-1)} .
 \end{aligned}
$$
The first and third right sides decrease and are negative at six; the last is negative for $d\ge6$. Thus (4) fails on the relevant half-interval. This proves (1).

# Applying the lemma at 104 and 106 orbitals

Use [S] at $m=52,53$ with half-degrees $j=(r,16-r,m-16)$. For unit forms $A_i$ of these half-degrees let $F$ be the maximum squared absolute volume of their product. With $A_2$ fixed the squared maximum over $A_0,A_1$ is the largest eigenvalue for $Z=*A_2$ (signed conjugate complementation). Write $f$ for the squared trial value, the right side of the theorem. A paired $Z$ has maximum exactly $f$ by the primitive factors in [S].

By transposition and the two-, four- and six-particle results cited in [T], choose any $4\le r\le8$ attaining the largest ratio $F/f$ over these five cuts. Suppose a nonpaired $Z$ maximizes there and keep it fixed. At $r=8$ choose equal $A_0=A_1$ by symmetric bilinear polarization as in [S]: apply
$$
 4 B(U,V)= B(U+V,U+V)-B(U-V,U-V)
$$
and the parallelogram law to the volume with fixed $A_2$. This gives an unrestricted maximizing triple with the same $Z$. So (1) applies with $k=8$, giving overlap bounds $1-16/m<7/10$ and $1-32/m<2/5$ respectively. For both $m$ use
$$
 (\eta_0,\eta_1,\eta_2)=(7/10,7/10,2/5)
$$
in the occupation tests of [A, Caps at order two]. This **replaces** the test by the sum of three overlaps at this cut. For $r<8$ use the earlier overlap tests as in [S].

As there take initial caps on $D_i=R_2(*A_i)$, then $U_i=R_2(A_i)$ in that order. They are verified at each record. No full conjecture is used in obtaining them. Write $D=D_2$, $d_0$ for its initial cap and $\lambda_1\ge\lambda_2\ge\cdots$ for its eigenvalues.

## Spectral cutoffs

For a final cap $d$ on $D$ we need
$$
 \sum_i(\lambda_i-x)_+\le d-x . \tag{5}
$$
At $r<8$ use $d=d_0$, $x=49/10$. At $(m,r)=(53,8)$ use $d=d_0$, $x=5$. These choices pass the strict count test in [T, Excess at degree 32]. The cutoff $49/10$ would fail this test at $(53,8)$.

At $(52,8)$ let $C=16-240/m$ and $d(h)=C-h/m^2$. Use three closed cases as follows; $d(780)<d(730)<d_0<C$.
$$
\begin{array}{c|c|c|c}
 \text{case}&\lambda_1&d&x\\\hline
 \mathrm{A}&[d(730),d_0]&d_0&21/10\\
 \mathrm{B}&[d(780),d(730)]&d(730)&7/2\\
 \mathrm{C}&[0,d(780)]&d(780)&5
\end{array}
$$
In C the count test again gives (5). In A and B use the projected orbital lemma [O, (1)–(3)]. For clarity, take a top unit two-form $g$, write $w_i$ for its nonnegative canonical coefficients and $S=\sum_i w_i$. With $H=730,780$ respectively and $z=d(H)$, use
$$
 b_{16}=z,\qquad R=\frac1{4(z-1)},\qquad
 A=\frac{m(C-1+4/25)}{z}.
$$
Here $\max w_i^2\le R$ by [B, One eigenvector]. Indeed [O, (5)] uses only the lower bound on $\lambda_1$ and an overlap cap to obtain $S^2\le A$: test $D$ at the equal two-form in these coordinates. Its expectation is at least $\lambda_1 S^2/m$ and at most $C-1+4/25$, since the leading two lowering factors squared are $C,C-1$ and the paired overlap of $Z$ is at most $2/5$ by (1) and complementation.

Run the recurrence anew at $m=52$, checking each deficit sign, root and occupation bound. The two methods of [O, Checking the orbital bounds] give the following upper bounds on $\lambda_2$ after rounding up to eight decimal places:
$$
 \begin{array}{c|r|r|r|r}
 \text{case}&H&\text{root formula}&\text{bisection}&x\\\hline
 \mathrm{A}&730&1.98032266&1.98032266&2.1\\
 \mathrm{B}&780&3.38949685&3.38949685&3.5
 \end{array}
$$
In each case $\lambda_2<x<z$. Thus only $\lambda_1$ can contribute to (5), and the final cap suffices. We do not use the additional gap matrix of [O].

# Certificates and equality

Apply the finite system of [T] with the equality $T_{16}(0,1)-1=0$ at $r=8$ in the exact order of [S]. In particular, when the middle cut is selected, this extra scalar immediately follows $F-f$ and $1$. All transfer comparisons hold: a move between short positions uses the choice of maximal ratio or a solved cut, and a move of $l>0$ pairs to position 2 leaves a short sum $16-l\le15$, covered by [C]. The short self-product bound for input 0 occurs only at $r<8$. Use the final $d$ wherever the upper bound on $D$ occurs. The last scalar, with $p=240/[m(m-1)]$, is
$$
 (d-p)^2(d-x)-\operatorname{Tr}[(D-pI)^2(D-xI)] .
$$
This is nonnegative by (5) since $0<p<x<d$ and the squared factor on positive summands is at most $(d-p)^2$.

The lines of **frame32.jsonl.gz** are
$$
 [b,r,m,e,V,W,D',J,Y'] .
$$
Use increasing $m$, then increasing $r$, replacing the entry at $(52,8)$ with A, B, C in order. The label $b$ is the case letter there and a dash elsewhere; $x=e/10$. As in [S], $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$, with a zero placeholder for the unused $\sigma$ at $r=8$. The numerator-denominator pairs $W$ give the six **initial** caps. For $r=8$ use the overlap bounds above, with the same tests I, II, III from [A] for the caps. The entries of $Y'$ outside the zero-based index list $J$ are multiplied by $D'>0$. After the five unrestricted multipliers, read lower triangles by rows and reflect. For each scalar and matrix check positive definiteness of the multiplier by integer elimination. Pair by trace, counting both off-diagonal entries. Check exact cancellation of every coefficient, including the constant.

$$
 \begin{array}{c|r|r|r|r|r}
 r&\text{records}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&2&807&212&374&108\\
 5&2&813&216&378&110\\
 6&2&819&220&382&112\\
 7&2&825&224&386&114\\
 8&4&831&228&390&116
 \end{array}
$$
The last four columns are per record. In total: 9852 integer multipliers, 2656 positive definite blocks, 4600 strict pivots and 1352 zero coordinates. Search used numerical semidefinite optimization and rational correction. Only the resulting integer identities are used as evidence.

The scalar $1$ contributes strictly positively, while every other term is nonnegative or zero, contradicting cancellation. Thus there is no nonpaired maximizing $Z$ at the selected cut. A ratio above one would require such a state since paired states have the trial value. So all five ratios are one. The argument now applies with any one of them selected, proving the equality characterization for every cut, as claimed.

# Reproduction and controls

Use Python 3.10+ with assertions enabled and keep the earlier files beside the new ones. The last check uses SymPy; gmpy2 is optional.

~~~sh
python3 -B verifyframe32.py
python3 -B replayframe32.py
python3 -B checkframe32.py
python3 -B symbolicframe32.py
~~~

The first verifier uses the raw trace system of [S]. For A and B the last row is evaluated by affine extrapolation in $x$ from the rows at five and six. Only this scalar depends on $x$; its sign at the required cutoff comes from the orbital estimate. The second calculation constructs the row directly with transfer weights and complementary cubic coordinates, and uses opposite elimination pivots.

For an independent check on the two dimensions, the replay uses different coefficients in (3). For $x\ge7/10$ use $(a,b,c)=(0.67,0.97,1)$. At $x=7/10$ the quadratic (4) is strictly negative even maximized over all real $y$. At $x=1$ it equals $(1-y)(b(1+y)/2-1)\le0$. Use convexity in $x$ and $x<1$. For $0\le x\le7/10$ and $y\ge2/5$ use $(0.44,0.99,2.2)$. It suffices to check strict negativity at the two endpoints in $x$ at $y=2/5$, by convexity and decrease in $y$. The coefficients are exact.

The controls include 9852 paired entries, 336 determinant checks, 112 high-precision cap differences and 240 rejections of altered data, as well as 25 polarization examples and 900 rational first-level tests. Without a vanishing real component, taking real coordinates $1,2t$ violates the level-one estimate in the first two choices of (3); the controls check this as well as equality in an imaginary direction. They check both invalid count tests at $49/10$ for $(53,8)$. As in [O], the two band endpoints are tested using a superposition of pairing on $m-1$ pairs with a determinant of 32 singles, including changes of $\pm10^{-12}$ to the probability of the paired summand.

The symbolic check verifies the coefficient identities for (1). Multiply the negatives of the three endpoint expressions (already divided by $d-2$) by $8d^2(d-1)$. Their coefficient lists in descending powers of $d-6$ are $(3,36,112,32)$, $(8,96,304,112)$ and $(6,72,240,144)$.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [O] [Orbital removals and the threshold of 112 orbitals](https://github.com/DelicateNorman/pc-90157/blob/092049c297732786cd5a1901c717a99ab0baa888/orbital32.pdf).

* [L] [Primitive decomposition and tangent space](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/cross42.pdf).

* [B] [Bound on the coefficients of a two-body mode](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/close56.pdf).

* [S] [Polarization and the finite certificates at 108 and 110 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/same32.pdf).
