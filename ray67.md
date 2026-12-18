---
title: "Yang pairing at every even cut of 26 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Let $1\le r<13<m$ be integers. Use the ordinary exterior product on $\mathbb C^{2m}$, increasing determinants orthonormal, and inner product linear in the second slot. For a form $A$ of degree $b$ put
$$
 A[h]_{I,J}=\langle e_I e_J,A\rangle,\qquad |I|=h,\quad |J|=b-h,\qquad
 R_h(A)=A[h]A[h]^* .
$$
Then for **every complex unit twenty-six-form** $\Psi$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$
Equality holds precisely at the normalized powers
$$
 P_{13}=\frac{\omega^{13}}{13!\sqrt{\binom m{13}}},\qquad
 \omega=\sum_{u=1}^m e_{2u-1} e_{2u}
$$
up to phase and unitary change of orbitals. The trace is $\binom{26}{2r}$ as in [Q]. No pairing hypothesis is imposed.

For $r\notin\{6,7\}$ use [T]. Transposition interchanges the two remaining cuts. At $r=6$ use [B] for $m\le1500$. This paper proves the sharp result and the equality statement for **all $m\ge1500$** at the split into 12 and 14, trace $9657700$. This replaces the factor $2001/2000$ of [B]. The proof uses a single polynomial identity with scalar and matrix multipliers, including the endpoint where the two proofs overlap.

# Setting and strategy

For a triple $j$ of half-degrees summing to $m$ write
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Here brackets select the volume coefficient and the $A_i$ are complex unit forms of degrees $b_i=2j_i$. The common pairing powers $P_{j_i}$ give $f_j$ by counting. For the rest of the proof put
$$
 N=2m,\quad j=(6,7,m-13),\qquad F=F_j,\quad f=f_j=1716\binom{m-7}6/\binom m6.
$$
Signed conjugate complementation is denoted by $*$. With $A_2$ fixed the maximum over $A_0,A_1$ is the top squared singular value of the split of $*A_2$. Thus $F$ is the desired maximum and any maximizing state can occur as $*A_2$.

Suppose there is a maximizing triple not consisting of common pairing powers up to phases. Phase it for positive volume. Norming each slot and differentiating volume by the occupation of any orbital give [A]
$$
 A_s A_t=\sqrt F\,*A_a,\qquad \sum_{a=0}^2 R_1(A_a)=I,
$$
with $s,t,a$ distinct. In the second identity the sum of the three expectations is one because the orbital occurs once in volume. We know $F\ge f$.

There are two competing effects. Nonpairing improves the two-particle cap by a term of order $m^{-2}$. An inequality which is far from equality on the paired inputs can cost more than this improvement. We use many compressions that vanish on the paired inputs with ordinary caps, but also keep particular nonvanishing rows from pair moves and removals. The multipliers below make the improvement sufficient at every dimension. We give the exact row list so the previous numerical search and the asymptotic motivation are unnecessary for checking the proof.

# A strict cap on the long slot's complement

On two-forms write $U_a=R_2(A_a)$, $D_a=R_2(*A_a)$ and $L_a$ for half the sum of the two one-orbital actions of $R_1(A_a)$. Thus $L_2=I-L_0-L_1$ and $D_a=I-2L_a+U_a$ [A]. Use
$$
 U_a\preceq u_a I,\quad D_a\preceq d_a I,\qquad
 u_a=\frac{j_a(m-j_a+1)}m,\quad
 d_a=\frac{(j_a+1)(m-j_a)}m-\mathbf 1_{a=2}\frac{400}{m^2}.
$$
Except for $d_2$ these are ordinary Yang caps [R]. Write
$$
 c=\frac{13(m-12)}m,\qquad d=d_2=c-\frac{400}{m^2}.
$$

## Paired overlap

Use the paired overlap lemma in [C, Pair caps under the nonpairing hypothesis] and [A, Caps at order two]. We need only position 2. Take
$$
 \sigma=1-\frac{63}{10m},\quad \eta=1-\frac{18}{m},\quad
 o_i=\frac{j_i}{m-j_i},\quad p_i=\frac{\binom{j_i}2}{\binom{m-j_i}2},
 \quad y=\frac{3\sigma}{2-\sigma},\quad t=(y-\eta)^2 .
$$
The following inequalities hold on the whole interval by the coefficient test below:
$$
 \begin{aligned}
 &\tfrac12<\sigma<1,\quad \sigma^2-\sigma+2\prod_i o_i>0,\quad
 \sigma^2>p_0p_1,\quad \sigma^3>\sigma\sum_{i<k}p_i p_k+2\prod_i p_i,\\
 &0<\eta<\min(1,y),\quad 4\eta-t>0,\quad 4-t>0,\quad
 (4\eta-t)^2>o_0o_1(4-t)^2 .
 \end{aligned}
$$
For clarity, the first line bounds the maximal sum of real paired coefficients by $y$. In [C], maximizing that sum over fixed-volume bases and phases of product one removes the positive unit direction of the first primitive level. The remaining first-level bound uses the quadratic above, and the other levels use the leading minors of the second-level comparison. For the resulting mean $\mu$, norming gives
$3\sqrt{F/f}\,\mu\le3\mu^2+(3\sigma/2)(1-\mu^2)$.
Exclusion of $\mu=1$ gives $3\mu\le y$. If the modulus at position 2 were at least $\eta$ in any basis, the same lemma would give a sum at least
$$
 \eta+2\sqrt{(\eta-\sqrt{o_0o_1})/(1-\sqrt{o_0o_1})}>y
$$
by the second line. Hence that modulus is less than $\eta$.

## Complementary removal

Set
$$
 Z=m(c-1+\eta^2),\qquad L=Z/d,\qquad J=13(13-d)/12 .
$$
The coefficient checks give $22/5<d<c$, $J>0$, $4J<L$ and $LJ<169$. These are test III in [A, (4)] with $q=m-13$. Here are the details of this use. If the largest eigenvalue $d'$ of $D_2$ exceeded $d$, take its two-form in canonical coordinates with nonnegative pair weights summing to $S$. Testing the equal two-form and keeping that eigenvector in the spectral expansion gives $d'S^2\le Z$ [C, (6)]: the top two squared raising factors on $A_2$ are $c,c-1$ and the paired overlap is bounded by $\eta$. Thus $S\le\sqrt L$.

On $*A_2$, sample determinants by squared coefficients. Write $x,z$ for the means of occupied weight and occupied squared weight, counting single occupations by halves. By [C, (7)] and the creation-removal commutator [A],
$$
 x^2\le13z,\qquad d'\le13-12z,\qquad d'\le Sx-x^2+z .
$$
Indeed the squared creation norm there is $d'+1-2z$. Thus $z\le J/13$, and $\sqrt L\,x-x^2+J/13$ is increasing for $0\le x\le\sqrt J$. Its final value is $d-13+\sqrt{LJ}<d$, impossible. This proves the improved cap.

## Third moment

Take $D=D_2$, $v=156/[m(m-1)]$, $b=22/5$. We need
$$
 (d-v)^2(d-b)+\operatorname{Tr}[(D-vI)^2(bI-D)]\ge0. \tag{1}
$$
Use [T, Excess above a higher threshold] with the **new** $d$, not just $c$. From $A_{14}=B_{14}=0$ define, for $i=13,\ldots,2$,
$$
 \beta_i=1-\frac{2(i+1)}{i(m-12+i)},\qquad
 A_i=1+\beta_i A_{i+1},\qquad B_i=\frac{2(13-i)}i+\beta_i B_{i+1}.
$$
Here $A_i,B_i$ in the recurrence are numbers, unrelated to the input forms. Check $0<\beta_i<1$. With $g(z)=1/[4(z-1)]$, all three coefficients in powers of $s-2$ are positive in
$$
 s[d+(s-1)b-1-A_2]-[s(B_2+24)-24]\,[g(d)+(s-1)g(b)] .
$$
By [T, (2)--(3)] this gives $\sum_i(\lambda_i-b)_+\le d-b$ for the eigenvalues of $D$. Since $0<v<1<b<d$, this implies (1).

# The identity: row definitions in order

We use the row theorems of [A,W,B] as parts of the proof. We list the exact selections and congruences. Write
$$
 T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}hT_i(s,t).
$$
Use $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$ and the exterior expansion $F=S_0(0,1)$. The formal coordinates are the constant, 38 mixed traces of positive order, self traces through $6,7,4$ respectively, and 35 real cubic traces defined below. Thus there are 91 coordinates.

## Comparisons used

Move $k$ pairs from $s$ to $a\ne s$ to obtain $j'$, with remaining index $u$. For $h=2k$ use
$$
 R_h(A_s)\preceq \alpha R_h(*A_a),\qquad
 \alpha=\frac{\binom{j_s}k\binom{m-j_s+k}k}
              {\binom{j_a+k}k\binom{m-j_a}k}. \tag{2}
$$
Indeed, with $\iota_g$ adjoint to multiplication by an $h$-form $g$, norming gives
$$
 F\|\iota_g A_s\|^2=\|gA_a A_u\|^2
 \le F_{j'}\|\iota_g(*A_a)\|^2 .
$$
Use $F_{j'}/F\le f_{j'}/f=\alpha$ as follows.

* For $s=0,1$ into $a=2$ use $k=1,2,3$. The short half-degrees now sum to $12,11,10$ respectively. We have $F_{j'}=f_{j'}$ by [L,J,I].
* Between 0 and 1 use only $k=1$. Moving from 0 gives $(5,8,m-13)$, covered by [T]. Moving from 1 is a permutation, so $F_{j'}/F=1=\alpha$, even before proving $F=f$.

## Equations and scalar rows

Append in order:

1. The five vanishing equations $\sum_tT_1(s,t)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F,S_0(1,2)-F$, by the one-body sum and norming.
2. $F-f$.
3. On $(s,t)=(0,1),(0,2),(1,2)$ in turn append $w_i,Q_i$ alternating for increasing **odd** $1\le i<b_s$. Compute all orders first by
$$
 \begin{aligned}
 S_i(s,t)&=\sum_{h=0}^i\binom{b_t-h}{i-h}\binom{b_s+b_t-i-h}{b_s-h}w_h,\\
 T_i(s,t)&=\sum_{h=i}^{b_s}\binom hi^2 Q_h\bigg/\binom{N-b_s-b_t+2h}{h-i}.
 \end{aligned}
$$
   These transfer weights and rectangular projections are nonnegative [C,W]; $b_s\le b_t$, $b_s+b_t\le N$.
4. The constant $1$.
5. For $s=0,1$, then $h=4,6$ within each, then $i=0,1$, append
$$
 \alpha S_{b_i-h}(2,i)-T_h(s,i).
$$
   This traces (2) for the move $s\to2$ against $R_h(A_i)$, by the complement formula of [W].

## Square projections

Use $M_0(s,t)=1$ and
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}} M_i(s,t).
$$
These are Gram matrices after projecting off common-index lifts [B]. Append one block per $h=1,\ldots,12$. Take positions $0,1,2$ at $h=2,3,4$ and $0,1$ otherwise. Always compute the lower orders before restriction. At odd orders keep the indicated matrix. At even orders compress it to the list of vectors
$$
 e_i-\frac{g_i}{g_0}e_0,\qquad
 g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2},
$$
for the indicated nonzero positions in order. All projection orders are at most the degree and its complement in each position used.

## Removal matrices

For omitted $a=0,1,2$ take the other two indices $s<t$, set $p=m-j_a$, and for even $h$ in use put
$$
 \begin{aligned}
 \nu&=(\binom{b_s}h,\binom{b_t}h)^t,\qquad D_0'=\binom{2p}h,\\
 G&=\begin{pmatrix} S_h(t,s)&X\\X&S_h(s,t)\end{pmatrix},
 \qquad X=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\\
 B&=\frac{G-(F-f)\nu\nu^t/D_0'}{f},\qquad
 K_h(a)=\begin{pmatrix}B&\nu\\\nu^t&D_0'\end{pmatrix}-P/\lambda .
 \end{aligned}
$$
Here $P$ is the trace Gram at order $h$ of $A_s,A_t,*A_a$. For its last column use $H_i(y)=S_{b_y-i}(a,y)$ and
$$
 \left(H_h(s),H_h(t),\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i}H_i(a)\right)^t.
$$
Use $\lambda=d_a$ at $h=2$ and $\binom p{k}\binom{j_a+k}k/\binom mk$ at $h=2k=4,6$. We use only a first diagonal entry at order six, so only the corresponding entries of $G,\nu,P$ are needed there.

To see positivity, use [A, (5)] with the updated bounds. On $h$-forms put
$$
 Wg=gA_a,\qquad N_sg=*((\iota_g A_s) A_t)/\sqrt F,\qquad
 N_tg=*(A_s(\iota_g A_t))/\sqrt F.
$$
The real Hilbert–Schmidt Gram of $N_s,N_t,W$ has leading block $G/F$ and last column $(\nu^t,D_0')^t$. Applying $W^*$ gives the three reductions by norming. Projection off $W$ gives $G/F\succeq\nu\nu^t/D_0'$, so $B\succeq G/F$. Now $\|W\|^2\le\lambda$ by the two-particle caps and the unrestricted four- and six-particle theorems [F,S]. In particular **both** uses of $K_6$ here use the known six-particle theorem, without any permutation assumption at order six.

For each $a$ append, in order:

* Only for $a=0,1$, the first diagonal entry of $K_4(a)$, then that of $K_6(a)$.
* $K_2(a)$ compressed by the two rows $(1,0,-c_s),(0,1,-c_t)$, where $c_i=\binom{j_i}2/\binom p2$.
* $z^t K_4(a)z$, with
$$
 z=\left(1,-\frac{\binom{j_s}3 j_t}{j_s\binom{j_t}3},
             \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t .
$$

## Cubic rows

Use $E=(I,U_0,U_1,U_2,L_0,L_1)$ and the trace identities of [A, Shared cubics]:
$$
 \begin{aligned}
 \operatorname{Tr}I&=\binom N2,& \operatorname{Tr}U_i&=\binom{b_i}2,&
 \operatorname{Tr}L_i&=(N-1)b_i/2,\\
 \operatorname{Tr}U_iU_k&=T_2(i,k),&
 \operatorname{Tr}U_iL_k&=(b_i-1)T_1(i,k)/2,&
 \operatorname{Tr}L_iL_k&=((N-2)T_1(i,k)+b_i b_k)/4 .
 \end{aligned}
$$
Use one coordinate per unordered triple with repetition from the last five entries of $E$ for the real part of the trace of their product, by cyclicity and conjugation. For a list $V$ of real linear combinations let
$\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$.

Put
$$
 \begin{aligned}
 C_i&=U_i-\frac{\binom{j_i}2}{\binom m2}I\quad(i=0,1),
 &C_2&=D_2-\frac{156}{m(m-1)}I,\\
 h_i&=\frac{j_i(m-j_i)}{m-1},
 &J_i&=C_i-\frac{h_i}{h_0}C_0\quad(i=1,2).
 \end{aligned}
$$
In particular $C_2$ uses the **complement**. Write $\mathcal C=(C_0,C_1,C_2)$ and $\mathcal J=(J_1,J_2)$.

For each $a=0,1,2$, again with $s<t$ and $p=m-j_a$, append:

1. At order two take the Gram of $N_s,N_t$ followed by the six maps $WE_i$, with the leading block increased to $B$. Its cross block is given by the rows for $U_s,U_t$ of $\mathcal L_E(I)$ and the lower block is $\mathcal L_E(D_a)$. Append its compression to the four combinations
$$
 N_i-c_i W-\frac{h_i-c_i h_a}{d_a h_0}W C_0\quad(i=s,t),\qquad W J_1,\quad W J_2 .
$$
2. $\mathcal L_{\mathcal J}(U_a)$, then $\mathcal L_{\mathcal C}$ of each of
$$
 d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad (j_a+1)(I-L_a)-D_a .
$$
3. For $i=s,t$ in turn with $i<2$ append $\mathcal L_{\mathcal C}(\alpha D_a-U_i)$, with $\alpha$ in (2) at $i\to a$, $k=1$.

These are positive semidefinite. For the last two operators of item 2 use the removal estimate of [A, Shared cubics] and its complement: in two-form canonical coordinates, at most $m+1-j_a$ terms contribute to each output of removal, and joint occupation is bounded by the average occupation. All other operators use positivity, the caps or (2); for any Hermitian $V'$ and positive $Z$ we have $\operatorname{Tr}(V' Z V')\ge0$.

Finally, after the three groups, append the scalar (1). This finishes the list.

# Exact polynomial verification

All coefficients of these rows in the 91 coordinates are rational functions of $m$. The verification uses **ray67.json.gz**, a single compressed JSON array of 236 integer polynomials, coefficients in ascending powers of $m$ (empty array for zero). Their degrees are at most 151. Use the row order above, lower triangles row by row for matrices. Pair matrices by trace, counting off-diagonal entries twice.

The following are the finite tests. The first five multipliers, on equations, are unrestricted.

* For the scalar hypotheses above, put each positive rational expression over a common denominator with positive leading coefficient. After substituting $m=1500+x$, the numerator and denominator each have positive constant term and nonnegative higher coefficients. There are 43 tests, including both sides of the bounds on each $\beta_i$.
* Clear the row denominators by their polynomial least common multiple, also checked positive after this substitution. It has degree 57. Multiply the rows by the listed multipliers and sum. All **91 polynomial coefficients of the formal coordinates vanish identically**, including the coefficient of the constant.
* For each of the 93 remaining blocks, including scalars of size one, let $Y$ be its polynomial multiplier. Write $d_i'$ for the degree of diagonal entry $i$ and $D'=\max_i d_i'$. Use the diagonal congruence with entries $m^{(D'-d_i')/2}$. Each nonzero entry gets an integer exponent in total, and all resulting entries have degree at most $D'$. Expand the resulting matrix in $x=m-1500$. Every coefficient matrix from order zero through $D'$ is positive definite, by integer elimination. This checks **13003** matrices. It implies $Y\succ0$ for all $m\ge1500$, since the constant coefficient alone is positive definite and the congruence is invertible.

All terms after the equations in the identity would therefore be nonnegative at our assumed triple, and the term multiplying the constant $1$ would be strictly positive. This contradiction excludes any nonsimultaneously paired maximum. The equality classification for every maximizing state follows by taking that state as $*A_2$. This completes the proof.

# How to check and how the certificate was found

Run **verifyray67.py**, **replayray67.py** and **checkray67.py** from the repository directory with assertions enabled. Tested with Python 3.12.3, python-flint 0.9.0 and gmpy2 2.3.2. Keep **verifymiddle66.py** and **replayrange26.py** present for the arithmetic routines. No preceding data files are read. The results through 3000 orbitals and at the neighboring cuts have their own checks in the references.

* The first verifier implements the proof above. The second uses transfer weights, the closed alternating formulas for projections, complementary operators in its cubic coordinates, and polarization. It reconstructs all 91 cancellations at each of 300 integers starting at 1500. As an additional check, the row degrees after clearing in the first basis are at most 61, so even before any leading cancellations the combined degree there is at most 212. The second verifier also builds the translated coefficient matrices independently by binomial expansion and uses the opposite elimination order.
* The controls include 32 comparisons with 110 decimal digits of precision and 576 possible spectral counts across eight dimensions. At five points they test all 236 entries on paired powers with ordinary caps and verify violations under the deliberately inapplicable stronger cap. They reject 60 alterations, including negation of the entire identity, which still cancels but has the wrong signs.
* For discovery, subtracting the paired values before rescaling exposed rows whose cost was of order $m^{-2}$, including the two higher removal orders on the short inputs. Dropping unused directions on the long input and rescaling odd self traces made a positive numerical search possible at $1/m=0$. Fixed free multipliers did not suffice across the interval. We searched with free entries affine in $1/m$ in scaled coordinates, rounded them and solved the remaining equations symbolically. No optimization tolerances or limiting inference enter the tests above.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/six231.pdf).
* [B] [Every even cut of 26 through 3000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/walk26.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/exact66.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/ten26.pdf).
* [C] [Rectangular projections and the paired overlap argument](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/cross42.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/fourall.pdf).
* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/d9744036ff1cf684ce1d64717398ab499c85b034/ridge.pdf), Theorem 1.
