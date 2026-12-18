---
title: "Yang pairing for 26 fermions: 3000 orbitals and a uniform bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $m>13$ be an integer. As in [Q], in $2m$ orthonormal orbitals use the exterior product, orthonormal increasing determinants and inner product linear in its second argument. For a complex unit twenty-six-form $\Psi$, let $R_h(\Psi)=A A^*$ with
$$
 A_{I,J}=\langle e_I e_J,\Psi\rangle,\qquad |I|=h,\quad |J|=26-h.
$$
This has trace $\binom{26}h$. Write
$$
 B_{m,r}=\max_{\|\Psi\|=1}\lambda_{\max}(R_{2r}(\Psi)),
 \qquad f_{m,r}=\binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$

**Theorem.** For $1\le r\le12$ we have
$$
 1\le B_{m,r}/f_{m,r}<2001/2000.
$$
For $m\le1500$ we have equality on the left at every cut. The only maximizing states there are
$$
 P_{13}=\frac{\omega^{13}}{13!\sqrt{\binom m{13}}},
 \qquad \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
up to phase and unitary change of orbitals. The optimization is over **all** complex states.

For $r\notin\{6,7\}$ sharpness and the classification hold in every dimension [T]. Transposition interchanges the two remaining cuts. At $r=6$ the trace is $9657700$ and
$$
 f_m=f_{m,6}=1716\binom{m-7}6/\binom m6,\qquad B_m=B_{m,6}.
$$
We use [E] through $m=500$. The new results triple the preceding orbital range and reduce the uniform relative error bound from $1/100$ to $1/2000$. They do not settle sharpness at this cut above $3000$ orbitals.

# Finite inequalities

Use the triple formulation of [E, Certificate tests]. For $j=(6,7,m-13)$ put $b_s=2j_s$, $N=2m$. Maximize the squared absolute volume coefficient $F$ of $A_0 A_1 A_2$ on complex unit forms of degrees $b_0,b_1,b_2$. Signed conjugate complementation is denoted by $*$. At fixed $A_2$ the maximum over the other inputs is the squared largest singular value of the split of $*A_2$. Thus $F=B_m$ at a maximizing triple and any maximizing state occurs as $*A_2$. Common pairing powers $P_{j_s}$ attain $f_m$ by counting. Maximizing first over $A_2$ instead gives the equivalent maximum squared product norm on degrees 12 and 14.

For a listed $(m,\delta)$ set
$$
 t=f_m(1+\delta/100000).
$$
We exclude a maximizing triple with $F\ge t$ which is not simultaneously paired. Here simultaneous pairing means common orbitals up to separate phases. At $\delta=0$ this proves both sharpness and the equality statement. At $\delta>0$ it gives $B_m<t$ since paired triples have value $f_m<t$.

## Records

Use **walk26.jsonl.gz**, one JSON array per line
$$
 [m,b,\delta,V,W_0,D',J,y']
$$
in increasing $m$. Here $b$ encodes a spectral threshold and is distinct from the degrees $b_i$.

* First use every $m=501,\ldots,1500$, with $\delta=0$. Set $b=43$ through $m=795$, then $44$.
* Then use 34 points indexed by $i=1,\ldots,34$, with $b=44$. Take the nearest integer (ties to even) to
$$
 \left(\frac{34-i}{34\cdot1500}+\frac{i}{34\cdot125000}\right)^{-1}.
$$
  Set $\delta=5$ at the first 33 and $\delta=10$ at $m=125000$.

The verifier lists the points explicitly; the independent replay regenerates them.

## Row specification

Take the 733 entries of [E, Rows and comparison factors; Exact contradiction] in their original order with the following parameters. Their proofs apply at these larger dimensions: the two short degrees stay fixed, all required degrees and complements exceed or equal the projection orders, and the neighboring product theorems have no upper dimension limit.

* Use the same five equations, $F-t$, the constant $1$, and all the transfer, projection and move tests in [E]. In particular we retain all the self projections of $*A_2$ specified there. Use the same enlarged removal and joint matrices, trace rows and cubic generators.
* For the first 1000 points take the caps from $V/10^9,W_0$ with the tests of [C, Common input and tests] and [A, (4)]. In particular we use the nonpaired hypothesis only with $F\ge f_m$. For the 34 auxiliary points both arrays are empty. Instead use the ordinary Yang caps [R]
$$
 d_a=(j_a+1)(m-j_a)/m,\qquad u_a=j_a(m-j_a+1)/m
$$
  on $R_2(*A_a)$ and $R_2(A_a)$, respectively.
* With $c=d_2$, $p=156/[m(m-1)]$, $D=R_2(*A_2)$, $x=b/10$ retain the scalar
$$
 (c-p)^2(c-x)+\operatorname{Tr}[(D-pI)^2(xI-D)].
$$
  Its nonnegativity follows as in [E] from [T, (2)--(3)]. At every point check $1<x<c\le13(m-12)/m$ and the three strict coefficient signs in [C] at $n=13$. These tests require a valid upper bound on the top eigenvalue, so either cap choice is permitted.

For clarity, the move ratios when $\delta>0$ are essential. Move $d=1,2,3$ pairs from $s$ to $a$ on each of $0\to1,0\to2,1\to0,1\to2$. For the resulting degrees $j'$ and remaining slot $u$, norming and the exterior product bound give, for each $2d$-form $g$,
$$
 F\|\iota_g A_s\|^2=\|g A_a A_u\|^2
 \le F_{j'}\|\iota_g(*A_a)\|^2 ,
$$
where $\iota_g$ is adjoint to multiplication by $g$. The one-pair move $1\to0$ interchanges the short slots; use $F_{j'}/F=1$, **without** dividing by $1+\delta/100000$. In all other cases the neighboring maximum is the paired value by [T] for moves between the short slots and [I,J,L] for moves into slot 2. Use
$$
 \frac{F_{j'}}{F}\le\frac{F_{j'}}t
 =\frac{\binom{j_s}d\binom{m-j_s+d}d}
 {\binom{j_a+d}d\binom{m-j_a}d}\frac{100000}{100000+\delta}.
$$

## Five additional projection matrices

At the end append the lower triangles of $M_h$ on slots $0,1$ for $h=8,9,10,11,12$, in this order. Write $T_i(s,t)=\operatorname{Tr} R_i(A_s)R_i(A_t)$. Compute **all** the intermediate orders, including seven, by
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}}M_i(s,t),
 \qquad M_0(s,t)=1 .
$$
As in [W, Projection and trace notation] these are Gram matrices of the projections onto the kernel of common-index contraction. We include the endpoint $h=12$: the degree of slot 0 is exactly 12, that of slot 1 is 14, and both complementary degrees exceed 12. The matrices add fifteen entries but only one new coordinate, $T_7(1,1)$, since $T_h(s,s)=T_{b_s-h}(s,s)$ and all mixed traces of the two slots are already present.

Here is a direct derivation of this projection rule. On matrices on the $i$th exterior power, let $L$ lift by adding one common orbital on both indices, summing over the orbitals with exterior signs. Its adjoint $K$ contracts. The creation and annihilation relations give $KL-LK=(N-2i)I$: moving the annihilator past the creator on each side gives $N$ from the two deltas and $-i$ from each single delta. Also $KR_i(A_s)=(b_s-i+1)R_{i-1}(A_s)$ by counting possible contractions in each determinant.

Thus $L^{h-i}/(h-i)!$ on $\ker K$ in degree $i$ multiplies squared norms by $\binom{N-2i}{h-i}$, by commuting $K$ back one step at a time. The lifted kernels for $i=0,\ldots,h$ are orthogonal by the same commutations and span by the repeated decomposition $\ker K\oplus\operatorname{im}L$. Against the lift of a kernel vector the inner product with $R_h(A_s)$ is $\binom{b_s-i}{h-i}$ times the inner product with $R_i(A_s)$ by the contraction formula. Orthogonal decomposition now gives exactly the stated recurrence.

## Contradiction

In a record, multiply entries of $y'$ outside the zero-based index set $J$ by $D'$. Take the resulting 748 integers in row order, with lower triangles row by row and off-diagonal terms counted twice in the trace pairing. Check the following:

1. Excluding the five equation multipliers, all scalar multipliers and leading principal minors of matrix multipliers are strictly positive.
2. The linear combination is identically zero in the 100 coordinates, including the constant.

The scalar and positive semidefinite rows would then have nonnegative weighted sum with strictly positive contribution from $1$. The equations contribute zero. This contradicts the identity and proves the finite inequalities.

# Two-sided dimension comparison

The following argument uses both endpoints of each interval. Write
$$
 H(x)=\prod_{i=1,3,5,7,9,11}\frac{2x-i}{2x-14-i},\qquad u_x=1+\delta_x/100000
$$
at the listed points, with $H$ defined for all $x\ge1500$. Let $V_N$ be the maximum squared product norm of a unit twelve-form and a unit fourteen-form in $N$ orbitals, including odd $N$. Then $V_{2m}=B_m$. For $N>26$,
$$
 V_{N-1}\le V_N,\qquad
 (N-26)V_N\le\frac{(N-12)(N-14)}N V_{N-1}.
$$
The first inequality is inclusion. For the second use [E, Dimension comparison]: take a maximizing pair in a Fourier basis relative to an eigenbasis of the first one-body reduction. Deleting any one orbital leaves the first squared norm $1-12/N$. Deletion respects products. Summing the squared norms of the second form and of the product over all deletions gives $N-14$ and $(N-26)V_N$, respectively.

Put $\rho_m=B_m/f_m$ for the remainder of this section. For consecutive points $a,b$ starting at $1500$, and $a\le m\le b$, the two directions give
$$
 \rho_m\le u_a H(a)/H(m),\qquad \rho_m\le u_b f_b/f_m .
$$
Indeed the orbital factors from $2a+1$ to $2m$ telescope to
$$
 \prod_{i=0}^{11}\frac{2a-i}{2a-14-i}\frac{2m-14-i}{2m-i},
$$
whose even indices give $f_m/f_a$ and odd indices $H(a)/H(m)$. The second bound uses $B_m\le B_b$.

Now $f_m H(m)$ is decreasing. On dividing by $1716$ and pairing each even index $i$ with $i+1$, the corresponding factor for $z=2m-i$ is
$$
 \frac{(z-14)(z-1)}{z(z-15)}=1+\frac{14}{z(z-15)}.
$$
Consequently
$$
 \rho_m^2\le u_a u_b\frac{H(a) f_b}{H(m) f_m}
       \le u_a u_b\frac{H(a)}{H(b)}
       <(2001/2000)^2 .
$$
The last comparison is rational at all 34 intervals. The largest right-hand bound before the strict comparison occurs at $(36533,125000)$ and lies between $1.0004820^2$ and $1.0004821^2$. For $m\ge125000$, use just the first direction with $a=125000$ and $H(m)>1$:
$$
 \rho_m\le u_a H(a)/H(m)< u_a H(a)<1.0004362 .
$$
This proves the theorem for every allowed even dimension.

# Construction and verification

The search used a positive definite multiplier at a nearby dimension as a starting point. For each matrix block with multiplier $LL^t$, write a proposed multiplier as $L(I+E)L^t$. For positive scalar multipliers use relative corrections. In these variables we projected onto the linear space of cancellations using the Euclidean norm for scalar entries and Frobenius norm for matrices, leaving the first five multipliers unrestricted. The method is only a source of candidates. We rounded free entries, solved for the other entries over the rationals, cleared denominators and tested signs. The search may fail and need a fresh numerical starting point. No interpolation assumption enters the proof.

Use Python 3.10 or later in the repository root with assertions enabled. Keep **walk26.jsonl.gz** compressed. The standard library suffices, with gmpy2 recommended for speed.

* **verifywalk26.py** checks raw traces, projection recurrences and leading minors by exact division. **replaywalk26.py** reconstructs the identity in transfer weights and complementary cubic generators, using polarization, explicit alternating projection coefficients and reverse elimination. It checks every integer spectral multiplicity from 2 through $\lfloor325/x\rfloor$. Both check $773432$ multipliers, $343288$ strict signs and $103400$ zero coefficients.
* **checkwalk26.py** tests the paired spectrum with ordinary caps at seven dimensions, including both sides of the change in $b$. It checks the new matrices on individual determinants by an independent diagonal contraction formula. For two $h$-sets at distance $i$ the kernel projector entry is $(1-h/(N-h+1))(-1)^i/\binom{N-h}i$: the diagonal is rank divided by dimension and contraction gives successive ratio $-(i+1)/(N-h-i)$. Indeed the lift is injective below the middle by the commutator. The script also checks all move ratios, the cap inequalities at 90 decimal digits on the consecutive range, and rejection of altered inputs.
* **projectwalk26.py** verifies all endpoint comparisons by exact arithmetic. It also compares the bounds point by point with $247000$ individual orbital steps and recomputes the limiting ratio from the full telescoping product.

Keep **verifyrange26.py**, **replayrange26.py** and **checktwelve28.py** with **verifytwelve28.py** and **replaytwelve28.py** in the same directory for imports. No earlier data files are read by these programs. The preceding theorems used here have their own proofs and checks.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/six231.pdf).
* [E] [Every even cut of 26 through 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/extend26.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/exact66.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/ten26.pdf).
* [C] [Every even cut of 26 and 28 through 630 orbitals](https://github.com/DelicateNorman/pc-90157/blob/d71e2ec1d287b89ae5b47cf61ca48e0a488e4424/range630.pdf).
