---
title: "Yang pairing at all even cuts of thirty fermions from 104 orbitals onward"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a unit thirty-form $\Psi$ on $\mathbb C^{2m}$ let
$A_{I,J}=\langle e_I\wedge e_J,\Psi\rangle$ with $|I|=2r$, $|J|=30-2r$.
Use orthonormal increasing determinants and an inner product linear in its second argument. Thus $\operatorname{Tr}(AA^*)=\binom{30}{2r}$, as in [Q].

**Theorem.** For every integer $m\ge52$ and $1\le r<15$,
$$
 \max_{\|\Psi\|=1}\lambda_{\max}(AA^*)=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
Equality holds precisely at
$$
 P_{15},\qquad P_q=\frac{\omega^q}{q!\sqrt{\binom mq}},
 \qquad\omega=\sum_{i=1}^m e_{2i-1}\wedge e_{2i},
$$
up to unitary change of orbitals and phase. Arbitrary complex inputs are allowed.

Use [T] for $52\le m\le120$ and [W] for $121\le m\le500$. We prove **$m\ge500$** here, with the first point in common. The same result for $16\le m\le27$ was stated in [T]. This leaves only the 24 half-dimensions $28,\ldots,51$ to check for an all-cut result at 30 particles. Neither this gap nor the conjecture for arbitrary particle numbers is settled by this paper.

# Simultaneous choice of cut

Assume $m\ge500$. As in [W], write $F_j$ for the maximum squared modulus of volume in the product of unit forms $A_i$ of degrees $b_i=2j_i$, where $j$ sums to $m$. Its trial value on common pairing powers is
$$
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Both expressions are symmetric. For $j=(r,15-r,m-15)$ these are the maximum in the theorem and the proposed value, respectively: at fixed $A_2$ optimize over the first two positions to obtain the squared top singular value of the split of $*A_2$. Here $*$ denotes signed conjugate complementation.

By transposition take $r\le7$. For $r=1,2,3$ use [R,F,S]. Choose any $r\in\{4,5,6,7\}$ at which $F_j/f_j$ is largest among those four cuts at this same $m$. Set $F=F_j$ and $f=f_j$. Then $F\ge f$. Suppose this cut admits a maximizing triple not consisting of common pairing powers up to phases. Take volume positive. Norming and the one-body identity of [W] give
$$
 A_s A_t=\sqrt F\,*A_a,\qquad
 \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$, with the reduction $R_h$ normalized as in [W].

For the move of $l$ pairs from $s$ to $a$ write $j'$ for the new triple, $h=2l$, and $\iota_g$ for the adjoint of exterior multiplication by $g$. Norming and complementation give
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le
 F_{j'}\|\iota_g(*A_a)\|^2
$$
for each $h$-form $g$. We use
$$
 R_h(A_s)\preceq\alpha R_h(*A_a),\qquad
 \alpha=f_{j'}/f=
 \frac{\binom{j_s}l\binom{m-j_s+l}l}{\binom{j_a+l}l\binom{m-j_a}l}. \tag{1}
$$
Here is the complete justification of $F_{j'}/F\le\alpha$.

* From either short slot to 2 use $h=2$ and the set $\mathcal H_s$ below. The two remaining short entries sum to $15-l\le14$. Use the earlier results through 28 fermions [U] and $F\ge f$.
* Between the two short slots take $h=2$ in **both** directions. The two changed half-degrees still sum to fifteen. For $0\to1$ the smaller is $r-1$, and for $1\to0$ the smaller is $5,6,7,7$ at $r=4,5,6,7$ respectively. At three use [S]. Otherwise the new ratio is at most $F/f$ by the choice of $r$. This includes $r=7$ in the reverse direction, which merely permutes the slots.

This comparison differs from proving the cuts successively. We do not require sharpness of an unresolved neighbor in either direction.

# Inequalities and exact order

Use [W, Pair caps and spectrum] under the nonpairing assumption. Its hypotheses are checked there by polynomial signs for **all $m\ge121$**, independently of the upper endpoint of its matrix certificates. To recall the data, let $U_i=R_2(A_i)$, $D_i=R_2(*A_i)$, $d_i=(j_i+1)(m-j_i)/m-\mathbf1_{i=2}330/m^2$ and $u_i=j_i(m-j_i+1)/m$. We have
$$
 U_i\preceq u_i I,\qquad D_i\preceq d_i I,
 \qquad
 \operatorname{Tr}[(D_2-vI)^2(D_2-yI)]\le(d_2-v)^2(d_2-y), \tag{2}
$$
where $v=210/[m(m-1)]$ and $y=49/10$. The overlap parameters are $\sigma=1-11/(2m)$ and $\eta=1-14/m$. Recheck all 47 scalar tests per cut from [W], using the substitution $m=121+x$ in numerators and denominators of the positive differences. Each resulting polynomial has positive constant and no negative coefficients.

We use the definitions and proofs of the rows in [W, Inequalities at a maximum]. In particular
$$
 \mathcal H_s=\{h\text{ even}:4\le h<b_s,\ \min(h,b_s-h)\le2r\},
 \quad s=0,1 .
$$
For the first diagonal of $K_h(a)$ when $a<2$ we use $h\in\mathcal H_{1-a}$. The upper bound on $\|g\mapsto gA_a\|^2$ used in this row follows from [U] since $j_a+h/2\le14$. The scalar compression at order four uses [F] for all $a$.

Take exactly the six steps of [W, The four identities in row order] at the chosen cut, with a single change to step 5. For clarity:

1. Use the five zero rows $E_0,E_1,E_2,V_0,V_1$, then $F-f$. In pair order $(0,1),(0,2),(1,2)$ append $w_i,Q_i$ alternating over the increasing odd indices below the smaller degree. Append $1$.
2. Take the nonnegative traces of (1) for moves into 2, nested in order $s=0,1$, increasing $h\in\mathcal H_s$, then test position $i=0,1$ with $b_i\ge h$.
3. Take the square projection Grams of [W] through order $2r$, compressing at even orders.
4. Use the specified diagonals and compressions of the removal matrices, in the order of [W].
5. Take the cubic groups for $a=0,1,2$. Include at each $a$ the one-pair comparisons into $a$ from **every other short slot**, in increasing donor order. Thus for $r=4,5,6$ add the following three-by-three block at the end of the first group:
$$
 \mathcal L_{\mathcal C}\left(
 \frac{j_1(m-j_1+1)}{(j_0+1)(m-j_0)}D_0-U_1\right).
$$
   This is positive semidefinite by (1), by taking the trace sandwich against any real combination of the three Hermitian operators of $\mathcal C$ in [W]. At $r=7$ this block was already included.
6. Append the right side minus the left side of the trace inequality in (2).

# Certificates on the whole half-line

Keep **tail30.json.gz** compressed. Its four JSON lines are $[r,Y]$ for $r=4,5,6,7$. The entries of $Y$ are integer polynomials in $m$, constant coefficient first. Use the row order above, reading the lower triangle of each matrix row by row and reflecting. Weight by trace products, counting each off-diagonal twice. Here are the checks:
$$
\begin{array}{c|rrrrr}
 r&|Y|&\max\deg Y&\text{blocks}&\text{zero coordinates}&\text{positive coefficients}\\\hline
4&239&205&100&90&19550\\
5&251&206&110&95&21732\\
6&259&241&116&97&27328\\
7&267&241&122&99&28927
\end{array}
$$

First the weighted sum of the rows vanishes in every formal coordinate of [W]. The new block uses the same cubic variables. Clear the common denominator (positive for $m\ge121$ by translation) and check the polynomial identities exactly. The maximum degrees after clearing are bounded by $263,267,299,296$ respectively.

The first five equation multipliers are unrestricted. For every remaining symmetric multiplier block $B$ (including scalars), put $d_i'=\deg B_{ii}$, $d=\max_i d_i'$ and $e_i=d-d_i'$. Check $d_i'\ge0$. Test the following polynomials:

* If all $e_i$ are even, form $H_{ij}(m)=m^{(e_i+e_j)/2}B_{ij}(m)$. Check $\deg H_{ij}\le d$ and positive definiteness of every coefficient matrix of $H(500+x)$ through degree $d$.
* Otherwise write $m=5t^2$. Form $H_{ij}(t)=t^{e_i+e_j}B_{ij}(5t^2)$. Check $\deg H_{ij}\le 2d$ and positive definiteness of every coefficient matrix of $H(10+x)$ through degree $2d$. There are five such blocks at each cut.

Both operations are congruences by invertible diagonal matrices on the stated range. In the second case $t=\sqrt{m/5}$ is real and at least 10; no integrality of $t$ is needed. Consequently every tested $B(m)$ is positive definite for all $m\ge500$, including the endpoint.

At the posited maximizer every term after the equations is nonnegative, and the term for $1$ is strictly positive. This contradicts the zero identity. If the largest ratio exceeded one, its maximizing triple could not be simultaneously paired, so this proves the sharp value. All four ratios are now one, by the trial. Hence each cut qualifies for the same contradiction, excluding any nonpaired maximizing triple at any of the four cuts. Since every maximizing state supplies a last input by complementation, this proves necessity for equality. The trial and unitary invariance give sufficiency.

# Verification and discovery

Run in the repository root using Python 3.10 or later, python-flint and preferably gmpy2, with assertions enabled. Keep the three **window30** programs and their imports [W]. The joint switch adds the reverse comparison; it defaults to off for [W].

~~~sh
python3 -B verifytail30.py
python3 -B replaytail30.py
python3 -B checktail30.py
~~~

The first program checks the signs and rational identities symbolically. The second recomputes the sign matrices by expanding monomials one by one and eliminating from the other corner. It also checks in mixed transfer weights and complementary cubics at 445 points per cut (500 through 940, then 1025, 5000, $10^5$ and $10^9$). These extra evaluations are not used to infer signs for the intervening or larger dimensions. The third checks the two comparison modes, paired inputs, cap hypotheses and 152 corruptions. These include an equation error invisible at $m=500$ and a common factor preserving cancellation and positive endpoint and leading signs while changing sign in the interior.

For discovery we tested the limiting arrays from [W]. Optimizing only the constant multiplier at infinity gave unreliable candidate solutions when the other margins were small. We used those solutions to rescale the rows instead, and included both directions between the short slots as in [T]. An initial fit still failed at $m=1025$. Retaining off-diagonal entries between rows with opposite degree parity and testing weighted second differences on a grid in $\sqrt{500/m}$ gave new candidates. We fitted free entries in reciprocal dimension, rounded and solved the remaining equations over rational functions. The proof uses only the resulting integer polynomials.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/README.md).

* [W] [Thirty fermions in 104 to 1000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7d5ddcf36cb362d87bcbfef126c75f9bc1ac44b3/window30.pdf).
