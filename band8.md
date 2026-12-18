---
title: "Sharp eight-particle reductions through 100 orbitals, with all equality states"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

On $\mathbb C^{2m}$ use ordinary exterior multiplication, orthonormal increasing determinants and the inner product linear in its second entry. Write $R_h(X)=X[h]X[h]^*$, where $X[h]_{I,J}=\langle e_I e_J,X\rangle$ with $|I|=h$, $|I|+|J|=\deg X$. In an orthonormal basis put
$$
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},\qquad
 P_j=\omega^j/(j!\sqrt{\binom mj}).
$$

**Theorem.** For $4<n<m\le50$ the eight-particle bound is
$$
 \max_{\|\Psi\|=1,\ \deg\Psi=2n}\lambda_{\max}(R_8(\Psi))
   =\binom n4\binom{m-n+4}4\bigg/\binom m4 . \tag{1}
$$
Equality holds precisely at the paired powers $P_n$ up to choice of orthonormal basis and phase. The same conclusions hold on the central line $n-4=m-n\le36$. The trace here is $\binom{2n}8$. Neither the general eight-particle problem nor equality throughout the unbounded quadrants of [B] is claimed.

For nonnegative triples $j=(j_0,j_1,j_2)$ of sum $m$, put
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!},\qquad
 R(j)=F_j/f_j .
$$
Here brackets denote the top coefficient and $A_i$ are arbitrary complex unit forms of degrees $b_i=2j_i$. The maximum exists by compactness. The paired powers in a common basis have squared coefficient $f_j$ by counting. Thus $R(j)\ge1$. A zero entry gives ratio one by duality.

We prove $F_j=f_j$ and simultaneous pairing up to phases for the indicated positive triples $(4,k,l)$, with $k=n-4,l=m-n$ in either order. Maximizing over one input gives the squared exterior norm of the other two. Fixing $A_2$ and maximizing over the first two gives the squared largest singular value of the split at eight of the signed conjugate complement $*A_2$. Since complementation takes $P_l$ to $P_{m-l}$ up to phase, this proves exactly the state assertion, including its converse.

# Equality on the finite central segment

For $k=l\le11$ use [P]. Let $12\le k=l\le36$. The central calculation [B] proves $F_j=f_j$. We first check that its certificates actually exclude a **nonpaired** maximizing triple $(X,Y,Y)$. If there were one, adjust phases for positive volume. Its norming identities still hold. The overlap exclusion and the order-two caps in [B] require nonpairing, norming and $F_j\ge f_j$, not strict inequality. The moves in [B, (5)] only go to a triple with minimum at most three, and use $F_j\ge f_j$. The removal matrices there use the same weak inequality and the actual maximum $F_j$ at the exceptional order. All other rows, including $F_j-f_j=0$, are still nonnegative or positive semidefinite apart from the three equations. The contradiction in [B] comes from the **strictly positive coefficient of 1**, which remains present. This proves simultaneous pairing on the diagonal.

Now fix $X$ in any maximizing triple $(X,Y,Z)$, with no relation assumed between the other inputs. Write $\mathcal B(V,W)=[XVW]$. This is symmetric by even degree. Let $M$ be the maximum of $|\mathcal B(V,V)|$ on the unit sphere. Then
$$
 4|\mathcal B(Y,Z)|\le M\left(\|Y+Z\|^2+\|Y-Z\|^2\right)=4M.
$$
Since a diagonal pair is allowed in the original problem, $M=\sqrt{F_j}$. A maximizing diagonal pair exists, so the fixed $X$ is a paired power by the preceding paragraph.

To see what this implies in the **same basis** for $Y,Z$, use the primitive decomposition [C, Paired overlap]. With $X=P_4$ up to phase, $\mathcal B/\sqrt{f_j}$ couples only equal levels $h=0,\ldots,k$ of the other two forms. The bracket on each is unitary times the factor
$$
 \binom kh\bigg/\binom{m-k}h=\binom kh\bigg/\binom{k+4}h .
$$
This equals one at level zero and is strictly smaller for $h>0$. By Cauchy–Schwarz on the lists of component norms, attaining one forces both lists to be supported at zero (their norms are one and they must agree). This line is spanned by $P_k$. Thus the classification is valid without any diagonal restriction on the maximizing triple.

# A closed set of comparisons

For $m\le27$ we use [P] on triples $(4,k,l)$, including permutations. In particular, neither of the two exceptions $(5,11,11)$ and $(8,9,10)$ of the first calculation at $m=27$ contains four. For $(4,k,l)$ with $k=1$ use [R] on the complement of the third input: equality forces it to be paired, with the second input in the simple top two-form line, then the first input proportional to the contraction by that two-form. Simplicity follows also from [C]: with the third slot paired the only other common level for degrees eight and two has relative factor $\sqrt{4/((m-4)(m-1))}<1$. At $k=2$ use [P, four-particle theorem], at $k=3,4$ use [P, fourteen and sixteen fermions], and at $k=5$ use [P, eighteen fermions]. In particular for $k=3$ the relevant pair of half-degrees is $(3,4)$, not an arbitrary use of a six-particle uniqueness statement.

Fix $28\le m\le50$. Consider **all** triples at this $m$ with minimum at most four, allowing zero. By [S] and its preceding results those with minimum at most three have ratio one. If some ratio exceeds one, take a triple with largest ratio among all those considered. It must, up to permutation, be on the list
$$
 j=(4,k,l),\qquad 6\le k<l,\qquad k+l=m-4. \tag{2}
$$
A simultaneous pairing cannot maximize on it. If instead all ratios equal one but a nonpaired maximizer exists on (2), take that triple: its ratio is again largest. Thus in both situations we have $F=F_j\ge f=f_j$, a nonpaired maximizing input, and $R(j')\le R(j)$ for every triple considered. No restriction on the ratio for minimum five or more is used. A contradiction in every case of (2) proves both assertions.

Choose phases for positive volume $\sqrt F$. Norming in each slot gives
$$
 A_s A_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I
$$
for distinct $s,t,a$ in the first identity. For the sum, apply the occupation of any unit orbital as a derivation on volume and use norming in each term [A]. For ordered $s\ne t$ and $h=2,4,6,8$ move $h/2$ from $j_s$ to $j_t$, forming $j'$. Exactly when $\min j'\le4$ we **use** the estimate
$$
 R_h(A_s)\preceq\frac{f_{j'}}f R_h(*A_t). \tag{3}
$$
Indeed for any $h$-form $g$, norming and even degree give
$$
 F\|\iota_g A_s\|^2=\|(g A_t)A_a\|^2\le F_{j'}\|g A_t\|^2
 \le F(f_{j'}/f)\|\iota_g(*A_t)\|^2 ,
$$
where $\iota_g$ is adjoint to multiplication by $g$. No estimate on a neighboring case is conditional on that case having already been proved.

# Exact certificates

Use [A, Caps at order two and Certificate rows] as part of this proof. The removal order now reaches eight, and two additional inequalities come from [S]. Here are specifications in full for the choices of rows and parameters. Number the positions from zero. Put $N=2m$,
$$
 T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t),\quad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Use $T_0=1$, self symmetry $T_i(s,s)=T_{b_s-i}(s,s)$, and $F=S_0(0,1)$.

In increasing order of $m$ then $k$ in (2), each record of **band8.jsonl.gz** is
$$
 [k,l,V,W,(p_1,p_2),Y].
$$
Divide $V$ by $10^9$ for $\sigma,\eta_0,\eta_1,\eta_2$. Each of the six entries of $W$ is a numerator-denominator pair, giving the three caps $d_i$ for $D_i=R_2(*A_i)$, then the three caps $u_i$ for $U_i=R_2(A_i)$. Check the overlap tests and [A, (4)] on $q=j_i$ for $d_i$, $q=m-j_i$ for $u_i$, both with $\eta_i$. These are valid as we chose a nonpaired norming triple at $F\ge f$; the paired overlap proof does not require a degree to equal three.

### Scalars

* First the five equations, in the order $\sum_{t=0}^2T_1(s,t)-b_s$ for $s=0,1,2$, then $S_0(0,2)-F,\ S_0(1,2)-F$. Append $F-f$ and $1$.
* In lexicographic order of $s<t$, and within that in order $i=0,\ldots,b_s$, append $w_i(s,t),Q_i(s,t)$, alternating. These are [A, Scalars], equivalently [B, (3)] with degrees $b_s,b_t$ and $2k$ there replaced by $N-b_s-b_t$. They are nonnegative by the transfer and rectangular projection formulas, since $b_s+b_t\le N$.
* For ordered $s\ne t$ in lexicographic order, take $h=2,4,6,8$ in order subject to the move test in (3). For $i=0,1,2$ except $i=s,h=b_s$, append $(f_{j'}/f) S_{b_i-h}(t,i)-T_h(s,i)$. This is the trace of (3) against $R_h(A_i)$, using the complementary trace identity of [A].
* For $i=1,2$, apply [S, spectral estimate (2)–(3)] with $q=j_i$, $c=u_i$, $x=c p_i/100$, $\mu=\binom{2q}2/\binom N2$. In particular $1<q<m$; check $1<x<c$, all $0<b_t<1$ in that recursion and its two strict inequalities. Append
$$
 (c-\mu)^2(c-x)+(x-\mu)\operatorname{Tr}(U_i-\mu I)^2
        -\operatorname{Tr}(U_i-\mu I)^3.
$$
The earlier estimate is for arbitrary unit inputs; it does not use an order-six restriction on $q$.

### Matrices

**Square projections.** Take the square projections $M_h$ of [A] in order for $h=1,\ldots,8$, restricting to positions $0,1$ at $h=1$ only. These are projection Grams since $h\le\min(b_i,N-b_i)$ for each position.
**Removal.** For $a=0,1,2$ in order take the removal matrices $K_h(a)$ for $h=2,4,6,8$. Use [A, (5)–(6)] with the exceptional order changed to **eight**, as in [B, Matrices in order], keeping the two remaining labels $s<t$ distinct. Explicitly, with $v_i=\binom{b_i}h$ for $i=s,t$, $D=\binom{N-b_a}h$, put
$$
 G=\begin{pmatrix}
 S_h(t,s)&\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t)\\
 \sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t)&S_h(s,t)
 \end{pmatrix},\qquad B=\frac{G-(F-f)vv^t/D}{f}.
$$

Let $P$ be the trace Gram of the order-$h$ reductions of $A_s,A_t,*A_a$. Use
$$
 K_h(a)=\begin{pmatrix} B & v\\v^t&D\end{pmatrix}-P/\lambda ,
$$
with $\lambda=d_a$ at order two; at orders four and six, and at eight with $a=0$, take $\lambda=f_{(h/2,j_a,m-j_a-h/2)}$. For $h=8$ with $a=1,2$ take instead
$$
 K_h(a)=\left(\begin{pmatrix} G & Fv\\ Fv^t&FD \end{pmatrix}-P\right)/f .
$$
The ordinary cases use the cap on $R_h(*A_a)$ from [P,S] (at eight with $a=0$ the triple is $(4,4,m-8)$). In the last display the cap is **$F$ itself**, since the half-degrees are a permutation of $j$. Thus no use of (1) is required for this cap. Indeed in the Gram argument [A,B], projecting off multiplication by $A_a$ in the Hilbert–Schmidt space gives $G/F\succeq vv^t/D$, so $B-G/F=(F/f-1)(G/F-vv^t/D)\succeq0$ even when $F=f$.

At $h=2$ use $(I_2\mid -z)K_2(a)(I_2\mid -z)^t$, where $z_i=\binom{j_i}2/\binom{m-j_a}2$ for $i=s,t$. At $h=4,6$ use the whole matrix. At $h=8$ take only its first diagonal entry if $a=0$, otherwise the last two rows and columns as a principal submatrix.

**Cubics.** Finally use [A, Shared cubics]. Write $L_i$ for half the sum of the two one-body actions of $R_1(A_i)$ on the exterior square. Thus $D_i=I+U_i-2L_i$, $L_2=I-L_0-L_1$. With $E=(I,U_0,U_1,U_2,L_0,L_1)$ put $\mathcal L(V)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i V E_j)$. For each $a$ in order with $s<t$ remaining, take
$$
 \begin{pmatrix}B&Y'\\(Y')^t&\mathcal L(D_a)\end{pmatrix}
$$
at $h=2$, with $Y'$ the rows for $U_s,U_t$ of $\mathcal L(I)$. Next take $\mathcal L$ on each of
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad (j_a+1)(I-L_a)-D_a .
$$
Then for $i=s,t$ in order, if moving one from $j_i$ to $j_a$ is allowed in (3), append $\mathcal L((f_{j'}/f)D_a-U_i)$. These use the joint Gram and occupation bounds of [A], and (3); the tests on positive operators are nonnegative by taking the trace after sandwiching with any real linear combination of $E$.

### Contradiction and verification

Read $Y$ in order as integer multipliers, symmetric ones by lower triangles in row order. Use trace pairings, doubling off-diagonal products. Expand the sum in
$$
 \begin{gathered}
 1;\qquad T_i(s,t)\quad(s<t,\ 1\le i\le b_s);\\
 T_i(s,s)\quad(1\le i\le\min(j_s,8));\qquad
 \text{35 real cubics on the five nonidentity entries of }E.
 \end{gathered}
$$
For the cubics use one coordinate per unordered triple with repetition by cyclicity and conjugation. The number of coordinates is $64+2k+\min(k,8)$.

The following finite checks are over the rationals. For the 270 pairs, the 1,620 caps pass tests I, II, III of [A] respectively 114, 730 and 776 times, trying them in that order. All parameter tests pass. The 201,392 multipliers have positive scalar coefficients after the equations and positive leading principal minors on every block (88,262 strict signs in all). Each of the 25,765 coefficients of the sums is zero. But the term on the row $1$ is strictly positive, while every other term is nonnegative. This excludes both types of counterexample in (2) and completes the proof.

**verifyband8.py** performs these checks in trace coordinates. **replayband8.py** independently checks the identities and signs in mixed transfer coordinates, uses the alternating projection formulas, polarizes the matrix forms and replaces the two lifts by the complementary operators in the cubic basis. It uses reverse elimination and tests the spectral bound by forward products over 70,225 possible counts of at least two large eigenvalues. **checkband8.py** checks coverage in both orders, including 4,458 moves on (2), 2,970 inequalities in 80-digit arithmetic, and 3,338 rejections of altered data. No numerical search result is assumed in the proof.

# Sources used as parts of the proof

[R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6.

Zhang and Cui, preceding papers for [PC-90157, issue #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Trace, norming and cap tests](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/six231.pdf).
* [B] [Central eight-particle proof](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/central8.pdf).
* [C] [Rectangular projections and paired overlaps](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/cross42.pdf).
* [S] [Six-particle bound and spectral estimate](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/spectrum.pdf).
* [P] [Earlier proofs and verification index](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/README.md), including [four particles](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/fourall.pdf), [fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/sixteen.pdf), [eighteen fermions](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/eighteen.pdf), [the relevant 54-orbital cases](https://github.com/DelicateNorman/pc-90157/blob/08cc0533a7d9043c8906820adab517d95135a931/cross54.pdf).
