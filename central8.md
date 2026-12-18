---
title: "The eight-particle Yang bound on the central line and in 23 quadrants"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

On $\mathbb C^{2m}$ take orthonormal increasing determinants, ordinary exterior multiplication and the inner product linear in the second entry. For $4<n<m$ take $k,l$ to be $n-4,m-n$ in either order. Thus $4+k+l=m$. We use the split reductions $R_h$ of [Q,S], with $\operatorname{Tr}R_h(\Psi)=\binom{2n}h$ for unit $2n$-forms.

**Theorem.** The maximum over all complex unit inputs satisfies
$$
 \max_{\|\Psi\|=1}\lambda_{\max}(R_8(\Psi))
 = f=\binom{k+4}4\binom{l+4}4\bigg/\binom m4 \tag{1}
$$
in either of the following situations:

1. $k=l$, with no size condition;
2. $k\ge u$ and $l\ge v$ for any column in the tables below.
$$
\begin{array}{c|rrrrrrrrrrrr}
 u&15&16&17&18&19&20&21&22&23&24&25&26\\
 v&9481&364&195&138&108&91&79&71&64&59&56&52\\ \hline
 u&27&28&29&30&31&32&33&34&35&36&37\\
 v&50&47&45&44&42&41&40&39&38&37&37
\end{array} \tag{2}
$$

In particular the central line $n-4=m-n$ is exact, and so is the range with both $n-4,m-n\ge37$. This is a partial result for [Q]. We do not claim (1) for all remaining parameters or classify equality here.

In the equivalent formulation maximize squared absolute volume on unit complex forms of half-degrees $(4,k,l)$. Maximizing first over the remaining form gives the squared norm of the product of the other two. Fixing one form gives the squared top singular value of the split of its signed conjugate complement. Thus any order gives the same optimum. Counting the contributions of the common paired powers
$$
 P_a=\omega^a/(a!\sqrt{\binom ma}),\qquad \omega=\sum_{i=1}^m e_{2i-1} e_{2i}
$$
gives the lower bound $f$, attained in (1) by $P_n$.

We use the projection formulas of [D], the general trace and cap arguments of [A] and the spectral lemma and six-particle theorem of [S] as parts of the proof. We give the complete row choices and finite verification instructions below.

# The quadrants

For unit forms $X,Y$ of degrees $8,2l$ put $T_i=\operatorname{Tr}R_i(X) R_i(Y)$, so $T_0=1$. Define
$$
 \begin{aligned}
 S_i&=\sum_{h=0}^8(-1)^h\binom{2l-h}i T_h
 =\sum_{j=0}^i\binom{2l-j}{i-j}\binom{8+2l-i-j}{8-j} w_j,\\
 Q_j&=\sum_{h=j}^8\frac{(-1)^{h-j}\binom hj^2}{\binom{2k+h+j+1}{h-j}}T_h.
 \end{aligned} \tag{3}
$$
Use $0\le i,j\le8$. Here $S_0=\|XY\|^2$. Both $w_j$ and $Q_j$ are nonnegative by [D, (3)–(5)]: they are transfer weights and rectangular projection norms squared. In the second sum for $S_i$ we use transfer in the direction removing indices from the second form. Equivalently the $S_i$ are the sums of squared products after those $i$ removals [A].

Use the identity
$$
 f T_0-S_0=y_1w_1+y_2Q_1+y_3w_3+y_4Q_3+y_5w_5+y_6Q_5+y_7w_7+y_8Q_7. \tag{4}
$$
The following rational arithmetic specifies and verifies the eight coefficients.

1. Work in the nine formal coordinates $T_0,\ldots,T_8$ over $\mathbb Q(k,l)$. Compute the $w_j$ by increasing substitution in (3). Solve (4) on the first eight coordinates by elimination in the displayed order with nonzero pivots in this field. Substitute to check all nine coordinates, including the last.
2. Write the fractions in reduced form with integer coefficients and positive leading denominator coefficients in lexicographic order $k,l$. In **wide8.json**, the $i$-th numerator and denominator are represented by lists of triples $[a,b,c]$ for terms $c k^a l^b$. For every column in (2) substitute $k=u+x,\ l=v+y$ in each of the sixteen polynomials. All have positive constant and no negative coefficients.

The counts before translation are
$$
\begin{array}{c|rrrrrrrr}
 i&1&2&3&4&5&6&7&8\\
 \deg\text{ numerator}&24&20&23&20&22&20&21&20\\
 \deg\text{ denominator}&16&16&16&17&16&18&16&19\\
 \text{numerator terms}&163&118&146&128&128&137&109&145\\
 \text{denominator terms}&108&108&108&119&108&130&108&141
\end{array}
$$
Thus the fractions, without any need to specialize the elimination pivots, are defined and positive throughout (2). This proves the upper bound in these quadrants.

**verifywide8.py** performs this calculation. Independently, **replaywide8.py** uses $w_s$ as coordinates, with coefficients of $T_i$ given by
$$
 \sum_{t=0}^i(-1)^t\binom{8-s}t\binom{2l-s}t\binom{s}{i-t},
$$
and computes $Q$ by descending substitution in $T_i=\sum_{h=i}^8\binom hi^2 Q_h/\binom{2k+2h}{h-i}$ as in [D]. The cleared identity has total degree at most $134+4+16+8+8=170$: the eight denominators contribute 134, the denominator of $f$ contributes four, the four longest products of consecutive factors in (3) contribute $7+5+3+1=16$, the largest numerator degree increase is eight, and the transfer substitution adds at most eight. Thus the 14,706 nodes $(37+i,37+j)$ with $i,j\ge0$ integers and $i+j\le170$ suffice by triangular interpolation. The replay checks 132,354 equations, 78,522 forward differences for positivity and 16 changes to the fractions.

# The central line

Let $k=l$. For $1\le k\le11$ we have $m=2k+4\le26$, covered by [P]. For $k\ge37$ use (2). It remains to treat $12\le k\le36$.

Suppose the maximum squared volume is $F>f$. At fixed first slot, the symmetric bilinear pairing on the two $2k$-forms has a diagonal maximum. Indeed $4YZ=(Y+Z)^2-(Y-Z)^2$ and $\|Y+Z\|^2+\|Y-Z\|^2=4$ on unit inputs. Thus we can take unit maximizing inputs $A_0=X,A_1=A_2=Y$. Choose positive volume $\sqrt F$. They cannot be simultaneously paired up to phases, and the norming relations in [A] hold for the three positions since this is still a global maximum.

## Notation, caps and moves

Set $j=(4,k,k)$, $b_i=2j_i$, $N=2m$. Use the notation of [A, Certificate rows]:
$$
 T_h(s,t)=\operatorname{Tr}R_h(A_s)R_h(A_t),\qquad
 S_h(s,t)=\sum_{v=0}^{\min(b_s,b_t)}(-1)^v\binom{b_t-v}h T_v(s,t).
$$
Thus $F=S_0(0,1)$, $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$. Positions 1 and 2 use the same form in every trace. The one-body sum is $R_1(X)+2R_1(Y)=I$ by norming [A].

Use the four caps $d_0,d_1,u_0,u_1$ on the largest eigenvalues of $R_2(*X),R_2(*Y),R_2(X),R_2(Y)$ respectively, with $*$ signed conjugate complementation. Check the full hypotheses of [A, Caps at order two], supplying the repeated values also at position 2. These proofs use only simultaneous nonpairing, $F\ge f$ and norming, and hence apply here. In particular no assumption on a neighboring eight-particle cut is necessary.

For $h=2,4,6,8$ put $a=4-h/2$ and
$$
 \alpha_h=\binom{a+k}a\binom{m-k}a\bigg/\left(f\binom ma\right).
$$
We use
$$
 R_h(X)\preceq\alpha_h R_h(*Y). \tag{5}
$$
Indeed for any $h$-form $g$, $F\|\iota_g X\|^2=\|(gY)Y\|^2$ by norming. Here $\iota_g$ is adjoint to multiplication by $g$. The triple for the latter product has half-degrees $(a,k+h/2,k)$ with $a\le3$. Its sharp bound $f\alpha_h$ follows from [R,P,S] or duality at $a=0$. Use $F\ge f$ and $\|gY\|=\|\iota_g(*Y)\|$. These are the only degrees moved in this proof.

## Scalars in order

The three zero rows, followed by the first two nonnegative rows, are
$$
 \sum_{t=0}^2 T_1(i,t)-b_i\quad(i=0,1),\qquad S_0(1,1)-F,\qquad F-f,\qquad 1 .
$$

Use the full self transfer on $Y,Y$, with $b=2k$. Its weights $W_s$ sum to one and have only even indices. In fact the transfer formula gives
$$
 T_i(1,1)=\sum_{s=0}^b W_s\sum_{t=0}^i(-1)^t\binom{b-s}t^2\binom{s}{i-t}.
$$
At $i=b$ the inner expression is $(-1)^s$. Thus $T_b=1$ and nonnegativity eliminate the odd weights. For $0\le h\le b$,
$$
 S_h(1,1)=\sum_{s\le h}W_s\binom{b-s}{h-s}\binom{2b-h-s}{b-s}
$$
by the same transfer expansion as in (3) [A,D]. Both formulas are valid since $2b\le N$. Append $W_0,W_2,\ldots,W_b$ in order.

Use the projection matrices of [A]
$$
 M_h(s,t)=T_h(s,t)-\sum_{i=0}^{h-1}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{N-2i}{h-i}}M_i(s,t),\qquad M_0(s,t)=1 .
$$
Append $M_h(1,1)$ for $h=9,\ldots,H$, with $H=36$ for $k=18$ and $H=14$ otherwise. Equivalently these are
$$
 \sum_{i=0}^h\frac{(-1)^i\binom{b-h+i}i^2}{\binom{N-2h+i+1}i}T_{h-i}(1,1)
$$
by the alternating projector [C]. The range has $h\le b$ and $2h\le N$.

Append $w_i,Q_i$ from (3) on $X,Y$ with $l=k$, alternating for $i=0,\ldots,8$. Next, for $h=2,4,6,8$ and within each $h$ for $i=0,1$ except $(h,i)=(8,0)$, append
$$
 \alpha_h S_{b_i-h}(1,i)-T_h(0,i).
$$
This is the trace of (5) against $R_h(A_i)$ using the complement formula [A].

Finally put $U_i=R_2(A_i)$, $\mu=\binom b2/\binom N2$ and $x=u_1 p/1000$ with $p$ specified in the data. Apply the spectral lemma of [S] with $q=k$, $c=u_1$. Check $1<x<c$, $0<b_t<1$ in its recursion and both inequalities of [S, (2)]. Append
$$
 (c-\mu)^2(c-x)+(x-\mu)\operatorname{Tr}(U_1-\mu I)^2-\operatorname{Tr}(U_1-\mu I)^3\ge0 .
$$

## Matrices in order

Use $M_1(0,0)$ as a scalar, then $M_h$ restricted to positions $0,1$ at $h=2,\ldots,8$ in order.

For omitted positions $a=0,1$ in turn, and within each for $h=2,4,6,8$, use the matrices $K_h(a)$ of [A, (5)–(6)], with the exceptional order in those formulas changed from six to **eight**. More explicitly, with $s<t$ the two remaining positions, $v=(\binom{b_s}h,\binom{b_t}h)^t$, $D=\binom{N-b_a}h$ set
$$
 G=\begin{pmatrix} S_h(t,s)&z\\z&S_h(s,t)\end{pmatrix},\qquad
 z=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\qquad
 B=\frac{G-(F-f)vv^t/D}f .
$$
For $a=0$ both forms are $Y$, so $z=S_h(1,1)$ by self symmetry. Let $P$ be the trace matrix on $(A_s,A_t,*A_a)$ at order $h$ as in [A]. Then
$$
 K_h(a)=
 \begin{pmatrix} B&v\\v^t&D\end{pmatrix}-P/\lambda,\qquad
 \lambda=
 \begin{cases}
 d_a & h=2,\\
 \binom{m-j_a}{h/2}\binom{j_a+h/2}{h/2}/\binom m{h/2} & h=4,6\ \text{or } (h,a)=(8,0).
 \end{cases}
$$
For $(h,a)=(8,1)$ use instead
$$
 K_8(1)=\frac{1}{f}\left(\begin{pmatrix}G&Fv\\Fv^t&FD\end{pmatrix}-P\right).
$$
The Gram proof of [A] works at all these orders. For the cross term one chooses $h$ of the exchanged indices and the sign stays $(-1)^i$ since $h$ is even [C, Linear rows and matrices]. The squared creation caps at orders four and six are the theorems [P,S]. At order eight the half-degrees for the cap are $(4,4,2k-4)$ for $a=0$, known by [P, Fourteen and sixteen fermions], and $(4,k,k)$ for $a=1$, bounded by $F$ itself. Thus the last matrix uses no conjectured estimate.

Append the following compressions (indices $0,1,2$ within the matrix):

* For $h=2$ take $(I_2\mid -c')K_2(a)(I_2\mid -c')^t$, where $c'=(\binom{j_s}2,\binom{j_t}2)^t/\binom{m-j_a}2$. At $a=0$ keep only its first diagonal entry.
* For $h=4,6$ take the principal submatrix on indices $0,2$ if $a=0$, otherwise the entire matrix.
* For $h=8$ take the first diagonal entry at $a=0$, and the principal submatrix on indices $1,2$ at $a=1$.

## Shared cubic rows

Use [A, Shared cubics], with $L_i$ half the sum of the actions of $R_1(A_i)$ on the two orbitals. Take the operator list and matrices
$$
 E=(I,U_0,U_1,L_0),\qquad L_1=(I-L_0)/2,\qquad D_a=I-2L_a+U_a,\qquad
 \mathcal L(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(E_i Z E_j).
$$
Here $D_a=R_2(*A_a)$ and the formula for $L_1$ uses the one-body sum with two identical inputs. For $\mathcal L(I)$ use the trace Gram in [A]; use one variable for each of the ten unordered triples from $U_0,U_1,L_0$ with repetition, by cyclicity and conjugation.

For each $a=0,1$ take the following blocks in order.

1. Use the joint Gram from [A] at order two,
$$
 \begin{pmatrix}B&Y'\\ (Y')^t&\mathcal L(D_a)\end{pmatrix},
$$
where $Y'$ consists of the rows of $\mathcal L(I)$ corresponding to $U_s,U_t$ in the remaining positions, with $U_2=U_1$. For $a=0$ delete the second row and column of the entire block (duplicate removal). The sizes are thus five and six.
2. Use $\mathcal L$ on each of
$$
 U_a,\quad d_a I-D_a,\quad u_a I-U_a,\quad (m+1-j_a)L_a-U_a,\quad
 (j_a+1)(I-L_a)-D_a .
$$
3. Only at $a=1$, append $\mathcal L(\alpha_2 D_1-U_0)$ by (5).

The first two steps are the same Gram and occupation bounds as in [A], restricted to the four listed test operators. In particular the cubic test on a positive operator $Z$ is nonnegative since it evaluates $\operatorname{Tr}(V Z V)$ for a Hermitian linear combination $V$.

## Exact checks and contradiction

For $k=12,\ldots,36$ the corresponding record of **central8.jsonl** is $[k,H,V,W,p,Y']$, using $W,Y'$ here for data arrays. Divide $V$ by $10^9$ to give $\sigma,\eta_0,\eta_1$. Read $W$ as four numerator-denominator pairs for $d_0,d_1,u_0,u_1$. Duplicate the second position for the third in the overlap and cap tests of [A]. Read the integers in the last array as multipliers in the above order, with symmetric matrices specified by lower triangles in row order. Pair matrices by trace (double off-diagonals).

The following checks hold using only rational arithmetic. All parameter inequalities pass. For the four caps per record the tests II and III of [A, (4)] suffice, with 50 successes each in that order. After the three zero rows all scalar multipliers and leading principal minors of matrix multipliers are strictly positive. Expand the entire sum in the following $k+23$ formal coordinates:
$$
 1,\quad T_i(0,0)\ (1\le i\le4),\quad T_i(0,1)\ (1\le i\le8),\quad
 W_0,W_2,\ldots,W_{b-2},\quad \text{ten cubics}.
$$
Use $W_b=1-\sum_{s<b,\ s\ {\rm even}}W_s$. All coefficients vanish. The totals are 6,422 integer multipliers, 3,647 strict signs and 1,175 zero coefficients.

This is impossible at the putative maximum: the constant row $1$ has strictly positive multiplier and all other pairings are nonnegative. This proves (1) on the remaining central cases.

**verifycentral8.py** checks these identities. Numerical semidefinite search was followed by exact linear correction. **replaycentral8.py** uses instead the self purities of $Y$ through order $k$ and the mixed transfer weights, reconstructs all self weights by triangular substitution, polarizes the Gram inequalities, and replaces $L_0$ in the cubic coordinates by $D_0$. It checks definiteness by reverse integer elimination and the spectral criterion by forward products for 4,591 possible counts of at least two large eigenvalues.

**checkcentral8.py** checks the corners of (2), tests 275 inequalities in 80-digit arithmetic, checks the cut permutations, rejects 375 alterations of the finite data and tests the self weights and eighth-order removal formulas directly on complex examples. At $(36,36)$ and $(15,9480)$ at least one fraction in (4) is negative; these are controls on the method, not counterexamples.

# References

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6. For the leading asymptotic see [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8.
* Zhang and Cui for [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [D] [Arbitrary-order regime](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/wide.pdf); [C] [Rectangular projections](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/cross42.pdf); [A] [Trace formulas and cap tests](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/six231.pdf); [S] [Six-particle theorem and spectral estimate](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/spectrum.pdf); [P] [Index of preceding proofs](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/README.md), including [four-particle reductions](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/fourall.pdf), [fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/sixteen.pdf) and [50 and 52 orbitals](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/cross52.pdf).
