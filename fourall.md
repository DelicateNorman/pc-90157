---
title: "Yang pairing for the four-particle reduction in every even dimension"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Work in $\mathbb C^{2m}$, with ordinary exterior multiplication (written by juxtaposition), increasing determinants orthonormal and inner products linear in the second argument. In an orthonormal basis write
$$
 \omega=\sum_{i=1}^m e_{2i-1} e_{2i},\qquad
 P_j=\frac{\omega^j}{j!\sqrt{\binom mj}} .
$$

**Theorem.** For all integers $3\le n<m$ and every unit complex $2n$-fermion pure state, the four-particle reduction in [Q], at trace $\binom{2n}4$, satisfies
$$
 \lambda_{\max}(\gamma^{(4)})\le
 \frac{\binom n2\binom{m-n+2}2}{\binom m2}.
$$
Equality holds exactly for $P_n$ up to phase and unitary change of basis. Equivalently, for any positive $k,l$ with $k+l+2=m$, arbitrary complex unit forms $X,Y$ of degrees $4,2k$ satisfy
$$
 \|XY\|^2\le f=\frac{\binom{k+2}2\binom{l+2}2}{\binom m2}. \tag{1}
$$
The maximizers are exactly $P_2,P_k$ in a common basis up to separate phases. This gives every permutation of the three half-degrees $(2,k,l)$, including the cases where the **complementary** position is the one of half-degree two. It does not establish the unrestricted conjecture for larger minimum half-degree.

The proof uses Yang's two-particle theorem and a finite polynomial identity in **two** indeterminates. It requires no results from finite comparisons at particular dimensions. It builds on the operator method of [A], which treated $k=3$. The key changes here are to subtract a multiple of the two-particle removal map **before** estimating the remaining maps, and to use the transfer weights only on pairs with a four-form. The certificate has 18 polynomial entries and involves no third trace moments. Its integer coefficients are in **fourall.json**; a construction from the formulas in this paper is given below.

# Reduction

The split matrix of an $a$-form $A$ has entries $(A_j)_{IJ}=\langle e_Ie_J,A\rangle$ for $|I|=j$, $|J|=a-j$. Put $R_j(A)=A_j A_j^*$, $\rho_A=R_1(A)$, $U_A=R_2(A)$. For a form $g$, let $L_g$ denote left multiplication and $\iota_g=L_g^*$, conjugate linear in $g$.

For a unit $2n$-form $Z$, the largest eigenvalue of $R_4(Z)$ is the maximum of $|\langle Z,XY\rangle|^2$ over unit $X,Y$ with $k=n-2$, by singular value maximization. Maximizing first over $Z$ gives $\|XY\|^2$. Equivalently use the squared absolute coefficient of unit volume in $XYV$, where $V$ is the signed conjugate complement of $Z$. This makes the symmetry under permutation explicit. The paired powers attain (1) by counting partitions of whole pairs; complementation sends a paired power to the complementary paired power in the same basis up to phase. Thus it suffices to prove (1) and simultaneous pairing of the maximizing triple for $k\le l$, taking $Z=XY/\|XY\|$.

For any unit $2j$-form $A$ we use Yang's theorem [R, Theorem 5.5], converted to trace $\binom{2j}2$:
$$
 U_A\preceq r_j I,\qquad r_j=\frac{j(m+1-j)}m.
$$
For $1<j<m$ attaining $r_j$ forces pairing. On $P_j$ the spectrum is $r_j$ on the line of $\omega$, and
$$
 p_j=\frac{j(j-1)}{m(m-1)}
$$
on its orthogonal complement. Indeed on whole pairs the diagonal is $j/m$ and the off-diagonal entries are $j(m-j)/(m(m-1))$ by counting. A split across two different pairs has diagonal $p_j$ and no other entry in that row, since the remaining singles determine what was removed.

If $k=1$ the two-particle theorem on $Z$ gives $f=r_3$. At equality $Z$ is paired, $Y$ spans its simple top line and $X$ is proportional to $\iota_Y Z$ by equality in Cauchy–Schwarz. This gives the assertion including $m=4$.

Assume henceforth
$$
 k\ge2,\qquad m\ge2k+2,\qquad N=2m.
$$
Take a maximizing pair $X,Y$, put $F=\|XY\|^2\ge f>0$, $Z=XY/\sqrt F$. The three positions are denoted by the letters $X,Y,Z$ and have degrees $a_X=4,a_Y=2k,a_Z=2k+4$. They are distinct **labels**, even if $k=2$. For position $A$ write $j_A=a_A/2$ and $d_A=\binom{a_A}2$.

Norming the first two positions gives
$$
 \langle Z,X'Y\rangle=\sqrt F\langle X,X'\rangle,\qquad
 \langle Z,XY'\rangle=\sqrt F\langle Y,Y'\rangle .
$$
In particular $\iota_X Z=\sqrt F Y$. Also $\rho_Z=\rho_X+\rho_Y$: apply the occupation projection of a unit orbital to $XY$ as a derivation, test against $Z$, and vary the orbital.

# Traces and transfers

Write $T_i(A,B)=\operatorname{Tr} R_i(A)R_i(B)$, $T_0=1$, and
$$
 S_r(A,B)=\sum_{i=0}^{\min(a_A,a_B)}(-1)^i\binom{a_B-i}r T_i(A,B).
$$
We use out-of-range binomials equal to zero. Splitting the determinant pairing gives
$$
 S_r(A,B)=\sum_{|I|=r}\|A(\iota_{e_I}B)\|^2,\qquad F=S_0(X,Y). \tag{2}
$$
Indeed in $\|AB\|^2$ group the two left determinants as $(K,L),(M,H)$ and the right ones as $(K,M),(L,H)$ with $|L|=|M|=i$. Exchanging the blocks gives sign $(-1)^{i^2}$, and the internal signs are the split signs. The Laplace expansion also works on intersecting determinants on one side, since the full pairing then vanishes. Apply this expansion after each removal and count the $\binom{a_B-i}r$ choices among the remaining indices.

For the pair $(X,Z)$ define five weights $w_j$ by
$$
 T_i(X,Z)=\sum_{j=0}^4 w_j
 \sum_{t=0}^i(-1)^t\binom{4-j}t\binom{a_Z-j}t\binom j{i-t},
 \qquad 0\le i\le4 . \tag{3}
$$
These are unique and nonnegative. To see this for $(X,B)$ with $B=Y$ or $Z$, let $b=a_B$ and $E=\sum_s L_{e_s}\otimes\iota_{e_s}$. On bidegree $(p,q)$, $[E^*,E]=q-p$ by anticommutation. Successively split off the kernel of $E^*$ and the range of $E$. This decomposes $X\otimes B$ into strings from $\ker E^*$ at $(j,4+b-j)$. For a starting vector $v$,
$$
 E^*E^h v=h(4+b-2j-h+1)E^{h-1}v.
$$
Moving powers across inner products shows the different starts are orthogonal. Let $w_j$ be the squared norms of the components at $(4,b)$. The divided power $E^s/s!$ multiplies those squared norms by $\binom{b-j}s\binom{4-j+s}s$. On the original tensor, grouping by the remaining second determinant gives squared norm $S_{b-s}(X,B)$, by expansion over transferred subsets. Hence
$$
 S_{b-s}(X,B)=\sum_{j=0}^4 w_j\binom{b-j}s\binom{4-j+s}s .
$$
At $s=b,b-1,\ldots,b-4$ this is triangular with nonzero diagonal. By (2), $\sum_{s=0}^b S_{b-s}(-z)^s(1+z)^{b-s}$ is the generating polynomial of the $T_i$. Substituting and using $\binom{4-j+s}s=\sum_t\binom{4-j}t\binom st$ gives (3) for $B=Z$ and the same formula with $b$ for $B=Y$.

# Two kinds of projection

On linear maps from exterior degree $q$ to degree $p$ use the adjoint pair
$$
 \mathcal C V=\sum_s\iota_{e_s}V L_{e_s},\qquad
 \mathcal D V=\sum_s L_{e_s}V\iota_{e_s}.
$$
Anticommutation gives $[\mathcal C,\mathcal D]=N-p-q$. For $p+q\le N$, writing $\Pi$ for projection onto the kernel of $\mathcal C$ in each bidegree, we obtain
$$
 \|V\|_{\rm HS}^2=\sum_{h=0}^{\min(p,q)}
 \frac{\|\Pi\mathcal C^h V/h!\|_{\rm HS}^2}{\binom{N-p-q+2h}h}.
$$
Indeed decompose as above into lifts from the kernel. Starting at $(p-h,q-h)$ in the kernel, $\mathcal C\mathcal D^j v=j(N-p-q+2h-j+1)\mathcal D^{j-1}v$. The divided lift of order $h$ multiplies squared norm by the displayed binomial, and the projected divided contraction recovers the starting vector times that binomial.

First take $V=X_i^* B_i$ for $B=Y,Z$. Then $\|V\|_{\rm HS}^2=T_i(X,B)$ by cyclicity and $\mathcal C V=(i+1)X_{i+1}^* B_{i+1}$ by counting common split indices. The squared norms of the projections are therefore
$$
 Q_i(B)=T_i(X,B)-\sum_{j=i+1}^4
 \frac{\binom ji^2}{\binom{N-4-a_B+2j}{j-i}}Q_j(B)\ge0 .
$$
Here $4+a_B\le N$ even at $k=2,m=6$.

Second, for $r=1,2$ use the real Gram matrices of $\Pi R_r(A)$ over positions $A=X,Y,Z$. Since $\mathcal C^{r-i}R_r(A)/(r-i)!=\binom{a_A-i}{r-i}R_i(A)$ by counting, polarization gives
$$
 M_r(A,B)=T_r(A,B)-\sum_{i=0}^{r-1}
 \frac{\binom{a_A-i}{r-i}\binom{a_B-i}{r-i}}{\binom{N-2i}{r-i}} M_i(A,B),
 \quad M_0(A,B)=1 .
$$
Set $h_j=r_j-p_j=j(m-j)/(m-1)$ and form our first two-by-two matrix inequality
$$
 \mathcal M=J M_2 J^t\succeq0,\qquad
 J=\begin{pmatrix} -h_k/h_2&1&0\\-h_{k+2}/h_2&0&1\end{pmatrix}. \tag{4}
$$
The choice makes the compressed directions vanish on paired powers, where the non-scalar parts of $U_A$ are proportional to $h_{j_A}$.

# A two-by-two Gram estimate

For two-forms $g$ consider the conjugate-linear maps
$$
 Wg=\iota_g Z,\qquad B_X g=(\iota_g X)Y/\sqrt F,\qquad
 B_Y g=X(\iota_g Y)/\sqrt F .
$$
Use the real Hilbert–Schmidt product, summing real inner products on an orthonormal basis of two-forms. Norming gives
$$
 \langle Wg,B_A t\rangle=\langle t,U_A g\rangle\quad(A=X,Y),\qquad
 \langle Wg,Wt\rangle=\langle t,U_Z g\rangle .
$$
For example the first product at $A=X$ is $\langle Z,g(\iota_t X)Y\rangle/\sqrt F=\langle X,g(\iota_t X)\rangle$.

The Gram of $B_X,B_Y$ is $G/F$ with
$$
 G=\begin{pmatrix}S_2(Y,X)&x\\x&S_2(X,Y)\end{pmatrix},\qquad
 x=\sum_{i=2}^4(-1)^i\binom i2 T_i(X,Y).
$$
For the cross term split the left factors of $\langle(\iota_{e_I}X)Y,X(\iota_{e_I}Y)\rangle$ into $(K,L),(M,H)$ and the right factors into $(K,M),(L,H)$ with $|M|=i$, $|L|=i-2$, $|K|=4-i$. The swap gives $(-1)^{i(i-2)}$. In the entries of $X$, bringing $L$ past $K$ in $(I,K,L)$ and $M$ past $K$ in $(K,M)$ gives no net sign. Then $(I,L)$ gives an exchanged block of size $i$, and choosing $I$ inside it gives $\binom i2$ with identical sorting signs on both sides.

The inner products with $W$ are $v=(d_X,d_Y)^t$ and its squared norm is $d=d_Z$. Projection off $W$ gives $G/F-vv^t/d\succeq0$. Since $F\ge f$,
$$
 D=\frac{G-(F-f)vv^t/d}{f}\succeq G/F . \tag{5}
$$
The difference is $(F/f-1)(G/F-vv^t/d)$.

For $A=X,Y$ subtract $s_A W$ from $B_A$, where
$$
 s_A=p_{j_A}/p_{k+2},\qquad s=(s_X,s_Y)^t,\qquad P=(I_2\mid -s).
$$
Let $T_2$ also denote the three-by-three matrix of the pair traces. Our second matrix inequality is
$$
 \mathcal G=D-vs^t-sv^t+d ss^t-\frac{P T_2 P^t}{r_{k+2}}\succeq0 . \tag{6}
$$

Indeed the first four terms dominate the Gram of the two differences by (5). In orthonormal coordinates write $Wg=W_0\bar g$, $(B_A-s_A W)g=C_A\bar g$. The norming identities yield
$$
 W_0^* W_0=U_Z^t,\qquad W_0^* C_A=(U_A-s_A U_Z)^t .
$$
Yang's theorem bounds the squared operator norm of $W_0$ by $r_{k+2}$. Apply this bound to $W_0^*$ times a real linear combination of the $C_A$ in Hilbert–Schmidt norm. The resulting lower bound on their Gram is exactly the last matrix subtracted in (6). This does not assume that the reductions commute. The reason for the choice of $s_A$ is that on the paired trial $U_A-s_A U_Z$ vanishes on the orthogonal complement of the common leading line there.

# Polynomial certificate

Take the following twelve scalar rows **in order**:
$$
\begin{array}{c|l}
0,1,2&T_1(A,X)+T_1(A,Y)-T_1(A,Z)\quad(A=X,Y,Z)\\
3&T_4(X,Z)-F\\
4&F-f\\
5,6&Q_1(Y),\ Q_3(Y)\\
7,8&w_1,\ w_3\quad\text{from }(X,Z)\\
9&Q_3(Z)\\
10,11&M_1(X,X),\ M_1(Y,Y).
\end{array} \tag{7}
$$
The first four vanish by norming; for row 3 use $T_4(X,Z)=\|\iota_X Z\|^2$. The others are nonnegative. Follow these rows by $\mathcal M$ and $\mathcal G$ of (4) and (6).

**Identity.** There are 18 integer polynomials $y_i(k,m)$, $0\le i\le17$, of total degree at most 18, with the following properties. Weight the scalar rows by $y_0,\ldots,y_{11}$ and the two matrix rows by
$$
 H_{12}=\begin{pmatrix}y_{12}&y_{13}\\ y_{13}&y_{14}\end{pmatrix},
 \qquad H_{15}=\begin{pmatrix}y_{15}&y_{16}\\ y_{16}&y_{17}\end{pmatrix}.
$$
Use trace pairings, counting each off-diagonal entry twice. The total is identically zero. For $k\ge2,m\ge2k+2$, $y_4,\ldots,y_{11}$ are strictly positive and both matrix multipliers are positive definite.

The following finite instructions verify the identity. The file **fourall.json** gives the 18 polynomials in order, each a list of triples $[a,b,c]$ denoting terms $c k^a m^b$ (1,627 terms altogether).

* Work in 17 formal coordinates: the constant one; $T_1,T_2$ on all six unordered pairs of positions including self-pairs; and $T_3,T_4$ on $(X,Y)$ and $(X,Z)$. Substitute $F=S_0(X,Y)$ everywhere. Use symmetry of the $T_i$, and no further relations. For $w_1,w_3$ solve (3).
* To clear every row entry use the positive denominator
$$
 \begin{aligned}
 D_0={}&m(m-1)(m-2)^2 k(k-1)(k+1)^2(k+2)^3(k+3)(k+4)\\
 &{}\cdot(2k+1)(2k+3)(2k+5)(2m-2k+1)(2m-2k-3)
 \prod_{j=-2}^2(m-k+j).
 \end{aligned}
$$
Check exact division over the rationals. The cleared entries have total degree at most 25. In each coordinate sum the cleared entries times their multipliers. All 17 resulting polynomials of total degree at most 43 have every coefficient zero.
* Set $k=2+u,\ m=6+2u+v$, so $u,v\ge0$. Expand the eight scalar multipliers starting at $y_4$, the four matrix diagonals and the two determinants in $u,v$. Every constant is positive and every coefficient nonnegative. The numbers of nonzero terms are
$$
\begin{array}{c|rrrrrrrr}
 y_4,\ldots,y_{11}&105&125&108&145&135&115&125&92\\
 y_{12},y_{14},y_{15},y_{17}&108&108&117&117\\
 \det H_{12},\det H_{15}&323&425
\end{array}
$$
This proves the stated signs, including $u=0$ and $v=0$.

# Conclusion and the equality case

All contributions to the identity are nonnegative. They must vanish separately. Thus $F=f$ by row 4, and $\mathcal M=\mathcal G=0$ since the two matrix multipliers are positive definite. From rows 10 and 11, $\rho_X,\rho_Y$ are scalar, hence so is $\rho_Z$.

We first show that $Z$ attains the two-particle bound. In (6) take just the first direction. The difference $C_X$ is nonzero: its real inner product with $W_0$ is
$$
 6-s_X d = 6-\frac{2(2k+3)}{k+1}=\frac{2k}{k+1}>0 .
$$
If $\|W_0\|_{\rm op}^2<r_{k+2}$, then $\|W_0^* C_X\|_{\rm HS}^2<r_{k+2}\|C_X\|_{\rm HS}^2$, contradicting $\mathcal G=0$. Thus Yang's theorem forces $Z$ to be paired.

For each position $A$, scalar $\rho_A$ gives
$$
 \Pi U_A=U_A-\frac{d_A}{\binom N2} I .
$$
Indeed $\mathcal C U_A=(a_A-1)\rho_A$, so this subtraction puts the difference in the kernel; $I$ is a lift. Since (4) is the Gram of the two combinations specified by $J$, its vanishing makes $(\Pi U_A)/h_{j_A}$ the same for all three positions. Using $d_A=\binom N2 p_{j_A}+h_{j_A}$ and the paired spectrum of $Z$ now gives
$$
 U_A=p_{j_A}I+h_{j_A}P_{\omega}
$$
where $P_\omega$ is the orthogonal projector on the line of the paired two-form of $Z$. Thus $X,Y$ also attain their Yang values. Their leading lines are simple and coincide, so their paired powers are in a common basis up to phases. This proves the theorem.

# Reproduction and construction

**verifyfourall.py** checks (7), (4), (6) and the polynomial identity and signs by exact rational polynomial arithmetic in SymPy.

The data can also be built from scratch. Form the linear equations in the 18 multipliers by setting the 17 formal coefficients to zero at each of the 190 nodes $u,v\ge0$ integral with $u+v\le18$. Drop the coordinate $T_2(Z,Z)$ and add
$$
 \begin{aligned}
 y_{15}+2y_{16}&=0,\\
 y_{15}&=6k(m-2)(m-1)^2(t-1)(t-3)t^2(2k+3)(2t+1)(k+1)^3(k+2)^3,\qquad t=m-k .
 \end{aligned}
$$
All 190 square systems are nonsingular. Check the omitted equation, then interpolate the solutions using the binomial basis $\binom ui\binom vj$, $i+j\le18$, with coefficients given by forward differences at zero. This is **buildfourall.py**. The full polynomial test does not rely on interpolation at these nodes being sufficient to prove the identity.

**replayfourall.py** gives a separate standard-library reconstruction. Replace the four mixed traces on each of $(X,Y),(X,Z)$ by the corresponding transfer weights with their sum set to one. Use (2) by binomial inversion of the transfer norms. For the Gram cross term, the coefficient at level $j$ is $(-1)^j\binom{2k+2-j}{2-j}\binom{2k}2$ for $j\le2$ and zero otherwise, by substitution in the formula for $x$. Use the alternating projection onto the kernel in bidegree $(p,q)$,
$$
 \sum_{i=0}^{\min(p,q)}
 \frac{(-1)^i\mathcal D^i\mathcal C^i}{(i!)^2\binom{N-p-q+i+1}i}.
$$
Contraction telescopes by the commutator, and nonconstant terms are lifts.

After clearing denominators the coordinate change adds at most four to the total degree by (3). The replay checks all coefficients at the 1,176 integral nodes $u,v\ge0$, $u+v\le47$, sufficient for total degree 47 by triangular binomial interpolation. For the signs it computes all 703 binomial coefficients through total degree 36 for each of the fourteen polynomials. They are nonnegative with positive constants, which suffices on nonnegative integers. The program also rejects altered identities and failed positivity tests. **checkfourall.py** uses exact complex exterior products, including different four-forms when $k=2$, paired inputs, and a nonmaximizing stationary pair.

# Sources

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/c806fa3c38cc31c8f182c580af54cf22fcacc12d): [A] [Four and six-forms in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/c806fa3c38cc31c8f182c580af54cf22fcacc12d/four6.pdf).
