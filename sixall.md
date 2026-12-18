---
title: "Two six-forms and all even cuts of twelve fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Use ordinary exterior products on $\mathbb C^{2m}$, increasing determinants orthonormal and the inner product linear in its second argument. In an orthonormal basis put $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$ and $P_j=\omega^j/(j!\sqrt{\binom mj})$.

**Theorem.** For all integers $m\ge7$ and arbitrary complex unit six-forms $A,B$,
$$
 \|AB\|^2\le f=\frac{20(m-3)(m-4)(m-5)}{m(m-1)(m-2)} . \tag{1}
$$
Only $P_3,P_3$ in a common basis attain equality, up to separate phases.

Consequently (1) is the sharp largest eigenvalue of the six-particle reduction of twelve fermions at trace $\binom{12}6=924$, with only paired equality. This gives every permutation of half-degrees $(3,3,m-6)$ in [Q]. Indeed, maximize the squared absolute pairing with a unit twelve-form, or use the coefficient of top volume with its signed conjugate complement. The paired product is a multiple of $P_6$. With the known two-particle theorem [R], the four-particle result [A] and transposition, this settles **all even cuts of twelve fermions** in every even dimension in [Q]. The general problem for variable degrees remains open here.

We use a ten-term identity below. It requires no external table or assumption on the one-body matrix. In particular the argument for (1) does not use the four-particle bound. We use the Gram method of [A] and a repeated-position identity from [B], restating the steps for this proof.

# A diagonal maximum

Let $N=2m$, $b=N-12$, and write brackets for the coefficient of unit volume. For the maximum $F$ of $|[ABY]|^2$ with all three inputs unit and $Y$ of degree $b$, we have $F\ge f$ by counting for $P_3,P_3,P_{m-6}$. This maximum is the maximum squared norm in (1). At any maximizing triple fix $Y$. Since $4AB=(A+B)^2-(A-B)^2$ and $\|A+B\|^2+\|A-B\|^2=4$, a diagonal maximum $X,X,Y$ exists with this same $Y$. Rephase for positive volume. Norming each slot at this maximum gives
$$
 Y=*(X^2)/\sqrt F,\qquad XY=\sqrt F\,*X,\qquad
 2\rho_X+\rho_Y=I.
$$
Here $*$ is signed conjugate complementation in the determinant basis. For a form $V$ of degree $a$ write $V_i$ for its matrix of coefficients $\langle e_I e_J,V\rangle$ split at degree $i$, $R_i(V)=V_i V_i^*$, $\rho_V=R_1(V)$. The last identity follows by applying the occupation projection of any orbital as a derivation to the product in the bracket and using norming. In particular $T=\|XY\|^2=F$.

Let $L_g$ be multiplication by $g$ and $\iota_g=L_g^*$. Put
$$
 a_i=\operatorname{Tr}R_i(X)^2,\qquad t_i=\operatorname{Tr}R_i(X)R_i(Y)\qquad (0\le i\le6).
$$
Set only $t_i$ to zero when $i>b$; $a_i$ always uses the six-form. Set $x=a_1$, $y=a_2$, $z=a_3$. Then $a_0=t_0=1$ and $a_i=a_{6-i}$ by signed transposition. Write
$$
 S_r(U,V)=\sum_{|I|=r}\|U(\iota_{e_I} V)\|^2
 =\sum_i(-1)^i\binom{\deg V-i}r\operatorname{Tr} R_i(U)R_i(V).
$$
Sum over common degrees only. Indeed in the squared wedge norm the Laplace expansion exchanging $i$ indices from each side contributes the two split matrices and their adjoints with sign $(-1)^{i^2}$. After $r$ removals count the $\binom{\deg V-i}r$ choices among the remaining indices of $V$ [A, (2)]. In particular
$$
 F=2-2x+2y-z,\qquad T=\sum_{i=0}^6(-1)^i t_i.
$$

The one-body identity gives $2x+t_1=6$. A second useful relation is
$$
 t_5=2t_6 . \tag{2}
$$
In fact $F t_6=F\|\iota_X Y\|^2=\|X^3\|^2$ by complementation. Summing over columns of the split of $X$ with five indices on the left gives
$$
 F t_5=F\sum_s\|\iota_{\iota_{e_s}X}Y\|^2
 =\sum_s\|(\iota_{e_s}X)X^2\|^2
 =\tfrac19\sum_s\|\iota_{e_s}(X^3)\|^2=2\|X^3\|^2 .
$$
The derivative has three equal terms and the last sum counts 18 orbitals per determinant. No division by the norm of the cube is needed. At $m=7,8$ the cube and both sides of (2) vanish.

# Nonnegative rows

First,
$$
 E=S_1(X,Y)-\frac{b^2}{b+6}T\ge0 . \tag{3}
$$
Indeed $\sum_s e_s X(\iota_{e_s}Y)=bXY$. On families of $(b+5)$-forms the map $(V_s)\mapsto\sum_s e_s V_s$ has squared norm $b+6$, since its adjoint is the family of single removals. Apply this to $V_s=X(\iota_{e_s}Y)$.

For two more kinds of rows use the contraction and lift on maps from exterior degree $q$ to degree $p$:
$$
 \mathcal C V=\sum_s\iota_{e_s} V L_{e_s},\qquad
 \mathcal D V=\sum_s L_{e_s} V \iota_{e_s}.
$$
They are adjoints with commutator $[\mathcal C,\mathcal D]=N-p-q$ by anticommutation. When $p+q\le N$, orthogonal projection onto $\ker\mathcal C$ is
$$
 \Pi=\sum_{j=0}^{\min(p,q)}
 \frac{(-1)^j\mathcal D^j\mathcal C^j}{(j!)^2\binom{N-p-q+j+1}j}.
$$
Applying $\mathcal C$ telescopes by the commutator; all terms except the identity are lifts, orthogonal to the kernel. Thus the following squared Hilbert–Schmidt norms are nonnegative, for $i=1,3$:
$$
 \begin{aligned}
 Q_i&=\|\Pi(X_i^*Y_i)\|_{\rm HS}^2
     =\sum_{j=i}^6\frac{(-1)^{j-i}\binom ji^2}{\binom{7+i+j}{j-i}}t_j,\\
 M_i&=\|\Pi R_i(X)\|_{\rm HS}^2
     =\sum_{j=0}^i\frac{(-1)^j\binom{6-i+j}j^2}{\binom{N-2i+j+1}j}a_{i-j}.
 \end{aligned} \tag{4}
$$
For $Q_i$ the map before projection has squared norm $t_i$ by cyclicity. Counting common indices gives $\mathcal C(X_i^*Y_i)=(i+1)X_{i+1}^*Y_{i+1}$ and $\mathcal C R_i(X)=(7-i)R_{i-1}(X)$. Use $N-6-b=6$ in the first formula. When $i>b$, define $Q_i=0$; the sum gives the same result. In particular
$$
 M_1=x-18/m,\qquad
 M_3=z-\frac{16y}{N-4}+\frac{100x}{\binom{N-3}2}-\frac{400}{\binom{N-2}3}.
$$

## One Gram inequality

Use $U=R_2(X)$ and $D=R_2(*X)$. Put
$$
 r=\frac{4(m-3)}m,\qquad d=\binom{N-6}2,\qquad
 s=\frac6{(m-3)(m-4)},\qquad
 L=S_2(Y,X)=\sum_{i=0}^4(-1)^i\binom{6-i}2 t_i .
$$
Yang's two-particle theorem [R, Theorem 5.5] at trace $d$ gives $D\preceq r I$, with the top value forcing $*X$ to be paired up to phase.

Define conjugate-linear maps on two-forms by
$$
 Wg=\iota_g(*X),\qquad Bg=(\iota_g X)Y/\sqrt F.
$$
Since $XY=\sqrt F *X$, we have
$\langle Wg,Bh\rangle=\langle *X,g(\iota_h X)Y\rangle/\sqrt F
=\langle X,g(\iota_h X)\rangle=\langle h,U g\rangle$.
In coordinates $Wg=W_0\bar g,\ Bg=B_0\bar g$, this means $W_0^* B_0=U^t$ and similarly $W_0^* W_0=D^t$. The squared Hilbert–Schmidt norms of $W_0,B_0$ are $d,L/F$, with inner product 15. Hence $L/F\ge225/d$. Using $F\ge f$,
$$
 \frac{L-225(F-f)/d}{f}\ge L/F .
$$
Indeed the difference is $(F/f-1)(L/F-225/d)$. Apply $W_0^*$ of squared norm at most $r$ to $B_0-sW_0$ to get
$$
 G=\frac{L-225(F-f)/d}{f}-30s+d s^2
 -\frac{y-2s\,\operatorname{Tr}(UD)+s^2\operatorname{Tr}D^2}{r}\ge0 . \tag{5}
$$
Equality implies $D$ has top value $r$, since $\langle W_0,B_0-sW_0\rangle_{\rm HS}=15-sd=3(m-6)/(m-4)>0$.

For completeness let $\Gamma(H)$ sum the actions of a one-body matrix $H$ on the two factors. Then
$$
 D=I-\Gamma(\rho_X)+U,\quad
 \operatorname{Tr}(UD)=15-5x+y,\quad
 \operatorname{Tr}D^2=\binom N2-12(N-1)+66+(N-12)x+y .
$$
Indeed $\langle g,Dg\rangle=\|gX\|^2$ by complementation. In this split expansion the one-body term is $-\operatorname{Tr}(\rho_g\rho_X)=-\langle g,\Gamma(\rho_X)g\rangle$. Also $\operatorname{Tr}(U\Gamma(\rho_X))=5x$ by contracting one index. Diagonalizing $\rho_X$ gives $\operatorname{Tr}\Gamma(\rho_X)=6(N-1)$ and $\operatorname{Tr}\Gamma(\rho_X)^2=(N-2)x+36$. Expanding gives the stated traces without assuming commutation.

# The scalar identity

Define
$$
 \begin{aligned}
 A(m)&=22m^4-215m^3+791m^2-1396m+1068,\\
 B(m)&=8m^4-77m^3+285m^2-515m+390.
 \end{aligned}
$$
The following ten terms sum to zero:
$$
\begin{aligned}
 0={}&-30(2x+t_1-6)+\frac{9(m+2)}{m-3}(T-F)+\frac9{13}(t_5-2t_6)\\
 &+\frac{A(m)}{(m-4)(2m-7)(m-3)^2}(F-f)
 +\frac52 E+\frac{119}2 Q_1+\frac{504}{55}Q_3\\
 &+\frac{16 B(m)}{(m-2)(2m-3)(m-3)^2}M_1
 +\frac{2(m-6)(m-5)(m-1)}{(m-4)(m-3)^2}M_3\\
 &+\frac{16(m-5)(m-4)(m-3)}{m(m-2)(m-1)}G .
\end{aligned}\tag{6}
$$

To verify (6), substitute (3)–(5), the traces above, $F=2-2x+2y-z$ and $T=\sum_i(-1)^it_i$. In (3) use $S_1(X,Y)=\sum_i(-1)^i(b-i)t_i$ with all seven terms, since $t_i=0$ past $b$. On multiplying by
$$
 m(m-1)(m-2)(m-3)^2(m-4)(2m-7)(2m-3),
$$
the coefficients of $1,x,y,z,t_1,\ldots,t_6$ are polynomials of degree at most eight; each is zero by expansion. No relation among these formal coordinates is needed. For a sign check, at $m=u+7$ the two quartics become
$$
 \begin{aligned}
 A&=22u^4+401u^3+2744u^2+8257u+9132,\\
 B&=8u^4+147u^3+1020u^2+3132u+3547 .
 \end{aligned}
$$
Thus all multipliers after the first three are strictly positive. Those first three terms vanish at our maximum. Since all remaining rows are nonnegative, each is zero. In particular $F=f$ and $G=0$. Equality in (5) now forces $*X$ and hence $X$ to be paired. Consequently $Y=*(X^2)/\sqrt F$ is a paired power in the same basis.

# Back to the original pair

We have proved that the fixed $Y$ of any maximizing triple is paired. In that basis take the matrix of the bilinear volume pairing $[ABY]$ on six-forms. Group the row and column determinants by the number $j$ of whole pairs, $0\le j\le3$. Each row contains $6-2j$ singletons in different pairs. A nonzero entry requires the column to have the opposite members of all those singles, and its $j$ whole pairs must avoid the row. Thus there is no coupling between different $j$. Within block $j$, each row and column has $\binom{m-6+j}j$ nonzero entries of common modulus $\binom m6^{-1/2}$. The operator norm is at most the entry count times that modulus by Cauchy–Schwarz and summation. The bound is strictly largest at $j=3$ since $m>6$. There the row sum in modulus is
$$
 \binom{m-3}3\bigg/\sqrt{\binom m6}=\sqrt f,
$$
and all signs agree because whole pairs commute. Equality in the row estimates requires the entries of the maximizing column vector on every row neighborhood to coincide. Any two three-subsets differing in one pair have a common disjoint three-subset, as $m\ge7$. Such one-pair exchanges connect all three-subsets. Therefore the maximizing column is constant on whole-pair triples, up to phase, and so is the maximizing row. This proves (1) and the full equality claim without assuming the two original inputs proportional.

# Checks and sources

**verifysixall.py** checks (6) by rational polynomial arithmetic in SymPy, using the equivalent projection recursions from [A]. **replaysixall.py** uses standard-library fractions to recover the ten coefficients by linear elimination at 28 dimensions, in the alternative coordinates $S_i(Y,X)$; it rejects 280 perturbed coefficients. **checksixall.py** tests the cube, complementary traces and Gram estimate on exact complex examples, including $m=7,8$ and the equal-degree boundary. These are checks of the displayed proof; no coefficient data file is required.

* [Q] [Physics Commons PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.
* Zhang and Cui, [prior materials for #2431](https://github.com/DelicateNorman/pc-90157/tree/8681c769634e0a40f7d88b13aff3bdd7def9393f): [A] [The four-particle reduction in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/8681c769634e0a40f7d88b13aff3bdd7def9393f/fourall.pdf); [B] [Repeated-position identity in 44 and 46 orbitals](https://github.com/DelicateNorman/pc-90157/blob/8681c769634e0a40f7d88b13aff3bdd7def9393f/cross46.pdf).
