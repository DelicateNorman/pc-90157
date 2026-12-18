---
title: "Two leading eigenvalues and sharp balanced Yang pairing in 42 and 48 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Set $k=7$ or $8$, $p=2k$, $m=3k$, $N=2m$. Work on $\mathbb C^N$ with increasing determinants orthonormal, inner product linear in the second argument and ordinary exterior product. Brackets extract the coefficient of unit volume. Write $L_v$ for multiplication by $v$.

**Theorem.** For arbitrary unit complex $p$-forms $A,B,C$,
$$
 |[ABC]|^2\le f=\binom{2k}{k}^2\bigg/\binom{3k}{k}.
$$
Equality holds precisely for copies of
$$
 P_k=\frac{\omega^k}{k!\sqrt{\binom mk}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}
$$
in a common orthonormal basis, up to separate phases. Thus the sharp largest eigenvalues at binomial trace in [Q] are
$$
\begin{array}{c|r|r|r|r}
 k&N&\text{retained / total particles}&\text{trace}&f\\\hline
 7&42&14/28&40116600&163592/1615\\
 8&48&16/32&601080390&1673100/7429
\end{array}
$$
The maximizing states are the normalized powers $\omega^{2k}$ up to basis and phase. Indeed signed conjugate complementation identifies the third slot with the state, and the other two slots test its split matrix. The trial value follows by counting the partitions of the $m$ pairs.

The earlier argument [B] used a quadratic touching the spectral function at two points. Its coefficient test already fails at $k=7$. We instead control the **sum** of the largest two eigenvalues by averaging repeated removals in their span. Two endpoint tests and extra nonnegative quantities from $X\otimes X$ will suffice.

# A hypothetical nonpaired maximizer

For a form $Z$ let $R_i(Z)=Z_iZ_i^*$, with split $(Z_i)_{I,J}=\langle e_I e_J,Z\rangle$ at sizes $i,\deg Z-i$. Put $\rho_Z=R_1(Z)$. Let $F\ge f$ be the maximum squared volume.

We use [B, Diagonal maximum and Equality and all triples], whose reduction does not depend on the size of $k$. Namely, a diagonal maximum exists, and if all diagonal maxima are paired then all maxima are as claimed. To recall why, maximize the sum of squared absolute pairwise overlaps among maximizers. Rephase any nonproportional pair to have real nonnegative inner product and write it as $\alpha U\pm\beta V$ with $U,V$ orthonormal, $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Replacing by two copies of either $U$ or $V$ preserves maximality by the triangle inequality applied to $\alpha^2 U^2-\beta^2 V^2$. With the indicated squared weights the overlap sum increases on average. For the second assertion, restrict the same argument to maxima with a multiple largest singular value upon fixing some slot. This is a closed subset, and fixing the slot opposite a nonproportional pair always has this multiplicity by symmetry. A paired diagonal triple cannot have such multiplicity: with a paired slot the relative singular factors on the other slots are one on the paired line and at most $1/2$ on the other levels, as recalled below.

Suppose therefore that $X$ is a nonpaired diagonal maximizer. Phase $X$ so that $[X^3]=\sqrt F$. Then
$$
 [X^2Y]=\sqrt F\langle X,Y\rangle,\qquad \|X^2\|^2=F,\qquad \rho_X=I/3.
 \tag{1}
$$
The slot functional attains its norm at $X$. Testing on the part of $X$ containing any given orbital counts a third of the volume since the three slots are identical.

Write $u_1\ge u_2\ge\cdots$ for the eigenvalues of $R_2(X)$. The two bounds needed are
$$
 u_1\le H,\qquad u_1+u_2<L,\qquad
\begin{array}{c|cc}
 k&H&L\\\hline
 7&91/20&7\\
 8&261/50&15/2
\end{array}
 \tag{2}
$$
We prove these bounds under (1) and the nonpairing hypothesis. They are not asserted for arbitrary states.

## First eigenvalue

We give the extension of the exclusion in [A]. In any paired basis, decompose a $p$-form into the orthogonal levels
$$
 \frac{\omega^{k-l}z}{(k-l)!\sqrt{\binom{m-2l}{k-l}}},\quad
 \deg z=2l,\quad L_\omega^*z=0,\qquad 0\le l\le k.
$$
The maps are isometries by $[L_\omega^*,L_\omega]=m-\deg$ and recursive splitting off of the lowering kernel. The bilinear volume with $P_k$, divided by $\sqrt f$ in the adapted volume convention, is zero between different levels. On level $l$ it is
$$
 \frac{\binom{k}l}{\binom{2k}l}\,
 C_l(z,w),\qquad C_l(z,w)=[zw\,\omega^{m-2l}/(m-2l)!].
$$
Indeed raising past the top of a primitive string gives zero, and the divided raise to the top is isometric. Substitution gives the factor. The bracket is unitary symmetric: complementation takes the top of the string back into the lowering kernel by adjointness against multiples of $\omega$.

Take a basis attaining the largest absolute paired overlap $x$ of $X$ and rephase for this calculation so the coefficient is $x$. The level-one vector $z$ then has $C_1(z,z)=-\|z\|^2$. In detail, the real part of the bracket has positive and negative real eigenspaces of dimension $\binom N2-1$ each. For a tangent $v$ to the $SU(N)$ orbit of $\omega$, tracelessness gives primitivity and differentiating the constant top power and norm twice gives $\operatorname{Re} C_1(v,v)=\|v\|^2$. The tangent fills the positive space: the stabilizer Lie algebra in the paired splitting has a skew-Hermitian and a complex symmetric $m$-square block, of total real dimension $m^2+m(m+1)$. Differentiating $P_k$ carries these tangents to the first level with a common positive factor. Nearest-point orthogonality puts $z$ in the negative space.

With $\beta=(k-1)/(2(2k-1))$ and $y=\|z\|^2$, (1) in modulus and the decreasing level factors give
$$
 x\le |x^2-y/2|+\beta(1-x^2-y).
$$
For $x^2\ge y/2$ this gives $x\le\beta/(1-\beta)<1/3$ since $x<1$. Otherwise $x\le(1-3x^2)/2$, hence $x\le1/3$ in either case.

Choose paired coordinates for a top unit eigenvector $g=\sum_i r_i e_{2i-1}e_{2i}$ with $r_i\ge0$ [R, Lemma 5.7], and write $s=\sum r_i$. Testing $R_2(X)$ at the equal two-form in this basis and keeping the $g$ term yields
$$
 u_1s^2\le m\left(\frac{2k+1}{3}-1+\frac19\right).
$$
Indeed the squared lowering factors at $\omega/\sqrt m$ are $(k-l)(m-k-l+1)/m$, with the top two differing by one.

In a determinant drawn with the squared coefficient probabilities of $X$, let $W,V$ be the sums of $r_i,r_i^2$ over whole pairs present. Weighted Cauchy–Schwarz in each output of $L_g^* X$ gives
$$
 u_1\le\mathbb E[(s-W)W+V]\le 2s^2/9+1/3 .
$$
On removing pair $i$ the eligible weights sum to at most $s-W+r_i$. For the second inequality use $\mathbb E W\le s/3$, $\mathbb E V\le1/3$ by (1), and concavity. Multiplying the last estimate after subtracting $1/3$ by $u_1$ proves $u_1<H$: the gaps between $H(H-1/3)$ and the resulting bounds are $7/10800$ and $1817/67500$, respectively.

## Occupation of an eigenvector

Suppose $u_1+u_2\ge L$ and take orthonormal eigenvectors $g_1,g_2$ for these eigenvalues. Put $a=1/3$. We claim that for either eigenpair $(g,u)$,
$$
 \rho_g\preceq G(u)I,\qquad G(u)=\frac{u+a}{(9/2)u^2-u+1/2}.
 \tag{3}
$$
Here $u\ge L-H>2$. In paired coordinates of $g$, write $g=rP+v$ at any one pair $P$, with $r\ge0$ and $v$ supported outside it. Set $Z=L_P^*X$, $Y$ the part of $X$ avoiding both orbitals, and $w=L_g^*X$. Then with $z=\|Z\|^2$ we have
$$
 z\le a,\quad \|Y\|^2=1-2a+z\le 2a,\quad \|w\|^2=u.
$$
The eigenvector equation gives $\langle w,Z\rangle=ur$. The part of $w$ avoiding the pair is $rZ+L_v^*Y$, and its part containing both is $P L_v^* Z$. Thus
$$
 (u-z)r= \langle Y,vZ\rangle,\qquad
 u^2r^2\le a(u-\|L_v^*Z\|^2).
$$
The split identity [B, (3)] gives $\|vZ\|^2\le(1-r^2)z+\|L_v^*Z\|^2$ by dropping a nonpositive term. Therefore
$$
 3u^2 r^2\le u-\frac{(u-a)^2 r^2}{2a}+a(1-r^2).
$$
Solving for $r^2$ gives (3), since the eigenvalues of $\rho_g$ are the squared paired weights each counted twice.

The function $G$ is decreasing and convex on $[2,\infty)$ by differentiation. Thus
$$
 E:=\rho_{g_1}+\rho_{g_2}\preceq e I,\qquad e=7/40.
 \tag{4}
$$
Indeed reduce the eigenvalues to sum $L$ staying in $[L-H,H]$, then maximize the convex sum at the endpoints. In both rows $G(H)+G(L-H)<e$.

# Two-direction removal

Here is the new estimate. Keep the two orthonormal directions and (4), but take an arbitrary $d$-form $Y$ for $d=p$ or $p-1$. Let
$$
 A_b=L_{g_b}^*,\quad M=\sum_{b=1}^2 A_b^* A_b,\qquad
 T_r(Y)=\sum_{|I|=r}\|Y_I\|^2,\quad Y_I=A_{i_1}\cdots A_{i_r}Y .
$$
The sum runs over all ordered words on $\{1,2\}$, including the empty word for $T_0$. Put $\Gamma(K)=\sum K_{ij} L_{e_i} L_{e_j}^*$ and let $G_b$ be the skew matrix of $g_b$, with entries $\langle e_i e_j,g_b\rangle$. Thus $\rho_{g_b}=G_bG_b^*$.

The $A_b$ commute. The creation and removal relations give
$$
 [A_b,A_c^*]=\delta_{bc}I-\Gamma(G_c G_b^*).
 \tag{5}
$$
Indeed expand $A_c^*$ as $\frac12\sum (G_c)_{ij}L_{e_i} L_{e_j}$. Moving the two removals across gives the scalar inner product from two contractions, and the four single contractions give the negative one-body term.
For $1\le r\le\lfloor d/2\rfloor$ define
$$
 E_r=\sum_{|I|=r}\langle Y_I,\Gamma(E)Y_I\rangle,\qquad
 D_r=\sum_{|I|=r-1}\sum_{b,c}\langle A_bY_I,\Gamma(G_cG_b^*) A_cY_I\rangle .
$$
Cauchy–Schwarz on the list of $Y_I,MY_I$ at length $r-1$, followed by (5), gives
$$
 T_r^2\le T_{r-1}\sum_{|I|=r-1}\|M Y_I\|^2
       =T_{r-1}(T_r+T_{r+1}-D_r).
 \tag{6}
$$
The term $D_r$ contains crossed indices. We do not assume it is nonnegative.

## Averaging over the span

Let $\xi$ be uniform on the unit sphere of $\mathbb C^2$, $g=\sum_b \xi_b g_b$, $A=L_g^*$. Then
$$
 \mathbb E\|A^{r+1}Y\|^2=\frac{T_{r+1}}{r+2},\qquad
 \mathbb E\langle A^rY,\Gamma(\rho_g) A^rY\rangle
   =\frac{E_r+rD_r}{(r+1)(r+2)} .
 \tag{7}
$$
For $s$ coordinates and $s$ conjugates their product has mean equal to the sum over all matchings of products of index deltas, divided by $(s+1)!$. This follows by independent phases and uniform $|\xi_1|^2$ on $[0,1]$, integrating $x^i(1-x)^{s-i}$. Apply it with $s=r+1$. In the first formula all permutations give the same sum. In the second, $A$ is conjugate linear in the coefficients and $\rho_g=\sum_{b,c}\bar\xi_b\xi_c G_cG_b^*$. Matching these two marked coordinates to each other gives $r!$ copies of $E_r$. Matching them to the two words instead gives $r^2(r-1)!$ copies of $D_r$, since the remaining removals commute.

For any $(d-2r)$-form $Z$ we have
$$
 \|AZ\|^2\le\frac{\ell_r}{2}\langle Z,\Gamma(\rho_g)Z\rangle,\qquad
 \ell_r=m-\lceil d/2\rceil+r+1.
$$
In paired coordinates for $g$, each output determinant touches at least $\lceil d/2\rceil-r-1$ pairs. Apply Cauchy–Schwarz with at most $\ell_r$ eligible pairs. The input cost is at most $\ell_r$ times the squared weights of whole pairs, each counted twice by the one-body expression. For degree below two the left side is zero. Apply this to $A^rY$ and use (7). The result is
$$
 E_r+rD_r\ge\frac{2(r+1)}{\ell_r}T_{r+1}.
$$
Consequently, with $c_{d,r}=1-2(r+1)/(r\ell_r)$, (6) implies
$$
 T_r^2\le T_{r-1}(T_r+c_{d,r}T_{r+1}+E_r/r).
 \tag{8}
$$

## Backward upper bounds and two forward steps

Every $c_{d,r}$ here is positive. Since $E_r\le(d-2r)e T_r$, compute
$$
 B_{d,\lfloor d/2\rfloor+1}=0,\qquad
 B_{d,r}=1+c_{d,r} B_{d,r+1}+(d-2r)e/r .
$$
Then $T_r(Y)\le B_{d,r} T_{r-1}(Y)$ by backward induction in (8). If $T_r=0$ this is automatic.

For $Y=X$ write $T_r=T_r(X)$ and set $b_i=B_{p-1,i}$. Uniformity supplies a second bound. Write $E=\sum_j v_j v_j^*$ using the columns of $G_1,G_2$. One-orbital removal commutes with every $A_b$, so
$$
 E_r=\sum_j T_r(L_{v_j}^*X)\le\frac43\prod_{i=1}^r b_i
 \quad(r=1,2)
$$
by $\sum_j\|L_{v_j}^*X\|^2=\operatorname{Tr}E/3=4/3$.

As $T_1=u_1+u_2\ge L$ and $T_0=1$, (8) first gives $T_2/T_1\ge y>0$, then $T_3/T_2\ge z$, where
$$
 y=\frac{L-1-4 b_1/(3L)}{c_{p,1}},\qquad
 z=\frac{y-1-2 b_1 b_2/(3Ly)}{c_{p,2}}.
$$
The floors after multiplication by $1000$ are
$$
 \begin{array}{c|rrr|rr}
 k&b_1&b_2&B_{p,3}&y&z\\\hline
 7&6695&5027&4653&6299&5817\\
 8&8024&6105&5631&6523&5765
 \end{array}
$$
Thus $z>B_{p,3}$, a contradiction. This proves (2).

# Reduction to two endpoints

Set $q_i=\operatorname{Tr} R_i(X)^2$, $t=\binom p2$, $n=\binom N2$. By (1) and signed transposition,
$$
 q_0=1,\quad q_1=p/3,\quad q_{p-i}=q_i .
$$
For $0\le r\le p$ put
$$
 S_r=\sum_{i=0}^{p-r}(-1)^i\binom{p-i}r q_i
     =\sum_{|I|=r}\|(L_{e_I}^*X)X\|^2,
 \tag{9}
$$
now with $I$ indexing increasing orbital subsets. The split formula for a product gives the alternating sum of trace products of the corresponding reductions [B, (3)]. Summing the $i$-reductions of the removed forms gives $\binom{p-i}r R_i(X)$ by counting the choices of $r$ removed indices in the common complementary list. In particular $S_0=F$ and the sum is unchanged on any orthonormal basis of $r$-forms.

Let $\phi(v)=v^2/(v+a)$. As in [B], for $g$ an eigenvector of $R_2(X)$ with eigenvalue $u$ and $w=L_g^*X$, we have $\sqrt F u=|[(gX)(wX)]|$ by (1) and $\|gX\|^2=u+a$ by the split formula. Therefore
$$
 S_2\ge F\sum_i\phi(u_i),\qquad \sum_i\phi(u_i)\ge J=\frac{t^2}{t+na}.
 \tag{10}
$$
The last bound is Cauchy–Schwarz using $\sum u_i=t$.

Put $h=1/10$, $\alpha=a^2/(h+a)^2$ and
$$
 Q_b(v)=(1-\alpha)v-\alpha h^2/a+\alpha(v-h)^2/(b+a).
$$
Then $\phi(v)-Q_b(v)=\alpha(v-h)^2(b-v)/((b+a)(v+a))$. For $x\in[L/2,H]$ define
$$
 T(x)=(1-\alpha)t-\alpha h^2 n/a+
 \alpha\left(\frac{q_2-2ht+nh^2-(x-h)^2}{L-x+a}
 +\frac{(x-h)^2}{x+a}\right).
$$
If $u_1\le L/2$, use $Q_{L/2}$ throughout, obtaining $\sum\phi(u_i)\ge T(L/2)$. Otherwise use $\phi(x)$ at $x=u_1$ and $Q_{L-x}$ for every other term, since $u_2\le L-x$. This gives $\sum\phi(u_i)\ge T(x)$ as well.

In fact $T(x)\ge\min(T(L/2),T(H))$. To see this put $\eta=1/(L-x+a)$, $\eta_0=1/(L/2+a)$. The subtracted correction inside the parentheses is
$$
 (x-h)^2(\eta-1/(x+a))=(\eta-\eta_0)(L+2a)\frac{(x-h)^2}{x+a}.
$$
The last fraction increases on this interval. Replacing it by its value at $H$ leaves a lower estimate affine in $\eta$ and exact at both ends. Splitting $F=f+(F-f)$ in (10) now gives
$$
 S_2\ge f\min(T(L/2),T(H))+J(F-f).
 \tag{11}
$$

# Four rational identities

Besides $F-f\ge0$ use the two families of nonnegative quantities below.

* $\theta_i$ for $i\le p-1$ is given by
$$
 \theta_i=q_i-\sum_{j<i}\frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j .
$$
This is the squared Hilbert–Schmidt norm of the component of $R_i(X)$ killed by common-index contraction [B, (7)]. Indeed the commutator of contraction with its adjoint is $N-2j$ in degree $j$, and the divided lift of order $i-j$ has squared norm factor $\binom{N-2j}{i-j}$. Contracting $R_i(X)$ back by the divided contraction gives $\binom{p-j}{i-j} R_j(X)$. Orthogonal projection therefore gives the displayed subtraction. These arguments require only $i\le p$ and $N=3p$.

* For even $r=0,2,\ldots,p$ solve in order for $\lambda_r$ by
$$
 S_r=\sum_{j=0,2,\ldots,r}
 \binom{p-j}{p-r}\binom{2p-j-r}{p-r}\lambda_j,
 \qquad Z_j=\binom{2p-2j}{p-j}\lambda_j.
 \tag{12}
$$
Then $Z_j\ge0$ by the two-copy decomposition [D]. To recall the argument, on two copies use $D=\sum_s L_{e_s}\otimes L_{e_s}^*$. Its commutator $D^*D-DD^*$ is the second degree minus the first. Resolve $X\otimes X$ into orthogonal strings starting in $\ker D^*$ at degrees $(j,2p-j)$ and raised to $(p,p)$. The squared component norms are $\lambda_j$. Applying $D^{p-r}/(p-r)!$ multiplies the squared norms by the binomial products in (12), by the commutator. The total squared norm is $S_r$: fixing the remaining indices on the second copy gives the product in (9), up to an overall sign. This first applies with both parities. Inverting (9) gives $q_p=\sum_j(-1)^j\lambda_j$ (equivalently sum $S_r$ with signs $(-1)^r$ since $p$ is even, then use the binomial theorem). As $q_p=1=\sum_j\lambda_j$, odd indices vanish.

For each $k$ use side $0$ for $x=L/2$ and side $1$ for $x=H$. Expand
$$
 fT(x)+J(F-f)-S_2
 \tag{13}
$$
in the following ordered lists:

* for $(k,\text{side})=(8,0)$ use $1,F-f,\theta_9,\theta_{11},\theta_{13},\theta_{15}, Z_4,Z_{10}$;
* otherwise use $1,F-f,\theta_7,\theta_9,\ldots,\theta_{p-1}, Z_4$.

Here are the floors of $1000$ times the coefficients:
$$
\begin{array}{cc|rrrrrrrr}
 k&\text{side}\\\hline
 7&0&35456&5018&183&1667&19362&110825&251\\
 7&1&6584&5958&230&2176&21915&85320&204\\
 8&0&22169&4411&284&2457&33590&178749&355&85\\
 8&1&479&5692&17&331&3758&37621&49711&221
\end{array}
$$
For exact reproduction, all expressions are affine in $(q_2,\ldots,q_k)$. Use the zero vector and the $k-1$ standard basis vectors, completing by $q_0=1$, $q_1=p/3$ and reflection. At each vector take the indicated list as one matrix row, (13) as right-hand entry. Solve by rational elimination. The four matrices are nonsingular. The floors above report signs; use the exact solutions for the identities.

Thus at both endpoints (13) is strictly positive, because even its constant coefficient is positive. This contradicts (11), completing the proof.

The accompanying verifybalanced48.py checks the rational operations. The second implementation replaybalanced48.py uses the two-copy weights as coordinates and an alternating projector for the $\theta_i$. The complex determinant checks in checkbalanced48.py are diagnostics, not a replacement for the estimates.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/30e40ccc647ee7ba3bff5c88a3c40f3181e25af2) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [B] [Balanced results through 36](https://github.com/DelicateNorman/pc-90157/blob/30e40ccc647ee7ba3bff5c88a3c40f3181e25af2/balanced36.pdf); [A] [Balanced eight-forms](https://github.com/DelicateNorman/pc-90157/blob/30e40ccc647ee7ba3bff5c88a3c40f3181e25af2/balanced24.pdf); [D] [Sharp 24-orbital result](https://github.com/DelicateNorman/pc-90157/blob/30e40ccc647ee7ba3bff5c88a3c40f3181e25af2/sharp24.pdf), two-copy formula (3).
