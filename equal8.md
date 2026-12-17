---
title: "Yang pairing for half-degrees (2,4,4) in twenty orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For unit complex forms $X,Y,Z$ of degrees $4,8,8$ on $\mathbb C^{20}$,
$$
 |[XYZ]|^2\le 5.
$$
Use exterior multiplication, the orthonormal increasing determinant convention, inner products linear in the second argument and brackets for the coefficient of a unit volume vector. Equality holds precisely at simultaneous unitary images of $(P_2,P_4,P_4)$ up to independent phases, where
$$
 P_j=\binom{10}j^{-1/2}\sum_{|I|=j}\prod_{i\in I}e_{2i-1}e_{2i}.
$$
Indeed $|[P_2 P_4^2]|=70\sqrt{45}/210=\sqrt5$. As in [Q], signed conjugate complementation in any slot gives the equivalent sharp largest eigenvalues for four of twelve and eight of sixteen fermions, of traces $495$ and $12870$ respectively. The maximizing pure states are $P_6$ and $P_8$ up to phase and basis change.

We use the preceding result for two six-forms [A], in this same dimension. The key estimate below uses **one sum in two different bases**. Its trace expansion does not require any pair of reductions to commute.

# Reductions and transfer

Write $R_j(A)=A_jA_j^*$ where $(A_j)_{I,J}=\langle e_I e_J,A\rangle$ on increasing subsets of sizes $j,\deg A-j$. Let $\rho_A=R_1(A)$ and $L_g$ be multiplication by $g$. Thus $\langle g,R_j(A)g\rangle=\|L_g^*A\|^2$ for $g$ of degree $j$. We use the determinant identity of [S, (1)]
$$
 \|AB\|^2=\sum_{j=0}^{\min(\deg A,\deg B)}
 (-1)^j\operatorname{Tr}\big(R_j(A)R_j(B)\big).
 \tag{1}
$$

Let $\lambda$ be the maximum modulus of $[XYZ]$ and $F=\lambda^2\ge5$. For each fixed $X$, a maximum in the last two slots can be attained with $Y=Z$: polarize $4YZ=(Y+Z)^2-(Y-Z)^2$ and use the parallelogram identity. Fix any diagonal maximizer $(X,Y,Y)$, phased so $[XY^2]=\lambda$. Norm attainment in each slot gives
$$
 [HY^2]=\lambda\langle X,H\rangle,\qquad
 [XWY]=\lambda\langle Y,W\rangle,\qquad
 F=\|XY\|^2=\|Y^2\|^2.
$$
As in [A], inserting a projection onto occupation of one orbital in each slot in turn and summing counts every volume term once. Hence $\rho_X+2\rho_Y=I$.

Put $K=X_2$, $U=KK^*$ and $R=R_2(Y)$. For a unit two-form $g$, define
$$
 x=\langle g,Ug\rangle,\quad y=\langle g,Rg\rangle,\quad
 t=\operatorname{Tr}(\rho_g\rho_X),\quad a=\|gX\|^2=1+x-t
$$
by (1). Two inequalities valid in every such direction are
$$
 t\ge2x/9,\qquad Fy=\|(gX)Y\|^2\le(35/6)a.
 \tag{2}
$$
For the first, put $g=\sum_i r_i e_{2i-1}e_{2i}$ in an adapted basis with $r_i\ge0$ by the two-form decomposition [R]. Each two-subset in the output $L_g^*X$ touches at least one of the ten pairs. Cauchy–Schwarz over at most nine removed pairs gives $x\le9\sum r_i^2 p(i)$ with $p(i)$ their joint occupations in $X$. Each member's occupation is at least $p(i)$, giving the claim. For the second, norm the functional $H\mapsto [X(gH)Y]$ on six-forms. It has norm $\lambda\|L_g^*Y\|$ and also $\|(gX)Y\|$. Apply [A] to degrees six and eight.

# Bounds along the symmetric split

Use an orthonormal Takagi basis $K\bar g=s g$, $s\ge0$, as in [E]. For its vectors $x=s^2$ and $s=\langle g^2,X\rangle$. Since $\sum r_i^2=1$,
$$
 x\le \|g^2\|^2=2(1-\sum_i r_i^4)\le9/5 ,
$$
with equality at $9/5$ only for $X$ a phased $P_2$ in this paired basis. Testing the $X$ functional on $g^2$, pairing complementary ten-forms and applying (1)–(2) gives
$$
 \sqrt5\,s\le\lambda s=|[(gY)^2]|\le\|gY\|^2
 =t/2+y\le t/2+\tfrac76(1+x-t).
 \tag{3}
$$

Set $r=\sqrt5\,s$, so $x=r^2/5$ and $0\le r\le3$. Write $A=1+x$. We have
$$
 2x/9\le t\le T=\tfrac74 A-\tfrac32r,\qquad
 T-2x/9=(r-3)(11r-21)/36 .
$$
Either some $r=3$, forcing $\lambda=\sqrt5$ and $X$ paired, or every $r\le21/11$. In the second branch (2) yields for **every** unit $g$, not just basis vectors,
$$
 a\le1+\tfrac79\|U\|_{\rm op}\le1+\tfrac79\frac{441}{605}
 =H_*=\frac{948}{605}.
 \tag{4}
$$

Continue in this second branch. For Takagi vectors we claim
$$
 tx\le2/15,\qquad txa\le3/16.
 \tag{5}
$$
For the first bound use $xT\le2/15$. For the second, $t(A-t)\le A^2/4$ suffices for $0\le r\le1$ since $x\le1/5$. For $1\le r\le21/11$ we have $T-A/2=(r-5)(r-1)/4\le0$, so use $xt(A-t)\le xT(A-T)\le3/16$. Here is a short rational verification of the polynomial inequalities: for $G=2/15-xT$ use consecutive intervals with endpoints $0,21/22,105/88,63/44,21/11$; for $G=3/16-xT(A-T)$ use $1,21/11$. On each such interval $[l,b]$, direct expansion gives only positive coefficients of
$(1+u)^{\deg G}G((l+bu)/(1+u))$.
This suffices for both closed intervals and is checked in the companion code.

The reciprocal occupation estimate from [M, (8)] here reads
$$
 \sum_{g\ {\rm Takagi}} x/t\le 15 ,
$$
interpreting $0/0$ as zero. Indeed on two-forms let $D$ be the sum of the two one-orbital actions of $\rho_X$. Its diagonal entries in the Takagi basis are $t$, so for $\delta>0$ the sum with denominator $t+\delta$ is bounded by $\operatorname{Tr}(U(D+\delta I)^{-1})$ by Cauchy–Schwarz in each eigenvector of $U$. In an orbital eigenbasis of $\rho_X$ with occupations $n_i$, this trace is
$$
 \sum_{i<j}\frac{p_{ij}}{n_i+n_j+\delta}
 \le\tfrac14\sum_{i:n_i>0}\frac{\sum_{j\ne i}p_{ij}}{n_i}
 \le\tfrac34\cdot20
$$
by the joint occupations $p_{ij}$ and $4/(a+b)\le1/a+1/b$ for positive arguments. Send $\delta$ to zero. Multiplying (5) by $x/t$ and summing gives
$$
 \operatorname{Tr}U^2\le2,\qquad \sum_{g\ {\rm Takagi}} x^2 a\le45/16.
 \tag{6}
$$

# A required overlap

Write $T_j=\operatorname{Tr}(R_j(X)R_j(Y))$, $P=\operatorname{Tr}\rho_X^2$. We have $T_1=2-P/2$. Moreover $T_3\ge T_4$: with orbital removal denoted by $\iota_i$ set $B=L_X^*Y$, $v_i=L_{\iota_i X}^*Y$. The columns of $X_3$ are $-\iota_i X$, so $T_3=\sum_i\|v_i\|^2$, $T_4=\|B\|^2$. We have $\sum_i\iota_i v_i=-4B$ by $\sum_i(\iota_i X)e_i=-4X$. Pair with $B$ and use $\sum_i\|e_i B\|^2=16\|B\|^2$ to get the claim.

Consequently (1) and $F\ge5$ imply $T_2\ge6-P/2$. But (2) gives
$$
 T_2=\sum_{g\ {\rm Takagi}}xy\le\tfrac76\sum_{g\ {\rm Takagi}}xa
 =\tfrac76(6+\operatorname{Tr}U^2-3P)\le\tfrac76(8-3P),
$$
using $\operatorname{Tr}U=6$ and $\operatorname{Tr}(UD)=3P$ by counting three partners for each occupied orbital. Thus
$$
 P\le10/9,\qquad T_2\ge49/9 .
 \tag{7}
$$

# One sum, two bases

For $g$ in any orthonormal basis of two-forms set $h_g=L_g^*Y$, and put
$$
 S=\sum_g\|h_gY\|^2,\qquad p_j=\operatorname{Tr}(R_j(Y)^2).
$$
This sum is basis independent and has a useful exact expansion. In fact
$\sum_g R_j(h_g)=\binom{8-j}2R_j(Y)$ for $0\le j\le6$: the sum is invariant under unitary mixing since $g\mapsto h_g$ is antilinear, and in the determinant basis each complement in the split contributes once per choice of two removed indices, with sorting signs cancelling. Hence by (1) and $p_{8-j}=p_j$ by signed transposition,
$$
 \begin{aligned}
 F&=2-2p_1+2p_2-2p_3+p_4,\\
 S&=28-21p_1+16p_2-13p_3+6p_4\\
  &=6F+16-9p_1+4p_2-p_3 .
 \end{aligned}
 \tag{8}
$$

For $v=p_1-16/5=\|\rho_Y-2I/5\|_{\rm HS}^2$ we have
$$
 p_3\ge\frac{56^2}{1140}+\frac{441}{153}v+
 \frac{36}{16}\left(p_2-\frac{28^2}{190}-\frac{49}{18}v\right).
$$
To verify the factors, use the contraction $C$ and lift $D'$ of [A, before (5)], i.e. $C(B)=\sum_i\iota_i B\iota_i^*$ and $D'=C^*$. Their commutator in degree $j$ is $20-2j$ by anticommutation. Since $C(R_j(Y))=(9-j)R_{j-1}(Y)$ by counting, the orthogonal decompositions with $A_1=\rho_Y-2I/5$ are
$$
 \begin{aligned}
 R_2(Y)&=\tfrac{28}{190}I+\tfrac7{18}D'A_1+A_2,\\
 R_3(Y)&=\tfrac{56}{1140}I+\tfrac{21}{153}(D')^2 A_1/2+
 \tfrac6{16}D'A_2+A_3 ,
 \end{aligned}
$$
where $C(A_i)=0$. Apply $C$ to verify the decompositions and move the lifts across the Hilbert–Schmidt product to verify orthogonality. The squared norms of $D'A_1,(D')^2A_1/2,D'A_2$ are $18v,153v,16\|A_2\|_{\rm HS}^2$. Dropping $\|A_3\|_{\rm HS}^2$ proves the inequality. Substituting in (8) gives
$$
 S\le6F-94/15+(7/4)p_2-(783/136)v .
 \tag{9}
$$

The key comparison is the norming equation on $gh_g$, followed by complementary pairing:
$$
 \lambda y=|[(gX)(h_gY)]|\le\sqrt a\,\|h_gY\|.
 \tag{10}
$$
First sum the squares in an eigenbasis of $R$. By (4) this gives $Fp_2\le H_* S$. Together with (9),
$$
 \frac{S}{F}\le\frac{6F-94/15}{F-7H_*/4}\le\frac{21538}{2049},
$$
since the denominator is positive and the fraction decreases for $F\ge5$. Next use (10) in the Takagi basis of $K$. Multiply by $x$ and sum, applying Cauchy–Schwarz and (6):
$$
 T_2^2\le\left(\sum_{g\ {\rm Takagi}}x^2a\right)\frac{S}{F}
 \le\frac{45}{16}\frac{21538}{2049}
 =\left(\frac{49}9\right)^2-\frac{34729}{442584}.
$$
This contradicts (7). The second branch is excluded.

# Equality and sources

We have $\lambda=\sqrt5$ and $X$ paired for every maximizing diagonal triple. For an arbitrary maximizing triple the polarization in the setup gives the same $X$ in a diagonal maximizer, so we may fix $X=P_2$. By the paired-level decomposition in [A, (2)] (the same factorial calculation with $i=j=4,k=2$), the bilinear form $[P_2YZ]$ has a simple top singular value on the paired line $P_4$: on all other levels the relative singular values are at most $4/6$. Equivalently, group eight-subsets by the number $d$ of whole pairs. The row and column sums of absolute entries are $\binom{2+d}{2}/\sqrt{45}$, since two of $2+d$ unused pairs must be chosen for $P_2$, forcing the other eight-subset, also of type $d$. Only $d=4$ can attain $\sqrt5$. That block up to scale joins disjoint four-subsets of ten with positive signs on incidences. Its square connects four-subsets differing by one exchange because they leave five unused pairs. Hence the square is irreducible and the top singular space is the constant line by Perron–Frobenius. Both $Y$ and $Z$ must be phased copies of $P_4$.

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and our [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Lemma 5.7 and Conjecture 5.6.
* Companion papers in [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431): [E] [norming pairs](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/extension.pdf), [S] [determinant expansion](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/six.pdf), [M] [reciprocal estimate](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/mixed.pdf), [A] [the sharp (3,3,4) bound and contraction method](https://github.com/DelicateNorman/pc-90157/blob/b83539ac60621a0cf5f5fd65fa4b1ace204cb447/twenty.pdf).

This proof concerns the triple $(2,4,4)$; the general conjecture is not asserted.
