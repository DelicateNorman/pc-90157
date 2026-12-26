---
title: "A weighted orbital inequality and sharp Yang pairing at (9,11,13) in 66 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use complex exterior powers with the increasing determinants orthonormal and inner product linear in the second slot. For a unit $p$-form $Z$ put
$$
 Z[r]_{I,J}=\langle e_I e_J,Z\rangle,\qquad R_r(Z)=Z[r]Z[r]^*,
 \qquad |I|=r,\quad |J|=p-r .
$$
Here products are exterior products. The trace is $\binom pr$.

**Theorem.** In 66 orbitals, let $(r,p-r)$ be either order of $(18,22),(18,26)$ or $(22,26)$. Over all complex unit $p$-forms the maximum of $\lambda_{\max}(R_r(Z))$ equals
$$
                 f=5842424/2697.
$$
The maximizers are the unit normalizations of $\omega^{p/2}$ up to phase, where $\omega=\sum_{a=1}^{33} e_{2a-1} e_{2a}$ in an orthonormal basis.

This gives the exact value in row 16 of [P], improving the previous upper factor $201/200$. With [P,S] this covers 89 of the 91 sorted triples and 487 of the 496 ordered choices of particle and retained particle counts in this dimension. The triples $(9,10,14)$ and $(10,10,13)$ remain outside the sharp result. This is a partial result for [Q,R].

Our new estimate concerns the collective one-body matrices of eigenmodes of a mean two-body reduction. It is useful even if many modes are above $1/3$. We give it first in general dimension.

# Weighted orbital estimate

Consider a finite ensemble of unit forms, possibly of different degrees, on the same orbital space. Denote ensemble averages by bars and suppose $\overline{R_1(Z)}=I/3$. Take orthonormal eigenmodes $g_i$ of $B=\overline{R_2(Z)}$ at eigenvalues $y_i$. Put $G_i=g_i[1]$, $E_i=G_iG_i^*$ and $t_{ij}=\operatorname{Tr}(E_i E_j)$. Each $E_i$ is positive semidefinite of trace two.

**Lemma.** For any nonnegative $b_i$ supported on $y_i>1/3$,
$$
 \left\|\sum_i b_i E_i\right\|_{\rm HS}^2
 \le \frac49\sum_{i:y_i>1/3}\frac{b_i^2}{y_i-1/3}. \tag{1}
$$

*Proof.* We retain matrix-valued cross terms in the particle and hole comparison of [D,A]. Let $L_g$ be adjoint to multiplication by $g$, $\Gamma$ the summed one-body action and $*$ signed conjugate complementation. Take real weights $w_i\ge0$ and put
$$
 E=\sum_i w_i E_i,\qquad P=\sum_i w_i y_i E_i .
$$
Use the two lists, with rows indexed by orbitals $a$,
$$
 X_a=L_{e_a} Z,\qquad M_a=\sum_i w_i (L_{e_a}g_i)(L_{g_i}Z).
$$
Use $X',M'$ for $*Z$. Rows are coefficient vectors, using zero rows for impossible removals. Form products before averaging. The mixed list computation of [A, An orbital estimate for the rest of the spectrum] gives
$$
 \overline{XX^*}=I/3,\quad \overline{X'X'^*}=2I/3,\quad
 \overline{MX^*}=P,\quad \overline{M'X'^*}=P+E/3.
$$
Indeed the summand of $MX^*$ is $w_iG_i(R_2(Z)g_i)[1]^*$. The hole reduction averages to $B+I/3$ by $R_2(*Z)=I+R_2(Z)-\Gamma(R_1(Z))$ on two-forms.

The corresponding norm identity is
$$
 \tfrac12\overline{\|M\|^2+\|M'\|^2}
 =\sum_i w_i^2(y_i+1/9)+\operatorname{Tr}(PE+E^2/6)-\mathcal R ,
$$
where the norms are Hilbert--Schmidt and
$$
 \mathcal R=\tfrac12\sum_{ij}w_iw_j
 \overline{\|\Gamma(G_jG_i^*) Z-(2/3)\delta_{ij} Z\|^2}\ge0 .
$$
To see the weighting explicitly, expand each list norm by anticommutation as in [D, proof of (1)]. Half their sum after averaging starts with $\sum_i w_i^2(2y_i+1/3)$ and subtracts $\frac12\sum_{ij}w_iw_j\overline{C_{ji}+C'_{ij}}$ in the notation of [D]. In the commutator expansion [D, (2)] the two normally ordered pair terms are linear in the reduction. Average them before using $Bg_i=y_i g_i$, as in [A]. With $A_{ij}=G_jG_i^*$ the result is
$$
 \overline{C_{ji}+C'_{ij}}
 =2\delta_{ij}y_i+\overline{\|\Gamma(A_{ij})Z\|^2}
 -(1/3+y_i+y_j)t_{ij}.
$$
Here the one-body trace terms in [D, (2)] give $2t_{ij}/3$ since $G_i^*G_i=E_i^t$, and the average expectation of $\Gamma(A_{ij})$ is $2\delta_{ij}/3$. Substitution gives the norm identity.

Now subtract the nonnegative half sum of the mean squared errors of $M-3PX$ and $M'-(3/2)(P+E/3)X'$. The norm expression on the left becomes
$\frac32\operatorname{Tr}P^2+\frac34\operatorname{Tr}(P+E/3)^2$. Thus
$$
 \sum_{ij} w_iw_j t_{ij} D(y_i,y_j)\le \sum_i w_i^2(y_i+1/9),
 \qquad
 D(u,v)=\tfrac94uv-\tfrac14(u+v)-\tfrac1{12}. \tag{2}
$$
Write $d(u)=D(u,u)=\frac94(u-1/3)(u+1/9)$. For $u,v>1/3$, $D(u,v)>0$ and
$D(u,v)^2-d(u)d(v)=(u-v)^2/4$. Use $w_i=b_i/\sqrt{d(y_i)}$ on that support and zero elsewhere. Since $t_{ij}\ge0$, (2) gives (1). $\square$

# Application to a projected fourth moment

For a positive integer triple $j$ of sum 33 let $F_j$ be the maximum squared absolute volume coefficient of a product of three complex unit forms of degrees $p_i=2j_i$, and put
$$
 f(j)=\frac{\prod_i(33-j_i)!}{33!\prod_i j_i!}.
$$
Take $j=(9,11,13)$ and $F=F_j$. By [P], $f(j)=f\le F<201f/200$. Norming both sides of the split gives the same maximum for all the reductions in the theorem. Every maximizing state extends by complementation to a maximizing triple [P, Volume and order of proof]. Paired powers in the same frame attain $f$ by counting.

Suppose there is a maximizing triple $(X_0,X_1,X_2)$ which is not paired in one basis up to phases. This includes a possible tie. Norming gives $\sum_i R_1(X_i)=I$ [P], so we may apply the lemma to the equal mixture. Use $B_i=R_2(X_i)$ and $B=\sum_i B_i/3$. The row 16 spectral comparison of [P] gives, for $t=\max y_i$,
$$
 H=751/99-.601<6.985,\qquad t<H,\qquad
 \sum_i(y_i-x)_+\le H-x,\qquad x=1.10.
$$
It also bounds $E_i\preceq G(y_i)I$ for $y_i\ge1/3$, where
$$
 G(u)=\frac{1/3+.92u}{1/2-u+4.26u^2}.
$$
These comparisons hold at the paired lower endpoint. The overlap and prefix comparisons of this row use the paired denominator $f$. Their moves have either the same sorted triple or a previously sharp destination, since row 13 was excluded. We use none of the conditional moment caps proved assuming $F\ge201f/200$.

Use $h=.11$, $K=7$, $v_i=(y_i-h)^2$, $V=\sum_i v_i$ and $R=\sum_i (K-y_i)v_i$. In [P, Removing the scalar part of the crossing] the squared norm after projection is
$$
 J=\left\|\sum_i v_i E_i\right\|_{\rm HS}^2-\tfrac2{33}\sum_i v_i^2 .
$$
We claim
$$
                   R\le80\quad\Longrightarrow\quad J\le14+1.8R. \tag{3}
$$
All decimals are exact.

For any $u\ge0$ and subset of modes with $y_i\le u$, put $v=\sum v_i$ over that subset. Then
$$
 \left\|\sum v_i E_i\right\|_{\rm HS}^2
 \le (2L+4u/9)v,\qquad L=65h^2+(25/3)(1/3-2h). \tag{4}
$$
Indeed set $b_i=y_i(y_i-1/3)_+$ on the subset. By (1) the squared norm for weights $b_i$ is at most $(4u/9)\sum b_i$. For the remaining weights
$$
 0\le v_i-b_i\le h^2+(1/3-2h)y_i .
$$
The sum with these weights is positive semidefinite and bounded by $LI$, since over a complete eigenbasis
$\sum E_i=65I$ and $\sum y_i E_i=\sum_{a=0}^2(p_a-1)R_1(X_a)/3\preceq(25/3)I$. Its squared norm is therefore at most $2L\sum(v_i-b_i)$. The triangle inequality and two-term Cauchy prove (4).

If $t\le4$ then $R\ge3V$ and $2L+16/9<5.4$, proving (3). If $4\le t<H$, separate the largest mode. Put $w=(t-h)^2,\ \rho=(7-t)w$. Every other eigenvalue is at most $H+x-t\le8.1-t$, so $V-w\le(R-\rho)/(t-1.1)$. The first mode has squared contribution at most $2G(t)w^2$ and its two cross terms total at most $4G(t)w(V-w)$. Apply (4) to the other modes and subtract only the first fourth power. Thus
$$
 J\le A+B_*(R-\rho),\quad
 A=2(G(t)-1/33)w^2,\qquad
 B_*=\frac{4G(t)w+2L+4(8.1-t)/9}{t-1.1}.
$$
For $4\le t\le6.985$ we have
$$
 A<14+1.8\rho,\qquad A+B_*(80-\rho)<158 .
$$
For a rational check multiply the first right-minus-left gap by $D_0=150-300t+1278t^2$ and the second by $D_0(t-1.1)$, both positive. The degree-seven Bernstein coefficients of the resulting polynomials on this interval are all positive. The replay interpolates at the eight equally spaced nodes including the endpoints, then expands each monomial $z^j$ on the unit parameter interval using coefficients $\binom ij/\binom7j$. The direct check uses 2985 rational intervals of length .001 and monotonicity of $G$. The two inequalities give (3) by affinity on $\rho\le R\le80$.

# Exact comparison

Use [P, Exact certificates] with the changes in [S, Extra comparisons], applied now at $(9,11,13)$. In particular use $f_0=f$ in all removal bounds. For all ordered moves $j'=j+q(e_c-e_a)$ of $q=1,2,3$ pairs use
$$
 R_{2q}(X_a)\preceq \frac{g(j')f(j')}{f}R_{2q}(*X_c),
$$
where $g=203/200$ on permutations of $(9,10,14)$, $103/100$ on permutations of $(10,10,13)$, and one elsewhere. Indeed the coefficient by norming is $F_{j'}/F$, exactly one on permutations of $j$. Otherwise apply $F\ge f$ and the upper bounds in [P,S], including sharpness at $(10,11,12)$ from [S].

Just after the moves of two and three pairs insert $201f/200-F$, then the three rows $f(u_i)-\|X_i^2\|^2$ in slot order, where $u_i=(j_i,j_i,33-2j_i)$. These rows are nonnegative by the old upper bound and the sharp triples $(9,9,15),(11,11,11),(7,13,13)$ of [P]. Keep the modified factors in the one-pair sandwiches. The multiplication bounds through removal order six are unchanged.

The two stages use these caps on $\operatorname{Tr}B_i^2,V,R$ and contraction bounds $m_i$ of [P].
$$
\begin{array}{c|rrr|rr|rrr}
 & b_0^*&b_1^*&b_2^*&V_*&R_*&m_0&m_1&m_2\\\hline
 A&76&115&147&75&165&301&495&721\\
 B&63&93&128&61&80&274&446&673
\end{array}
$$
The other parameters are in **wtables66.py** in the units of [P]. In A use [P, (8)] unchanged, with $S=895$, $s_V=4.230$, $s_R=2.858$. In B use $\Psi=14+1.8R$ by (3) directly in [P, (8)], with no further subtraction. The B entry $[14,0,1800]$ stores the intercept followed by 1000 times each slope. No scalar table is needed there.

Read the eleven records in **wmean66.json.gz** in the encoding of [P]. The first five exclude reaching each of the five A caps separately. The next five use the A common test and separately exclude reaching each B cap. The last uses the B common test alone among the extra stage tests. The first five and last have 943 prices and 447 positive pivots each, the middle five have 944 and 448. Each has 127 cancellations, including the constant. The coefficient of the positive constant row is strictly positive. All remaining terms after the equations are nonnegative in the case tested, so cancellation gives a contradiction. The final contradiction excludes a nonpaired maximizer, proving the theorem.

Use Python 3.10 or later with assertions enabled. Run **verifywmean66.py** and **replaywmean66.py** for the trace and transfer calculations, **checkwmean66.py** for paired examples and altered certificates, and **checkorbital66.py** with NumPy for independent complex tests. The first two also check the inherited spectral data. For the prior upper bounds see the reproduction instructions in [P,S].

# References

[Q] Physics Commons PC-90157, issue 1816.

[R] R. Reuvers, *An algorithm to explore entanglement in small systems*, arXiv:1711.07943v3, Conjecture 5.6 and Lemma 5.7.

[D] X. Zhang and Z. Cui, *A joint particle and hole bound and Yang pairing at half filling*, **dual64.pdf**, joint orbital inequality.

[A] X. Zhang and Z. Cui, *Yang pairing for the 14/20, 14/22 and 20/22 splits in 56 orbitals*, **mean56.pdf**, submission 8477.

[P] X. Zhang and Z. Cui, *Yang pairing in 66 orbitals with four remaining triples and a uniform 3 percent bound*, **all66.pdf**, submission 8917.

[S] X. Zhang and Z. Cui, *Sharp Yang pairing at half-degrees (10,11,12) in 66 orbitals*, **sharp66.pdf**, submission 8951.
