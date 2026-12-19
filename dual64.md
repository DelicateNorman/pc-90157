---
title: "A joint particle and hole bound and Yang pairing at half filling"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication, increasing determinants orthonormal, with inner product linear in the second slot. Write $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=j,\ |J|=\deg Z-j$ and $R_j(Z)=Z[j]Z[j]^*$. We use the trace $\binom{\deg Z}j$ for unit Z [Q].

**Theorem.** On $\mathbb C^{64}$ every complex unit 32-form Z satisfies
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{23}7\bigg/\binom{32}7=\frac{4494545}{5394}.
$$
Equality holds precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. There is no pairing hypothesis on competitors.

This fills the half-filled case for the 14/18 split. With [N,H] the remaining gaps in this series at 32 particles are 14/18 at 66 and 68 orbitals and 16/16 at even dimensions 56–88. The general conjecture remains open.

We first prove a dimension-independent inequality for several eigenvalues of the two-body reduction. It combines orbital tests on a state and its Hodge dual. The mixed terms with one creation, a one-body observable and one removal cancel. We will use just two eigenvalues, with unequal weights. We also give a phase estimate using the symmetry of the middle slice. As in [H], earlier parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) cited below are part of the proof.

# A joint orbital inequality

For this section alone take any unit $2n$-form Z in $2m$ orbitals, $1\le n<m$. Use adjoint exterior multiplication $L_g$ (antilinear in g) and write $\Gamma(A)$ for the **sum** of the one-body action on the occupied orbitals. Take any orthonormal list $g_i$ of eigenmodes of $D=R_2(Z)$ with eigenvalues $y_i$. Put
$$
 G_i=g_i[1],\qquad E_i=G_iG_i^*,\qquad A_{ij}=G_jG_i^*,
 \qquad t_{ij}=\operatorname{Tr}(E_i E_j).
$$
Thus $G_i$ is skew, $\operatorname{Tr}E_i=2$. Write $\rho=R_1(Z)$, $z_i=\operatorname{Tr}(\rho E_i)$. For nonnegative real weights $w_i$ put
$$
 S_w=\sum_i w_i,\quad T=\sum_i w_i y_i,\quad E=\sum_i w_i E_i,
 \quad F_0=\sum_j w_j G_j E^t G_j^*,\quad Z_0=\operatorname{Tr}(\rho E).
$$

**Lemma.** In this notation,
$$
 \begin{aligned}
 \frac{T^2}n+\frac{(T+S_w-Z_0)^2}{m-n}
 &\le\sum_i w_i^2\big[y_i+(z_i-z_i^2)/2\big]\\
 &\quad+\tfrac12\sum_{ij}w_i w_j(y_i+y_j+1)t_{ij}
 -\tfrac12\operatorname{Tr}[\rho(E^2+F_0)] .
 \end{aligned}\tag{1}
$$

*Proof.* Write $a_p=L_{e_p}$ and $g_{ip}=a_p g_i$. First test the list $(a_p Z)_p$ against $(\sum_i w_i\, g_{ip}\wedge L_{g_i}Z)_p$. Their inner product divided by two is T, since $\sum_p L_{g_{ip}}a_p=2L_{g_i}$; the squared norm of the first list divided by two is n. Anticommutation in the second list gives
$$
 T^2/n\le \sum_i w_i^2 y_i-\tfrac12\sum_{ij}w_i w_j C_{ij},\qquad
 C_{ij}=\langle L_{g_i} Z,\Gamma(A_{ij}) L_{g_j}Z\rangle .
$$
Indeed $\sum_p g_{jp}g_{ip}^*=G_jG_i^*$ when the contractions are viewed as column vectors, and $\sum_p\langle g_{ip},g_{jp}\rangle=2\delta_{ij}$.

Now apply the same test to the antilinear Hodge dual of Z in a fixed orthonormal basis. No eigenmode equation is needed for the test: replace the $y_i$ there by the squared norms of the removals. These are now $\|g_i Z\|^2=y_i+1-z_i$, by the pair commutator. In the summed expression the mixed term becomes
$$
 C'_{ij}=\langle g_i Z,(2\delta_{ij}I-\Gamma(A_{ij}^*))g_j Z\rangle.
$$
Indeed Hodge duality interchanges a pair removal with exterior multiplication, up to a common sign, and intertwines $\Gamma(A)$ with $\overline{\operatorname{Tr} A}\,I-\Gamma(A^*)$, as seen on matrix units by taking complementary determinants. It conjugates the inner product, so the individual dual entry is $C'_{ji}$; swapping indices leaves the weighted sum unchanged. The left hand side for this test is $(T+S_w-Z_0)^2/(m-n)$.

For $A=A_{ij}$, the derivation rule and $[L_{g_i},L_{g_j}^*]=\delta_{ij}I-\Gamma(A)$ give
$$
 \begin{aligned}
 L_{g_i}\Gamma(A^*)L_{g_j}^*
 &=L_{g_j}^*\Gamma(A^*)L_{g_i}
 +L_{\Gamma(A^*)g_j}^*L_{g_i}\\
 &\quad+\Gamma(A^*)(\delta_{ij}I-\Gamma(A))
 + L_{\Gamma(A)g_i} L_{g_j}^* .
 \end{aligned}
$$
Here the commutator follows by moving the two annihilators past the two creators, and holds by sesquilinearity from the matrix units. The skew matrix of $\Gamma(A)g_i$ is
$A G_i+G_i A^t=G_jG_i^*G_i+E_i G_j$, so $\langle g_j,\Gamma(A)g_i\rangle=t_{ij}$ by the half trace product. Taking the expectation and commuting the last pair again gives
$$
 \begin{aligned}
 C_{ji}+C'_{ij}
 &=\delta_{ij}(2(y_i+1-z_i)-z_i)+\|\Gamma(A)Z\|^2\\
 &\quad -(1+y_i+y_j)t_{ij}
 +\operatorname{Tr}[\rho(G_jG_i^*G_iG_j^*+E_jE_i)].
 \end{aligned}\tag{2}
$$
Specifically the term with $L_{\Gamma(A^*)g_j}^*L_{g_i}$ contributes $y_i t_{ij}$ before subtraction and the normally ordered part of the last term $y_j t_{ij}$, by the eigenmode equations. The first term in the operator identity contributes $C_{ji}$, canceled in (2).

Sum (2) with the weights. The last trace sums to $\operatorname{Tr}[\rho(F_0+E^2)]$ since $G_i^*G_i=E_i^t$. The diagonal squared norms are at least $z_i^2$ and the others are nonnegative. Substitution in the two orbital tests proves (1). In particular the subtracted trace is nonnegative.

# Reduction to a leading two-body cap

Return to $m=32$, $n=16$. We use the notation and reductions of [U,S,N,H]. Maximize the squared volume coefficient $|[A_0 A_1 A_2]|^2$ over three complex unit forms of half-degrees $(7,9,16)$. For $Z=*A_2$ fixed, the maximum over the first two inputs is either top eigenvalue in the theorem by singular values. In any orthonormal frame put
$$
 E'_i=e_{2i-1}e_{2i},\quad\omega=\sum_{i=1}^{32} E'_i,\quad
 P_j=\omega^j/(j!\sqrt{\tbinom{32}j}).
$$
Common normalized paired powers give $f$ by counting. Suppose a maximizing triple is not simultaneously paired. Normalize volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Use the norming equations and the eleven moves of [H]: one to three pairs $0\to1,0\to2,1\to2$ and just two or three pairs $1\to0$. Moves to 2 leave short sum at most 15 [C]. Between the other inputs the new minimum is 4, 5 or 6 [U], or the move just exchanges 7 and 9. The self test at slot 0 uses [C]. No 16/16 result is assumed.

We will show that in every frame, with $a=|\langle P_{16},Z\rangle|$,
$$
 a\le K=.334,\qquad
 \|L_\omega Z\|^2\le\min(233.42,235.67-64a^2).\tag{3}
$$
All decimals denote rationals.

## Overlap and phase data

For the initial two-body caps, and the bounds on paired coefficients of the short inputs, use [A,U,N]. In [N, Paired overlap] take
$$
 10^9(\sigma,\eta_0,\eta_1,K)=(675697370,691473669,625581958,334000000),
 \qquad e=.019.
$$
Check the denominators and price order there with ratios
$p_l=\binom7l/\binom{25}l,\ q_l=\binom9l/\binom{23}l,\ h_l=1$ for $1\le l\le9$. The same fourth moment test gives $\mathbb E S^4<(43/25)^2$ in the notation below. The Schur quartic in [N] is strictly negative on $[K,1]$ by its degree-four Bernstein coefficients on eight intervals and independently by the upper enclosure on 4096 intervals. This proves the first bound in (3) by the argument there (the maximum paired coefficient has vanishing imaginary first direction and the curvature estimate applies). The slope of the fourth moment in $\sum d_i^4$ is checked also by the two contrasts of sizes 1 and 16.

Use the pairing real structure, primitive levels $l$ of degree $2l$ and the identification with functions on 16-subsets from [K,T,H]. Write $\Pi_l$ for the primitive projections on the whole-pair subspace. Let $s=\sum_{i\in I}d_i$ on a uniform 16-subset I of 32 positions, $\sum d_i=0$, $\sum d_i^2=1$, $d_i$ real. Then $\nu=\mathbb E s^2=8/31$, $S=s/\sqrt\nu$, $|s|\le\sqrt8$. The complement map acts on level l by $(-1)^l$: for a homogeneous harmonic multilinear polynomial of degree l in the indicators, translation by a constant vector leaves it unchanged, and the sign change gives the factor. Equivalently, in the primitive lift the coefficients on l-subsets sum to zero above any smaller subset by contraction with $\omega$; expand each product of complementary indicators. Thus an odd function of s has zero even projections, and conversely an even function has zero odd projections.

Let P be the odd polynomial of degree nine whose odd coefficients in increasing order are
$$
 (16796630610826,-7881617646554,1093800242997,-67173313897,1737247901)/10^{13}.
$$
Take $F,H$ to be the odd and even polynomials for frequency $.76$ from [H]. Then on $|s|\le2.83$,
$$
 |P-\sin(1.68s)|<.00082,\quad
 |F-\sin(.76s)|,\ |H-\cos(.76s)|<10^{-5}.
$$
Use degree-28 Bernstein error bounds and independently translated degree-30 Taylor bounds as in [H], checking F,H even out to 3. Both upper bounds for P rounded up in ten-billionths are 8175120.

For $\max_i|d_i|\le.56$ verify
$$
 (\mathbb E[SP])^2-\tfrac{15}{14}\|\Pi_{\ge3}P\|^2>L=.3167 .\tag{4}
$$
For all directions verify
$$
 \mathbb E H>.92626,\quad \mathbb E[SF]>.35829,\quad
 (\mathbb E H)^2+(\mathbb E[SF])^2-\mathbb E[H^2+F^2]>-.01010 .\tag{5}
$$
The four left sides, using $\mathbb E[sF]$ instead of $\mathbb E[SF]$ for the third, have lower bounds 316782449, 926263273, 182015055 and $-10093719$ in billionths. Use [T,H]'s marked moments and independently Newton recursion with the inclusion singular values on this slice (103, 7, 12, 103 terms). In (4) the residual is the mean square minus the first-level square by complement symmetry. That square is $\sum_i(\mathbb E[1_{\{i\in I\}}P])^2/\nu$. For the four-draw checks use $p_j=\sum_i d_i^j$, replacing it by the expectation of $d_i^{j-2}$ for a draw with probabilities $d_i^2$. In (4) rescale **each** such variable by $.56$ before checking on the unit cube with signs, so the coefficient of a product of $p_j$ gains the factor $.56^{\sum(j-2)}$. Bound products of more than four draws by absolute values after rescaling. The separate degree-20 Bernstein and rational substitution tests each use 135751 sorted indices per polynomial.

## From the data to (3)

Rephase Z to make its paired amplitude $a\ge0$ and write $Z=X+\mathrm iY$ in the pairing real structure of [K,T]. Thus the whole-pair coefficients of both X and Y are real. With subscripts now referring to full primitive levels, write
$$
 g_l=[240-(16-l)(17-l)]/32,\quad C=16/15,\quad V=.3542 .
$$
We claim for either $B=X,Y$ that
$$
 \|B_1\|^2\le V+\sum_{l\ge2}(C g_l-1)\|B_l\|^2 .\tag{6}
$$
Indeed $C g_2=1,\ Cg_3-1=14/15$, and the prices are increasing thereafter. For $B_1\ne0$ diagonalize the first direction in a frame preserving the pairing as in [K], writing $B_1=\|B_1\|S$. One may choose different frames for the two estimates. If some $|d_i|>.56$, the function $2\,1_{\{i\in I\}}-1$ is a paired phase up to sign and lies entirely at level one. Its inner product with S is $2\sqrt\nu\,d_i$. Thus
$$
 4\nu\,(.56)^2\|B_1\|^2\le K^2<4\nu\,(.56)^2 V,
$$
using the bound on the full complex overlap. Otherwise the sine is a difference of two paired phases divided by $2\mathrm i$. Therefore with $v=|\mathbb E[SP]|$ and $Q_B$ the sum in (6),
$$
 v\|B_1\|\le K+.00082+\sqrt{(v^2-L)Q_B}\le v\sqrt{V+Q_B},
$$
by (4), Cauchy on levels at least three and $(K+.00082)^2<VL$. This proves (6).

Set $u=\|Y_1\|$, $w=\sum_{l\ge2}\|Z_l\|^2$, $G=\sum_{l\ge2}g_l\|Z_l\|^2$. The gain is $240+32(a^2-G)$. Suppose it exceeds the claimed bound. For $a\in[l,h]\subset[0,K]$ write
$$
 g=h^2+[240-\min(233.42,235.67-64h^2)]/32,\quad r=1-h^2-V-Cg.
$$
Then $G<g$, $w\le CG$. By (6) for X and then by adding (6) for both parts, $u^2>r$ and $r<V$, since $Q_X+Q_Y=CG-w$. Also $u^2\le(86/25)(K-l)$ from [T], by applying Taylor's inequality to the overlap in the direction of $Y_1$ using the fourth moment test above.

If these bounds do not exclude the interval, check $r>0$ and use the pairing-preserving frame giving $Y_1=u S$. Then
$$
 K\ge\operatorname{Re}\langle e^{\mathrm i\,.76s},Z\rangle
 \ge .92626a+.35829u-.00002-\sqrt{.01010\, w} .
$$
Indeed replace the cosine and sine by H and F. The cosine polynomial has no first level, and after removing its mean and the first projection of F, (5) bounds the sum of the remaining squared norms by $.01010$. Cauchy gives the claim. Check
$$
 .92626l+.35829\sqrt r>K+.00002+\sqrt{.01010\, C g}.
$$
This contradiction proves (3). The first check bisects starting at $[0,K]$, rounding roots outwards with spacing $10^{-10}$, and accepts 32 cells. The second uses cells of width $.0001$, squaring twice with sign checks: 1869, 406 and 1065 cells are excluded by the V, fourth moment and mixed tests respectively.

## Partial sums

From now on put
$$
 d=8.5-737/1024=7967/1024,\qquad p=240/(32\cdot31)=15/62 .
$$
We prove $D\preceq dI$. Suppose a top eigenmode at eigenvalue at least d has nonnegative decreasing canonical coefficients $a_i$ with squared sum one. Write $S_j=\sum_{i=1}^j a_i$ and $\omega_j$ for the first j pairs in this frame. Then
$$
 S_j\le j\sqrt{4/[17(d-1)]},\qquad
 d S_j^2\le\|L_{\omega_j} Z\|^2
$$
by [S, Theorem 1] and testing D. The full gain bound is 233.42. To bound the gain for $j=30$, use the active projections of [H] onto the paired power in the first 30 positions. Write $b_k$ for the squared projected norm at $i=2k$ times $\binom{30}{16-k}/\binom{32}{16}$. Put $B=b_0+b_1+b_2$ and $G_{30}=\|L_{\omega_{30}}Z\|^2$. Then
$$
 G_{30}\le225+62B,\qquad G_{30}+64B\le235.67 .
$$

For the first inequality, the leading gains at outside particle counts 0 through 4 are $240,225,240,224,238$. On the even paired lines the charges are $15,16,15$, and all remaining even gains lose at least 30. For the second inequality, canonicalize the projected outside two-form. Average (3) over independent signs on the two outside pairs. The mean squared overlap is B, and the mean full gain is at least $G_{30}$. Hence $G_{30}\le(225\cdot64+62\cdot235.67)/126$.

For $21\le j\le29$, at w outside particles and primitive degree u in the active group, set $l=(32-w-u)/2$, using $0\le l\le j-u$ integral. The gain is $l(j+1-u-l)$. At $j=29$ subtract the price $120\binom{29}l/\binom{32}{16}$ when $u=0$, at **all** even outside particle counts, by the six-orbital inequality [H, (2)]. Indeed in the pairing expansion with three outside pairs, project each even sector onto its active paired power and multiply by the square root of the binomial ratio. The sum of the four squared norms is at most $K^2$ by (3) and that inequality. Thus take the largest adjusted gain and add $120K^2$ back for $j=29$. Else use the largest unadjusted gain. One check uses $u=0,2$ or $u=1$ as appropriate since further primitive degrees decrease the gain. The other enumerates all allowed sectors.

Take the least available bound on each $S_j$ and use suffix minima. Pool increasing successive slopes as in [N], or independently take maximum forward secants, using the root roundings of [N]. Both give a decreasing vector whose partial sums dominate those of the $a_i$, with squared norm rounded up to ten decimals $.9997053297$. This is impossible by summation by parts and Cauchy as in [N]. Thus $D\preceq dI$.

# Spectral comparison

Write $\Delta=\operatorname{Tr}(\rho-I/2)^2$ and $S_2'=\operatorname{Tr}(D-pI)^2$. Two records in the final comparison use only $S_2'\ge86$ or $\Delta\ge.650$ as the extra constraint. In the rest take $S_2'\le86$ and $\alpha\le\Delta\le\gamma$, with
$$
 \begin{array}{rrrrr}
 1000\gamma&1000\alpha&100x&10000t&1000B\\\hline
 650&250&350&410&216\\
 250&105&266&241&160\\
 105&45&231&153&118\\
 45&15&220&100&81\\
 15&0&210&58&49
 \end{array}
$$
In this section B denotes only the error bound in this table. Let $y\ge u$ be the two largest eigenvalues of D, counting multiplicities. We claim
$$
 u\le x+\tfrac95(d-y).\tag{7}
$$
This tradeoff lets us apply a much lower cutoff to the cubic trace than a uniform bound on the second eigenvalue alone.

## Applying (1) with weights 1 and $5/8$

Suppose $u\ge u_0=x+9(d-y)/5$. Then $h=(5x+9d)/14\le y\le d$ and $x\le u_0\le u\le y$. Write
$$
 v=5/8,\quad c=4/17,\qquad A=c/(y-1),\quad F=c/(u-1).
$$
By [S, Theorem 1], $E_1\preceq AI,\ E_2\preceq FI$, so $t_{11},t_{12}\le2A$ and $t_{22}\le2F$. For $b=v,v^2$, centered Cauchy gives
$$
 |z_1+bz_2-(1+b)|\le W_b,\qquad
 W_b^2=2\gamma[(1+2b)A+b^2F-(1+b)^2/32].
$$
Indeed subtract the mean from $E_1+bE_2$ and use the bounds on the three traces. Taking $T=y+vu$ in (1), dropping its last trace and using $z-z^2\le1-z$ gives, for $T>W_v$,
$$
 \frac{T^2+(T-W_v)^2}{16}
 \le y+v^2u+W_{v^2}/2+Q(y,u),\quad
 Q(y,u)=[2y+1+2v(y+u+1)]A+v^2(2u+1)F .\tag{8}
$$

For $u=u_0$, both squared error bounds and Q are convex in y on $[h,d]$. For Q write
$$
 Q/c=2+3/(y-1)+2v[1+(u+2)/(y-1)]+v^2[2+3/(u-1)] .
$$
The middle ratio at $u_0$ is a positive multiple of $1/(y-1)$ minus a constant. Checking the endpoints gives $W_v,W_{v^2}\le B$ and $Q(y,u_0)\le1.635$. For $u=u_0+\epsilon$ with $\epsilon\ge0$, the errors can only decrease and $Q(y,u)\le1.635+v\epsilon/10$ since $c/(h-1)<1/20$.

Put $T_*=d+vx$. Since $9v/5>1>9v^2/5$, we have $T\ge T_*+v\epsilon$ and $y+v^2u\le d+v^2x+v^2\epsilon$. Check
$$
 T_*>B,\qquad (2T_*-B)v/8>v^2+v/10,\qquad
 \frac{T_*^2+(T_*-B)^2}{16}>d+v^2 x+B/2+1.635 .
$$
The least clearance in the last comparison, rounded down in billionths, is 19186985. This contradicts (8), proving (7). As an independent verification start with $[h,d]\times[x,d]$, crop to the coordinate ranges allowed by $u_0\le u\le y$, and bound (8) by rational intervals using the rewritten expression for Q and rounding the square roots upwards as in [N]. Bisect the longer edge where needed. The five regions take 9, 20, 33, 37 and 43 accepted boxes.

## Two shifted traces

Set $J=\Gamma(\rho-I/2)/2$ on two-forms. For $a=0,33/50$ set $P=D-pI-aJ,\ M=(d-p+at)^2$. We need
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x).\tag{9}
$$
First $\operatorname{Tr}J=0$ and
$\operatorname{Tr}J^2=\operatorname{Tr}DJ=(31/2)\Delta$ by summing in a basis diagonalizing $\rho$ and using the one-index contraction of D. Hence $\operatorname{Tr}P^2\le S_2'\le86$. Suppose $y>x$, since otherwise (9) is immediate. For a unit leading mode g set $b=d-.1$. We have
$$
 H=\|Pg\|^2\le (y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(x-1)]\le M
$$
with $r(y)=y/17-1/2$ for $x\le y\le b$, and $r(y)=-\sqrt{(\gamma/2)[c/(b-1)-1/32]}$ on $[b,d]$.

Indeed the first expectation bound for J is restoration [P]; the other uses centered Cauchy and [S, Theorem 1] on $R_1(g)$. For the second moment, in the orbital basis diagonalizing $\rho-I/2$ with entries $l_i$, one has $[(l_i+l_j)/2]^2\le(l_i^2+l_j^2)/2$. Thus the expectation is at most $\gamma c/[2(y-1)]\le\gamma/[8(x-1)]$. Check both endpoints of the first interval by convexity, and the upper endpoint on the second by monotonicity. The replay instead isolates the required expectation.

Let $s=(u-x)_+$. By taking traces in an eigenbasis of D and using $s\le y-x$, (7) and $9(86-M)/5<M$, we get
$$
 \operatorname{Tr}[P^2(D-xI)]
 \le(y-x)H+s(86-H)
 \le(y-x)M+\tfrac95(d-y)(86-M)\le(d-x)M .
$$
Here $M<86$ in the table. No commutativity of D with the shift is needed.

# Integer comparison and equality

Read **dual64.jsonl.gz** as seven records
$$
 [1000\gamma,1000\alpha,100x,10000t,100s_0,V',W',D',J',Y'].
$$
The first two use zero in the upper field to denote no upper bound. They impose $S_2'\ge86$ and $\Delta\ge.650$ respectively, with $x=t=0$ meaning neither shifted test is imposed. The last five records use (9) with the table above. These cases cover the boundary values too.

Use [U, Integer certificates] at $m=32,r=7$ and the row order of [H]. Read the initial caps from $W'$ as six numerator-denominator pairs and **replace the third by d throughout**. The four integers $V'$ give $\sigma,\eta_0,\eta_1,K$ in billionths. Start with the five equations, the excess over f and the constant 1; then the mixed weights and projections, moves, self test, self weights and square projections, mixed matrices, removal matrices and three cubic groups of [U,H]. At half filling use $A_2$ for the last self input, with the smaller side length 32, as in [N]. The one-pair sandwiches use the directions specified at the start.

At $x>0$ append (9) in the order $0,33/50$, then in all cases append $S_2'-s_0$ if $s_0>0$ and $\Delta-\alpha$ if $\alpha>0$. For $S_2'$ take the trace square from the shared cubic generators as in [H]: use
$$
 D=R_2(A_2)-I+\Gamma(R_1(A_0)+R_1(A_1))
$$
by the norming equations, and subtract $496p$ from $\operatorname{Tr}D^2$.

Multiply entries of $Y'$ outside the zero-based list $J'$ by $D'>0$. Leave the first five multipliers unrestricted. Use all others as lower triangles by rows, reflecting for the trace product. The two calculations give 5637 multipliers, 1570 positive definite blocks with 2669 positive pivots and 798 exact cancellations including constants. Thus a strictly positive contribution from the constant 1 plus nonnegative terms must vanish. This contradiction excludes the proposed nonpaired maximizing triple. The common paired trial therefore attains the maximum and all maximizers are as stated.

# Reproduction

Keep the preceding programs in the same directory, leaving the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for speed.

~~~sh
python3 -B verifydual64.py
python3 -B replaydual64.py
python3 -B checkdual64.py
~~~

The controls include 72 tests of the complex identities by direct orbital operations over Gaussian integers, with 36 nonreal particle terms. They check before applying eigenmode equations, keeping the two contractions explicitly. The programs compare polynomial coefficients, check eight direct grouped projections over 1495 tuples, and test 4025 paired entries at ordinary caps, 189 determinant moves, 70 cap differences, five shifted rows, one square-trace and five purity tests. They reject two failed phase bounds, 26 changes in coverage and 42 multiplier changes. The verification uses exact arithmetic.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/complete30.pdf).
* [P] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/unequal32.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/sharp14.pdf).
* [N] [The 14/18 split at 60 and 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/nine62.pdf).
* [T] [A coupled phase bound and Yang pairing in 72 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/tilt72.pdf).
* [H] [Two outside pairs and Yang pairing in 70 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2d7d86114cdd2eb09856faa4e1d74ea2aa54b63e/harmonic70.pdf).
