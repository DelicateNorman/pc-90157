---
title: "The Yang bound for every unequal even split of 32 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Take increasing determinants orthonormal and the inner product linear in its second slot. For a unit complex 32-form Z on $2m$ orbitals use $R_j(Z)=Z[j] Z[j]^*$, with entries of the split $Z[j]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=j$, $|J|=32-j$. The trace of the reduction is $\binom{32}j$ as in [Q].

**Theorem.** In the two dimensions $m=33,34$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{m-9}7\bigg/\binom m7
 =\begin{cases}2499640/2697 & (m=33),\\
 15622750/15283 & (m=34).\end{cases}
$$
Equality holds precisely for the normalized sixteenth pairing powers up to phase and orbital unitaries. No pairing restriction is imposed on competitors.

**Corollary.** For all $m>16$ and $1\le r<16$, $r\ne8$, the sharp upper bound on $\lambda_{\max}(R_{2r}(Z))$ is
$$
 \binom{16}r\binom{m-16+r}r\bigg/\binom mr.
$$
Indeed the two new cases complete 14/18 by [D,H]. The other unequal cuts use [U] and the preceding comparisons there, with exchange of the two factors. Thus at 32 particles only the 16/16 cut at even dimensions 56–88 remains in this series. The general conjecture remains open.

The new proof retains the centered one-body terms in the joint particle and hole inequality of [D]. This allows a sharper comparison of the two largest eigenvalues, even if the one-body density does not commute with the two-body reduction after lifting. We also adapt the restricted phase test away from half filling. Earlier parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) cited below are part of the proof.

# Reduction and paired tests

Use [H,D] with $m=33,34$: maximize $|[A_0 A_1 A_2]|^2$, squared volume coefficient in ordinary exterior multiplication on unit inputs of half-degrees $(7,9,m-16)$. For fixed $A_2$ the maximum over the other slots is either top eigenvalue at $Z=*A_2$, by singular values. Common normalized powers give f. Assume a maximizing triple is not simultaneously paired and normalize volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Use the norming equations, the moves of one to three pairs $0\to1,0\to2,1\to2$, and two or three pairs $1\to0$. As in [D] these moves use [C] when the two short indices sum to at most 15, [U] when the minimum becomes 4 to 6 and the short sum is 16, or just exchange the short inputs. Use [C] also for the self test at 0. No middle-cut estimate enters.

Let $E_i'=e_{2i-1}e_{2i}$ and $\omega=\sum_i E'_i$ in any orthonormal frame. Write $P_j=\omega^j/(j!\sqrt{\binom mj})$, $L_\omega$ for adjoint multiplication, $a=|\langle P_{16},Z\rangle|$. We will prove
$$
 a\le K,\qquad
 \|L_\omega Z\|^2\le\min(U,H-j a^2,L+b a^2), \tag{1}
$$
where, with exact decimal parameters,
$$
\begin{array}{c|rrrrrr}
m&K&U&H&j&L&b\\\hline
33&.3200&246.21&248.76&75&244.01&65\\
34&.3077&259.41&262.34&85&257.11&67
\end{array}
$$

## Phase calculations

Use the uniform 16-subset slice in [T,H,D], $s=\sum_{i\in I}d_i$ with $\sum d_i=0,\ \sum d_i^2=1$ real, $\nu=16(m-16)/[m(m-1)]$, $S=s/\sqrt\nu$. Use the pairing real structure in [K,T]. The level l is lifted from primitive degree $2l$, and $\Pi_l$ is its projection on the whole-pair subspace. Put
$$
 g_l=[15(m-16)-(16-l)(m-15-l)]/m,\quad A=.02 .
$$
For the next two tables use the following parameters:
$$
\begin{array}{c|rrrrrr}
m&C&L_0&\epsilon&V&D_0&e\\\hline
33&1.067&.3203&.00113&.3221&2.872&.0273\\
34&1.070&.3215&.00129&.2970&2.911&.0268
\end{array}
$$
Let P be odd of degree nine with odd coefficients, in increasing order, given by the following rows divided by $10^{13}$:
$$
\begin{array}{c|rrr}
m&P_1&P_3&P_5\\\hline
33&17095371816076&-8305533824219&1190632293448\\
34&17094759921654&-8302657050552&1188591416268
\end{array}
\qquad
\begin{array}{c|rr}
m&P_7&P_9\\\hline
33&-75018213642&1965035795\\
34&-74566250637&1934331726
\end{array}
$$
Here these subscripts denote coefficients only. For the five mixed frequencies take the odd/even polynomial pairs $F_t,H_t$ from **slice68.py**: the four pairs from [H] in order of increasing frequency, then F5,H5 for $.85$. As in [H] use Bernstein errors through degree 28 and independently translated Taylor bounds through degree 30. On $|s|\le\sqrt{16(m-16)/m}<D_0$ we have $|P-\sin(1.71s)|<\epsilon$ (upper bounds 11271198 and 12872425 in ten-billionths respectively). Both errors of $F_t,H_t$ against $\sin(ts),\cos(ts)$ are below $10^{-5}$ even on $|s|\le3$.

Verify, when $\max|d_i|\le.62$,
$$
 (\mathbb E[SP])^2-
 \|\Pi_0P\|^2/A-\|\Pi_2P\|^2/(Cg_2-1)
 -\|\Pi_{\ge3}P\|^2/(Cg_3-1)>L_0 .
$$
For all directions verify
$$
 \begin{aligned}
 \mathbb E H_t&>h_t,\qquad \mathbb E[S F_t]>s_t,\\
 (\mathbb E H_t)^2+(\mathbb E[S F_t])^2-64\|\Pi_1H_t\|^2
 -\mathbb E[H_t^2+F_t^2]&>-r_t,
 \end{aligned}
$$
using the following entries in units of $10^{-5}$:
$$
\begin{array}{c|rrr|rrr}
 &\multicolumn{3}{c|}{m=33}&\multicolumn{3}{c}{m=34}\\
t&h_t&s_t&r_t&h_t&s_t&r_t\\\hline
.50&96795&24570&199&96806&24530&195\\
.60&95394&29069&404&95411&29023&397\\
.70&93746&33349&732&93769&33300&720\\
.76&92640&35801&1002&92667&35749&985\\
.85&90819&39299&1530&90853&39245&1504
\end{array}
$$

Use [H]'s marked moments and independently Newton recursion (103, 7, 12, 103 terms with $\mathbb E[s F_t]$ before normalization). Both inclusion projections use the current m. In the first test only, multiply each monomial in the power sums $p_j=\sum d_i^j$ by $.62^{\sum(j-2)}$ as in [D], before bounding products longer than four by absolute values. The separate degree-20 coefficient and rational substitution tests each have 135751 sorted indices per polynomial. The first lower bounds rounded down in billionths are 320408209 and 321568457.

## Using the phase bounds

Let k denote the maximum absolute paired overlap of Z. For any rephasing and either real or imaginary part B we claim, with subscripts denoting full primitive levels,
$$
 \|B_1\|^2\le (k+\epsilon)^2/L_0+A\|B_0\|^2+
 \sum_{l\ge2}(Cg_l-1)\|B_l\|^2 . \tag{2}
$$
For nonzero first component use [K] to take a pairing-preserving frame with $B_1=\|B_1\| S$. When $\max|d_i|\le.62$ use the difference of the two paired phases at frequency 1.71 as in [H]. With $v=|\mathbb E[SP]|$ and Q the last two terms in (2), Cauchy gives
$$
 v\|B_1\|\le k+\epsilon+\sqrt{(v^2-L_0)Q}
 \le v\sqrt{(k+\epsilon)^2/L_0+Q}
$$
since $Cg_2>1$ and the costs increase thereafter. For a larger coordinate use the paired phase $2\,1_{\{i\in I\}}-1$ up to sign. Its inner product with S is $2\sqrt\nu\,d_i$ and its mean is $32/m-1$. Only levels zero and one occur. Unlike at half filling the mean must be charged, so
$$
 2\sqrt\nu\,|d_i|\|B_1\|\le(2-32/m)k .
$$
This suffices by $4\nu\,(.62)^2\ge L_0(2-32/m)^2$ and proves (2).

For the sum and short overlap bounds use [A,U] with
$$
\begin{array}{c|rrr}
m&10^9\sigma&10^9\eta_0&10^9\eta_1\\\hline
33&688299579&701446495&636990756\\
34&700000001&710781062&647728491
\end{array}
$$
For k use [T, Bounding paired overlap]. At a maximizing frame rephased to amplitude k, the imaginary first component vanishes in the pairing real structure. Use (2) for the real component and bound its costs by the full costs. In the prices $B_l$ of [T] use the displayed K and e with
$$
 p_l=\binom7l/\binom{m-7}l,\quad q_l=\binom9l/\binom{m-9}l,\quad
 h_l=\binom{m-16}l/\binom{16}l,\quad 1\le l\le9 .
$$
Take $\theta$ equal to the smaller of $(B_1-B_2)/(Cg_2)$ and $(B_1-\max_{l>2} B_l)/(Cg_3)$. Verify positive denominators and $\theta>0$. In the Schur quartic there take
$$
 M(y)=(B_1-\theta)(1-y^2)+\theta[(y+\epsilon)^2/L_0+Ay^2].
$$
It is the Schur difference, with this upper price, that is strictly negative on $[K,1]$ by Bernstein coefficients on eight intervals and independently by 4096 endpoint enclosures. This excludes $k>K$, so $(k+\epsilon)^2/L_0\le V$.

Rephase at any frame to have amplitude $a\ge0$. Write $Z=X+\mathrm iY$, $u=\|Y_1\|$ and $G=\sum_{l\ge2}g_l\|Z_l\|^2$. The squared lowering gain is $15(m-16)+m(a^2-G)$. Suppose the claimed gain bound in (1) fails. On $a\in[l,h]\subset[0,K]$ put
$$
 M=\min(U,H-jh^2,L+bl^2),\quad
 g=h^2+[15(m-16)-M]/m,\quad r=1-(1+A)h^2-V-Cg .
$$
Then $G<g$, $u^2>r$ and $V>r$ by (2) for X and by adding (2) for X and Y. Use $u^2\le(86/25)(K-l)$ by [T], checking the fourth moment of S by the negative slope formula and independently by contrasts of sizes 1 and $\lfloor m/2\rfloor$.

If neither upper bound excludes the cell, check $r>0$ and use [T]'s cosine and sine test in the direction of $Y_1$ with weight 65 on the real first level. Indeed the complementary squared error against the real first and both higher components with this weight on the polynomial side is at most $r_t$ by the last polynomial inequality. The other squared factor is at most
$$
 \|X_1\|^2/65+\sum_{i\ge2}\|Z_i\|^2
 \le [1-l^2-r+64m g/(m-2)]/65=:W .
$$
Here $g_2=(m-2)/m$. Check $h_t l+s_t\sqrt r>K+.00002+\sqrt{W r_t}$ for some t. This contradicts the overlap bound after replacing the two trigonometric functions by their polynomials. As in [D], bisect and round roots outward at spacing $10^{-10}$ (205 and 211 accepted cells), or square twice with sign checks at uniform spacing $1/40000$ (12800 and 12308 cells). This proves (1).

# Bands and caps

Put $D=R_2(Z)$, $\rho=R_1(Z)$, $\mu=16/m$, $\Delta=\operatorname{Tr}(\rho-\mu I)^2$, $p=240/[m(m-1)]$, $S'=\operatorname{Tr}(D-pI)^2$. All parameters are given here. Use $\alpha\le\Delta\le\gamma$ and $S'\ge s_0$.

$$
\begin{array}{rrrrrrr}
m&1000\gamma&1000\alpha&h&100x&10000t&100s_0\\\hline
33&18000&800&814&0&0&0\\
33&800&0&833&0&0&9000\\
33&800&400&833&211&459&0\\
33&400&200&833&203&316&0\\
33&200&95&837&197&220&0\\
33&95&67&841&192&149&0\\
33&67&39&844&191&125&0\\
33&39&22&847&189&95&0\\
33&22&5&849&187&71&0\\
33&5&0&852&184&34&0\\
34&18000&800&881&0&0&0\\
34&800&0&900&0&0&9400\\
34&800&400&900&211&459&0\\
34&400&220&901&203&316&0\\
34&220&130&904&198&231&0\\
34&130&80&910&195&176&0\\
34&80&67&914&193&137&0\\
34&67&58&916&192&125&0\\
34&58&51&917&191&116&0\\
34&51&44&918&191&109&0\\
34&44&38&919&190&101&0\\
34&38&32&920&190&94&0\\
34&32&26&922&189&86&0\\
34&26&20&923&189&78&0\\
34&20&13&924&188&68&0\\
34&13&6&926&187&55&0\\
34&6&0&929&186&38&0
\end{array}
$$

For each m the first row covers $.8\le\Delta\le18$, since the occupations are in $[0,1]$ and $\Delta\le32(1-16/m)<18$. The second covers $\Delta\le.8$ and $S'\ge S_*=4m-42$. In the remaining rows assume $S'\le S_*$ and use x and t for the shifted tests. Thus all cases including all boundary values are covered. For each row we prove $D\preceq dI$ with
$$
 d=16-240/m-h/m^2.
$$

## Three simultaneous partial sums

Suppose a top eigenmode at $y\ge d$ has canonical coefficients $a_i$ nonnegative decreasing. Write $c_i=\sqrt y\,a_i$ and $S_r=\sum_{i\le r}c_i$. Work with $n=m-4$ core pairs, two individual middle pairs and the final four orbitals outside. We use [H]'s joint bounds on $S_n,S_{n+1},S_{n+2}$ with fewer inequalities. In its notation use the lowering gain of the first $n+2$ pairs plus $M_3+2M_4$ as G, with $M_i$ denoting mass at i outside particles. Let B be the sum of the three squared weighted projections on these active pairs for $0,2,4$ outside particles. In sector $2i$ use the active pairing power of half-degree $16-i$ and weight $\binom{m-2}{16-i}/\binom m{16}$ on its squared projection. Write Q for the same sum without outside degree two. We have
$$
 G+jB\le H,\quad G-bQ\le L,\quad G+M_2/3\le U.
$$
For the first use (1), diagonalizing the projected outside two-form and averaging over independent signs. The mean gain is at least G. For the second use a cross pairing avoiding this two-form before averaging, so the mean squared amplitude is Q. For the third, also permute outside orbitals; each two-subset occurs with probability $2/6$.

For each $0\le z\le f_0\le1$ with $5z,5f_0$ integral, the square of $(1-f_0)S_n+(f_0-z)S_{n+1}+z S_{n+2}$ is bounded by the squared lowering gain of the core pairing plus $f_0 E'_{n+1}+z E'_{n+2}$, by testing D. To bound this gain, use **planes68.jsonl.gz**, records $[m,5f_0,5z,10^7 v]$, with multiplier list v.

Use the following rows with operators on the left and scalar charges on the right:

* The same eleven projection rows as [H], in its order and with charge $K^2$: four choices of middle signs, either middle pair alone with either sign, then the three core-only projections with weights as there. These use the six-orbital inequality [H, (2)] without a change.
* The three inequalities above in order.
* The three number operators at the two middle positions and the outside group, then identity. Their four multipliers $s,t,w,r$ are free; the previous fourteen must be nonnegative. For these last four terms use the joint charge
$$
 r+32(s+t+2w)/m+\sqrt{2\gamma[s^2+t^2+2w^2-(s+t+2w)^2/m]}
$$
by centered Cauchy on the one-body operators.

Check that the sum of left sides with these multipliers strictly dominates the requested lowering Gram. Use [H, Block verification] with n core pairs: at outside particle count $l=0,\ldots,4$, core primitive degree $u=0,\ldots,n$, and middle single flags $i,j'=0,1$, use middle whole occupations $(s,t)$ with $0\le s\le1-i,\ 0\le t\le1-j'$ and
$$
 r=(32-u-i-j'-l)/2-s-t\in\{0,\ldots,n-u\}.
$$

The metric entry is $\binom{n-u}r$, lowering coefficients $n-u+1-r,f_0,z$ where allowed. The weighted projection entries are products of metric entries divided by $\binom m{16}$ with signs and weights as in [H]. The replay uses the reciprocal metric, direct diagonal and single moves of the lowering Gram and opposite pivots. At each m we use the smallest of four resulting upper bounds for each direction. There are 84 records per m, with respectively 296 and 301 blocks and 649 and 659 positive pivots per record.

For the remaining partial sums apply [H, Individual prefixes and joint planes] at $d'=d$ with $m$ pairs. More explicitly the last two sums are at most $\sqrt U$ by (1). For $1\le i<n$ use
$$
 \begin{aligned}
 q&=m-15,\quad \tau=1-2/q,\quad c=(q-1)/(4q),\\
 P&=\mu+\sqrt{\gamma(m-i)/(2mi)},\qquad
 F_y(p)=\frac{(p+\tau y)p(1-p)}{y^2[\tau+(1-\tau)p]-(2y-1)p^2},\\
 S_i&\le i\sqrt{d F_d(P)}\ \ (P\le13/25),\qquad
 S_i\le i\sqrt{cd/(d-1)}\ \ \text{otherwise}.
 \end{aligned}
$$
Use [S, (1),(2)] with the tangent test and the decrease of $y F_y$ as in [H]. At $5\le b'\le11$ and $i=m-b'$ additionally use the bounds from outside particle number
$$
 S_i^2\le G_k+s(32b'/m-2k)+|s|\sqrt{2\gamma b'i/m},
 \quad G_k=(16-k)(i-15+k),\quad s=(G_{k+1}-G_k)/2
$$
for $0\le k<b'$, checking all allowed outside counts and independently all primitive degrees as in [H].

For $S_n\le S_0^*$ with $S_0^*=14.6,15.1$ respectively, add the bounds $S_i\le S_0^*+(i-n)c_{n+1}$ and test all knots for $0\le c_{n+1}\le S_0^*/n$. In the other case take feasible triple intersections of the 21 supporting half spaces with the constraints
$$
 S_0^*\le S_n\le S_{n+1}\le S_{n+2}\le\sqrt U,\qquad
 S_n+S_{n+2}\le2 S_{n+1}.
$$
As in [H] use adjacent pooling, or independently interval bisection for the small case and clipping for the other case, with maximum forward secants. Use the root roundings and positions of factors as in [H]: $10^{-12}$ and $2^{-46}$ respectively. In the first calculation 750 and 1316 profiles have squared norm less than d, least clearance rounded down in billionths 26187 and 54514. In the replay use 430 and 738 vertices and 10 and 39 small cells respectively. Since some convex combination of the profiles weakly majorizes the vector of $c_i$ by interpolation, summation by parts gives $y=\sum c_i^2<d$ by Cauchy, a contradiction.

# A centered joint comparison

Take any row with $x>0$. Write y and u for the two largest eigenvalues of D, $y\ge u$, counting multiplicities. We prove
$$
 u\le x+\tfrac95(d-y). \tag{3}
$$
Suppose $u\ge x+\tfrac95(d-y)$; thus $d\ge y\ge u\ge x>1$. Use [D, (1)] with $n=16$, weights $1,v=3/5$ and these two orthogonal modes. Write $E_i$ for their one-body reductions and $E=E_1+vE_2$, $F_0$ as in [D]. Set
$$
 b=1-2\mu,\quad T=y+vu,\quad U=T+(1+v)b,\qquad
 A=c/(y-1),\quad B=c/(u-1).
$$
These are local labels. By [S, Theorem 1], $E_1\preceq AI,\ E_2\preceq BI$, whence $t_{11},t_{12}\le2A,\ t_{22}\le2B$ for the traces $t_{ij}=\operatorname{Tr}E_i E_j$.

For nonnegative i and j put
$$
 M(i,j)=2[(i^2+2ij)A+j^2 B],\qquad
 R(i,j)=\sqrt{\gamma[M(i,j)-2(i+j)^2/m]} .
$$
Thus M bounds the squared Hilbert-Schmidt norm of $iE_1+jE_2$, and R bounds its absolute trace product with $\delta=\rho-\mu I$ by centering. Set
$$
 h_0=(4\mu-1)/2,\qquad i=2U/(m-16)-h_0,\quad j=v(2U/(m-16)-v h_0).
$$
Both are positive on the region, as checked below. We claim
$$
 \begin{aligned}
 T^2/16+U^2/(m-16)
 &\le y+v^2u+(1+v^2)\mu b+Q+R(i,j)\\
 &\qquad +(A+vB)\sqrt{\gamma M(1,v)},\\
 Q&=[2y+b+2v(y+u+b)]A+v^2(2u+b)B.
 \end{aligned}\tag{4}
$$

Indeed the second square on the left in [D, (1)] has numerator $(U-\operatorname{Tr}\delta E)^2$. Drop its quadratic error term and move the linear term to the right. In the diagonal terms put $z_i=2\mu+\operatorname{Tr}\delta E_i$ and use
$$
 (z_i-z_i^2)/2\le\mu b-h_0\operatorname{Tr}\delta E_i .
$$
The combined error from these steps is bounded above by $R(i,j)$ with the indicated coefficients. Retain the last trace of [D, (1)]. Since $\operatorname{Tr}F_0=\operatorname{Tr}E^2$, its mean part subtracts $\mu\operatorname{Tr}E^2$, replacing 1 by b in the double sum. The resulting terms are bounded by Q. Both $E^2,F_0$ are between zero and $(A+vB)E$ by their definitions. Thus each Hilbert-Schmidt norm is at most $(A+vB)\sqrt{M(1,v)}$ by eigenvalue monotonicity. This bounds the remaining trace against $\delta$ as in (4).

To contradict (4), cover the triangle given by $x+9(d-y)/5\le u\le y\le d$. Crop both coordinates as in [D], bound the left side at lower endpoints, the right side at upper endpoints with A,B evaluated at lower endpoints. For R this works since $M(i,j)-2(i+j)^2/m=2[(A-1/m)(i+j)^2+(B-A)j^2]$ increases in the nonnegative coefficients and is also increasing in A,B separately. Check $2U/(m-16)>h_0$ at the lower corner and use outward roots at spacing $10^{-10}$. Bisect the longer side when needed, taking y first at ties. This gives 797 and 1579 accepted boxes over the respective rows.

Independently, on the boundary $u_0=x+9(d-y)/5$ we have T,U decreasing and $y+v^2u_0$ increasing with y. Start with $y\in[(5x+9d)/14,d]$ and trisect as needed. Use the endpoint extrema of these three terms and of A,B and bound Q from
$$
 Q/c=2(1+v+v^2)+(2+b)[1/(y-1)+v^2/(u_0-1)]+2v(u_0+1+b)/(y-1) .
$$
Here take lower denominator bounds and upper numerator bounds independently. Round roots up with spacing $2^{-50}$. For $u=u_0+\epsilon$, $\epsilon\ge0$, B decreases, i and j increase by $2v\epsilon/(m-16)$ times 1 and v respectively. Thus by the triangle inequality for the displayed square root defining R, the right side can grow at most by
$$
 \epsilon[v^2+2vA+2vR(1,v)/(m-16)]
$$
using A,B on the boundary. Check this slope is strictly less than $2v(T/16+U/(m-16))$ there. The replay excludes the boundary and checks these slopes on 56 and 115 segments respectively. This proves (3).

## Shifted trace bounds

With $\Gamma$ denoting the summed action on two-forms, put $J=\Gamma(\delta)/2$. For $a=0,.9$, $P=D-pI-aJ$ and $M=(d-p+at)^2$, we require
$$
 \operatorname{Tr}[P^2(D-xI)]\le M(d-x) .\tag{5}
$$
As in [D], $\operatorname{Tr}J=0$, $\operatorname{Tr}J^2=(m-1)\Delta/2$ and $\operatorname{Tr}DJ=31\Delta/2$. Therefore $\operatorname{Tr}P^2\le S'\le S_*$ since $(m-1)a\le62$. For $y>x$ and a unit top mode g, one has
$$
 \|Pg\|^2\le(y-p)^2-2a(y-p)r(y)+a^2\gamma/[8(x-1)]\le M .
$$

Indeed use restoration $r(y)=y/q-\mu$ on $[x,d-.1]$ and centered Cauchy $r(y)=-\sqrt{(\gamma/2)[c/(d-1.1)-1/m]}$ on $[d-.1,d]$. These bound the expectation of J from below; the second moment is at most $\gamma c/[2(y-1)]$ by the same calculation as [D]. Check both endpoints of the first interval by convexity, and the upper endpoint of the second by monotonicity. Independently isolate the required lower bound for the expectation. If $y\le x$ then (5) holds trivially. Otherwise put $s=(u-x)_+\le y-x$. In an eigenbasis of D, using (3) and $9(S_*-M)/5<M<S_*$ from the table, we get
$$
 \operatorname{Tr}[P^2(D-xI)]\le (y-x)M+s(S_*-M)\le (d-x)M .
$$
We used only the diagonal of $P^2$ in this basis.

# Integer certificates and equality

Read **joint68.jsonl.gz** in table order. The records are
$$
 [m,1000\gamma,1000\alpha,h,100x,10000t,100s_0,V',W',D',J',Y'].
$$
Use [H,D]'s order and conventions. The initial parameters $10^9(\sigma,\eta_0,\eta_1,K)$ are
$$
 \begin{array}{c|rrrr}
 33&688299579&701446495&636990756&320000000\\
 34&700000001&710781062&647728491&307700000
 \end{array}
$$
in $V'$. Read the initial six caps in $W'$ as numerator-denominator pairs and replace the third by d in every row. Take [U, Integer certificates] at $r=7$: the five scalar equations, the excess over f, the constant 1, mixed weights and projections, moves, self test, self weights and square projections, mixed matrices, removal matrices and the three cubic groups. As in [H] use Z for the last self input. The one-pair sandwiches use the three indicated moves of one pair.

For $x>0$ append (5) at shifts zero and $.9$ in order. In all cases append $S'-s_0$ if $s_0>0$, then $\Delta-\alpha$ if $\alpha>0$. In forming $S'$ use the shared cubic generators as in [H,D], with $D=R_2(A_2)-I+\Gamma(R_1(A_0)+R_1(A_1))$ by the norming equations, and subtract $496p$ from the trace square.

Multiply the entries of $Y'$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are free; use the remaining entries as lower triangles by rows with reflection for the trace product. Both calculations verify 21752 multipliers with 6065 positive definite blocks, 10304 positive pivots and 3078 exact cancellations including constants. Thus a strictly positive contribution from the constant 1 plus nonnegative terms vanishes, impossible. This proves that the common paired trial attains the maximum and all maximizing triples are simultaneously paired, as required.

# Reproduction

Keep previous programs in this directory and both data files compressed. Use Python 3.10+ with assertions enabled. The gmpy2 library is optional for speed.

~~~sh
python3 -B verifyjoint68.py
python3 -B replayjoint68.py
python3 -B checkjoint68.py
~~~

The controls compare each polynomial coefficient and eight direct grouped projections over 1557 and 1600 tuples per frequency. They compare 43884 matrix entries after rescaling and the lowering Grams at six points determining all quadratic coefficients. They also test 18515 paired entries with ordinary caps, 729 determinant moves, 270 cap differences, 23 shifted, two square-trace and 23 purity rows. Both programs reject the altered data: 336 plane, 108 coverage and 54 multiplier rejections in total. All proof checks are exact.

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/complete30.pdf).
* [P] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/unequal32.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/sharp14.pdf).
* [N] [The 14/18 split at 60 and 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/nine62.pdf).
* [T] [A coupled phase bound and Yang pairing in 72 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/tilt72.pdf).
* [H] [Two outside pairs and Yang pairing in 70 orbitals](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/harmonic70.pdf).
* [D] [A joint particle and hole bound and Yang pairing at half filling](https://github.com/DelicateNorman/pc-90157/blob/6f4d55b68d132036d6838a504f4515c94f636c8c/dual64.pdf).
