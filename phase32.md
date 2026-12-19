---
title: "Common phases and the one-body correction: Yang pairing for 32 fermions from 96 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

For a complex unit $32$-form $Z$ on $2m$ orbitals, write $R_h(Z)=Z[h]Z[h]^*$, where $Z[h]_{I,J}=\langle e_I\wedge e_J,Z\rangle$, $|I|=h$, $|J|=32-h$. We use the orthonormal increasing determinant basis and inner product linear in the second entry. Thus $\operatorname{Tr}R_h(Z)=\binom{32}h$, as in [Q].

**Theorem.** For every $m\ge48$ and $1\le r\le15$,
$$
 \max_{\|Z\|=1}\lambda_{\max}(R_{2r}(Z))
  =\binom{16}r\binom{m-16+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized sixteenth power of $\sum_{j=1}^m e_{2j-1}\wedge e_{2j}$, up to orbital unitaries and phase. There is no restriction on the competitors.

We establish $m=48$. Combined with [W] for $m\ge49$ and [T] for $17\le m\le27$, this leaves $28\le m\le47$ for the all-cut assertion at 32 particles. The general question is open.

We need two improvements over [W]. First, give the outside pairs a **common phase**, testing correlations between different outside particle counts. Second, use one-body information twice: to bound the total spectral excess and to center a cubic trace test at a matrix rather than a scalar.

# The leading pair eigenvalue

Fix $m=48$ throughout. Write
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad \mu=16/m=1/3,\quad
 \Delta=\operatorname{Tr}(\rho-\mu I)^2=\operatorname{Tr}\rho^2-512/m,
 \quad d(h)=11-h/2304 .
$$
If the absolute overlap with the normalized sixteenth pairing power is at most $\eta$ in every orbital basis, we claim
$$
 \Delta\le\gamma\quad\Longrightarrow\quad\lambda_{\max}(D)< d(h) \tag{1}
$$
for $\eta=0.600391072$ with $(h,\gamma)=(505,0.350),(540,0.235)$, and for $\eta=1/3$ with the eight pairs in the table below. All decimals here are exact.

Suppose $\lambda=\lambda_{\max}(D)\ge d=d(h)$ and $\Delta\le\gamma$. As in [W] take a unit eigenvector in canonical form [Q],
$$
 g=\sum_{i=1}^{48} a_i P_i,\qquad P_i=e_{2i-1}\wedge e_{2i},\qquad
 a_1\ge\cdots\ge a_{48}\ge0,\qquad S_n=\sum_{i\le n}a_i,\quad T=S_{48}.
$$
With $p_i$ the mean occupation of the two orbitals in pair $i$, we have
$$
 \sum p_i=16,\quad \sum (p_i-\mu)^2\le\Delta/2,\quad
 T^2\le L=(480+48\eta^2)/d .
$$
Indeed average the diagonal entries in pairs and test $D$ on $\sum P_i$. Its squared removal factors at the top two levels are 528 and 480 by primitive decomposition [W]. The top value occurs only on the paired line.

## The two cases with the larger overlap

Take $x=\sum a_i p_i$ and $z=\sum a_i^2p_i$. The complementary argument [A, test III] and centered Cauchy give
$$
 d\le16-15z,\quad d\le Tx-x^2+z,\quad
 x\le T/3+\sqrt{(\gamma/2)(1-T^2/48)}.
$$
Here are two independent rational comparisons:
$$
\begin{array}{r|r|r|r|r|r}
 h&\gamma&x_*&s&t&x'\\\hline
 505&0.350&2.3471&6.79180&0.0826&2.347\\
 540&0.235&2.3343&6.79659&0.0665&2.333
\end{array}
$$
Put $V=\gamma/2$. The last bound is increasing up to $\sqrt L$ since $L/48<256/(256+48V)$, and at that point is less than $x_*<\sqrt L/2$. But $x_*(\sqrt L-x_*)+(16-d)/15<d$. The second comparison uses $\sqrt L<s$ and replaces the root in the bound on $x$ by $[t+V(1-T^2/48)/t]/2$. Since $16t>Vs$, the resulting bound increases through $s$, where it is below $x'<s/2$. Check $x'(s-x')<16(d-1)/15$. This proves (1) for these two cases.

## The eight cases at $\eta=1/3$

Start with [M, (2)] and [O,W]. With $\tau=1-2/(m-15)=31/33$ and $1\le n<48$, put
$$
 f_d(p)=\frac{(p+\tau d)p(1-p)}{d^2[\tau+(1-\tau)p]-(2d-1)p^2},
 \quad P=\min\left\{\frac{16}n,\mu+\frac1n\sqrt{\frac{\gamma n(m-n)}{2m}}\right\}.
$$
We have $a_i^2\le f_d(p_i)$: the local argument of [M] uses only the eigenvector equation and at most $m-15$ ways to restore a pair among $m-1$ pairs to a 28-particle determinant. The mean of the first $n$ occupations is at most $P$ by centered Cauchy. If $P\le12/25$, verify the increasing majorizing tangent at $P$ as in [W], then average and use Cauchy to get $S_n\le n\sqrt{f_d(P)}$. Otherwise use $S_n\le n/\sqrt{4(d-1)}$ by [B].

## Retaining the phase between outside sectors

For $b=48-n$ from 2 through 9, write $\omega_n=\sum_{i\le n}P_i$ and $\omega'_b=\sum_{i>n}P_i$. In the 15 rows $[b,i,A,B_0,B_1,B_2,W]$ of **price48.json**, take
$$
 y=i/20,\quad \alpha=A/1000,\quad \beta_t=B_t/1000,\quad U=W/10^6 .
$$
Put $\zeta=(4+3\mathrm i)/5$. Let $\Pi_t$ be the **average of the two orthogonal projections** onto the normalized sixteenth powers of $\omega_n+\zeta^{\pm t}\omega'_b$. Both powers are in the unitary orbit, so $\langle Z,\Pi_t Z\rangle\le\eta^2$. Write $N=\binom{48}{16}$.

We also use $E$ of [W]. On outside degree $2l$ for $l\in\{0,1,b\}$ take $\binom n{16-l}/N$ times the projection onto the active paired line of half-degree $16-l$, tensored with the outside identity. Set $E=0$ elsewhere. We have $\langle Z,EZ\rangle\le\eta^2$. Indeed put the outside two-form obtained by projecting onto the active line in canonical form, then average independent signs of the new outside pairs in the full normalized pairing power. Distinct outside subsets no longer interfere. The endpoint sectors and the projected two-form are all retained. This works also for $b=9$; the two outside endpoint spaces are one-dimensional and all required active powers exist. This rotation is used only for $E$, which is independent of the outside basis.

Let $K$ denote removal by $\omega_n+y\omega'_b$ followed by multiplication by that form. In the original basis of $g$ verify
$$
 [U-(\alpha+\textstyle\sum_t\beta_t)\eta^2]I-K+\alpha E+\sum_t\beta_t\Pi_t\succ0 . \tag{2}
$$
As the prices are nonnegative, testing on $Z$ and retaining the top mode of $D$ gives
$d[(1-y)S_n+yT]^2\le\langle Z,KZ\rangle\le U$.

Use the product of the active and outside primitive strings of [W]. Explicitly take degrees $0\le u\le32$, $0\le v\le b$, with $R=(32-u-v)/2$ a nonnegative integer. For $0\le j\le\min(R,b-v)$ use divided powers with $R-j$ active and $j$ outside raises. Since $n\ge39$ and $u+R\le32$ all fit. For unit primitive vectors the squared norms are
$$
 M_j=\binom{n-u}{R-j}\binom{b-v}j.
$$
In the quadratic form on these vectors the identity has diagonal $M_j$ and the nonzero entries of $E$ are $M_j\binom n{R-j}/N$ for $u=0$, $2j+v\in\{0,2,2b\}$. The tridiagonal entries of $K$ are
$$
 K_{jj}=M_j[(R-j)(n-u-R+j+1)+y^2j(b-v-j+1)],\quad
 K_{j,j+1}=yM_j(R-j)(b-v-j).
$$
Only $u=v=0$ sees the projections $\Pi_t$. By expanding each power their entries are
$$
 (\Pi_t)_{jk}=M_j M_k\,\operatorname{Re}(\zeta^{t(j-k)})/N .
$$
Thus we need exactly the cosine coefficients, without an assumption that $Z$ is real. Multiply (2) by $10^6\cdot48^2 N\cdot5^{2b}$. Compute $c_j=5^j\operatorname{Re}(\zeta^j)$ from $c_0=1,c_1=4,c_j=8c_{j-1}-25c_{j-2}$. Check all pivots by integer elimination. Independently form the Gram of the lowered divided powers as in [W], use integer powers of $4+3\mathrm i$ and eliminate from the other end. Both calculations give 1353 blocks and 4576 positive pivots, without counting primitive multiplicities.


# Comparing the partial sums on an interval

By the equal-pair test, $0\le T\le\sqrt L$. For each $1\le n<48$ take the horizontal upper bound from the initial estimate and, for each matching row of (2), the line
$$
 S_n\le\frac{\sqrt{U/d}-yT}{1-y}.
$$
Take also $S_0=0$, $S_{48}=T$. At each $n$ let $U_n(T)$ be the minimum of the bounds at indices **at least** $n$; this is valid because the sums increase. We construct nonnegative decreasing $v_i$ whose partial sums dominate $U_n(T)$, with squared norm strictly below one. This is impossible, since with $a_{49}=0$,
$$
 1=\sum_{i=1}^{48}(a_i-a_{i+1})S_i\le\sum_{i=1}^{48}a_i v_i
 \le\sqrt{\sum_{i=1}^{48}v_i^2}.
$$
The following table gives upper bounds on $\sum v_i^2$, rounded up to nine decimals. All calculations after choosing the data use rational arithmetic.

$$
\begin{array}{r|r|r|r|r|r}
 h&\gamma&\text{points}&\text{interpolation}&\text{cells}&\text{interval bound}\\\hline
 1080&1.000&216&0.998886394&11&0.999852852\\
 1150&0.550&210&0.997818551&10&0.999549916\\
 1200&0.440&206&0.998687783&11&0.999442214\\
 1240&0.360&206&0.999501010&15&0.999879479\\
 1260&0.300&206&0.999640570&16&0.999877340\\
 1275&0.250&206&0.999652026&16&0.999974397\\
 1290&0.200&206&0.999713846&18&0.999913413\\
 1300&0.140&206&0.999505937&15&0.999985145
\end{array}
$$

For precision $D_0$ replace each root $\sqrt x$ by $(1+\lfloor D_0\sqrt x\rfloor)/D_0$, including the upper endpoint for $T$. For the crude estimate round $\sqrt{1/[4(d-1)]}$ up. In each calculation the positive denominator of $f_d$ follows by concavity and endpoint values.

**Interpolation.** Use $D_0=10^{10}$. Check the tangent slope at each applicable $P$. Multiplying the tangent difference by the denominator gives a polynomial of degree at most three with a double root at $P$ and positive values at 0 and 1, verified directly. Hence it is nonnegative on the entire interval. For $T$ use both endpoints and **all** intersections of nonparallel lines in range, including different indices, horizontal bounds and the line $T$ itself. On every consecutive span all $U_n$ are affine. At each point start with differences of the $U_n$ and merge successive blocks with increasing averages until none remain. Repeat each average over its block. Check order, nonnegativity and all prefix inequalities. Linearly interpolating these vectors preserves the required inequalities, and convexity bounds the squared norm by the larger endpoint value.

**Independent interval test.** Use $D_0=2^{42}$ and move the factors $1/n$ in $P$ and $n$ in the initial estimate inside the respective roots. As in [O], verify $f_d'(12/25)>0$ and strict concavity on $[0,1]$: the numerator of $-f_d''$ over the cubed denominator has degree at most five; substitute $p=u/(1+u)$, multiply by $(1+u)^5$ and interpolate at $0,\ldots,5$, obtaining positive coefficients. On a closed cell $[a,b]$ use the decreasing lines at $a$ (round up to the grid) and bound the total by $b$. After taking the suffix minima, start at index zero and repeatedly take the largest secant slope to a later point, reaching the furthest maximizing point. Check the resulting slopes and all intermediate sums. Accept the cell if the squared norm is below $0.99999$; otherwise split at the midpoint rounded down to the grid, including this point on both sides. The finite cell counts above certify termination. This finishes (1).

# The excess above a cutoff

Suppose $D\preceq dI$. We need
$$
 \sum_j(\lambda_j(D)-x)_+\le d-x. \tag{3}
$$
For the cases with no upper endpoint on $\Delta$, use the polynomial test [T, Excess at degree 32] with $m=48$; the first verifier checks coefficients in powers of $s-2$, the second checks the integers $2\le s\le496/x$. For all cases having an upper endpoint $\gamma$ we give a stronger calculation, using $\Delta\le\gamma$. We combine the restoring count of [G] with the one-orbital removal of [T, Weighted recursions].

If (3) fails, there are $s\ge2$ orthonormal eigenmodes $g_j$ above $x>1$, with sum of eigenvalues greater than $d+(s-1)x$. Their number is at most $496/x$ by the trace. Define
$$
 E=\sum_j R_1(g_j),\qquad e=\frac1{4(d-1)}+\frac{s-1}{4(x-1)} .
$$
Here the letter $E$ refers only to this one-body operator. We have $E\preceq eI$ by [B]: sum the decreasing upper chord of $1/[4(t-1)]$ on $[x,d]$. Since $\operatorname{Tr}E=2s$, $\operatorname{Tr}E^2\le2se$, centered Cauchy gives
$$
 \operatorname{Tr}E\rho\le \frac{2s}3+\sqrt{\gamma(2se-s^2/24)}. \tag{4}
$$

For a form $V$ of degree $p=31$ or $32$, let $V_I$ denote the result of an ordered word of pair removals $L_j=\iota_{g_j}$. Let $\Gamma$ be the sum of the one-body action over occupied orbitals. Write
$$
 T_i(V)=\sum_{|I|=i}\|V_I\|^2,\quad
 E_i(V)=\sum_{|I|=i}\langle V_I,\Gamma(E)V_I\rangle,\quad
 b_i=1-\frac{2(i+1)}{i(33+i)} .
$$
We claim for $1\le i\le\lfloor p/2\rfloor$,
$$
 T_i^2\le T_{i-1}(T_i+b_i T_{i+1}+E_i/i). \tag{5}
$$
For clarity, put $G_j=g_j[1]$ in split notation and
$$
 C_i=\sum_{|I|=i-1}\sum_{j,k}
 \langle L_j V_I,\Gamma(G_k G_j^*)L_k V_I\rangle .
$$
Cauchy applied to the lists of $V_I$ and $(\sum_j L_j^*L_j)V_I$ at length $i-1$ yields $T_i^2\le T_{i-1}(T_i+T_{i+1}-C_i)$ by the commutator $[L_j,L_k^*]=\delta_{jk}I-\Gamma(G_kG_j^*)$ and commutativity of even removals.

For a two-form $u$, on degree $p-2i$ one has
$$
 \|\iota_u Y\|^2\le\tfrac12(33+i)\langle Y,\Gamma(R_1(u))Y\rangle .
$$
Indeed the output meets at least $\lceil(p-2i-2)/2\rceil=15-i$ canonical pairs for either degree, so at most $33+i$ pairs can be restored. Apply Cauchy to each output; the one-body term counts squared weights on whole pairs twice and on singles once. At a terminal degree with no output the inequality is automatic.

Take $u=\sum z_j g_j$ for independent standard complex Gaussians, $Y=\iota_u^i V$. The two expectations, before multiplying by $(33+i)/2$, are $(i+1)!\,T_{i+1}$ and $i!\,(E_i+i C_i)$ by matching conjugate and unconjugated indices [G]. In the latter, the marked factors from $R_1(u)$ match together in $i!$ permutations; they match into opposite words in $i^2(i-1)!$ permutations. This proves (5) for both particle parities, including the mixed terms.

## The recursion

On degree 31 put $B_{16}=0$ and descend from 15 to 1 with
$$
 B_i=1+b_i B_{i+1}+(31-2i)e/i .
$$
Then $T_i(V)\le B_i T_{i-1}(V)$ by (5), dividing by $T_i$ when nonzero and using $E_i\le (31-2i)e T_i$ through $i=15$. This also holds at $i=16$ since the output is zero. Diagonalize $E$ with eigenvectors $v_k$ and eigenvalues $e_k$. Since orbital removal commutes with all pair removals,
$$
 E_i(Z)=\sum_k e_k T_i(\iota_{v_k}Z)\le B_i E_{i-1}(Z).
$$
This is the reason for using the odd degree as well.

Now set $t_1=d+(s-1)x$, $z_0$ equal to the right side of (4) with the root rounded up, and iterate at degree 32:
$$
 z_i=\min\{(32-2i)e,B_i z_{i-1}/t_i\},\qquad
 t_{i+1}=(t_i-1-z_i/i)/b_i,\qquad 1\le i\le16 .
$$
Check $t_{i+1}>0$ at every step. Indeed $T_0(Z)=1$, $T_1(Z)>t_1$. Given $T_i/T_{i-1}\ge t_i>0$, we get $E_i/T_i\le z_i$ and (5) gives $T_{i+1}/T_i\ge t_{i+1}$. This contradicts $T_{17}=0$. We may round $z_i$ up and $t_{i+1}$ down.

Both calculations check all 1247 counts across the ten bounded cases below. The first uses root precision $10^{10}$, exact $z_i$ and truncation of each next positive $t$ to ten decimal places. The replay expands $B_i$ into the sum of $1+(31-2j)e/j$ for $i\le j\le15$ weighted by $\prod_{l=i}^{j-1} b_l$, and uses the $2^{42}$ grid for the root, each $z_i/i$ (up) and each next $t$ (down).

# Centering at a one-body lift

Put $p=240/(48\cdot47)=5/47$, $J=\Gamma(\rho-\mu I)/2$ on two-forms, and $F_a=D-pI-aJ$. In every case take $a=t=0$. Where specified, **also** use $a=0.66$ and the indicated $t$. We claim
$$
 (d-p+a t)^2(d-x)-\operatorname{Tr}\big[F_a^2(D-xI)\big]\ge0. \tag{6}
$$
Here $F_a$ need not commute with $D$. Take a unit eigenvector $v$ of $D$ at $\lambda>x$. By the same restoring count, now with 33 choices on removal from degree 32,
$$
 \langle v,Jv\rangle=\tfrac12\operatorname{Tr}(R_1(v)\rho)-1/3
 \ge\lambda/33-1/3 .
$$
Since the square of a mean of two real numbers is at most the mean square, diagonalizing $\rho$ gives
$$
 \langle v,J^2v\rangle\le\tfrac12\operatorname{Tr}\big[R_1(v)(\rho-\mu I)^2\big]
 \le\frac{\Delta}{8(x-1)} .
$$
The last step is [B]. Also $\|J\|\le2/3$ by the orbital occupation bound. Use $u=\min\{4/9,\gamma/[8(x-1)]\}$ or $4/9$ without an upper purity endpoint. Consequently
$$
 \|F_a v\|^2\le(\lambda-p)^2+2a(\lambda-p)(11-\lambda)/33+a^2 u\le(d-p+a t)^2 .
$$
Indeed the middle expression increases through $d\le11$ since $x>p$ and $a<33$. The last inequality is checked at $d$. For the extra cases the independent check even drops the positive $a^2t^2$ on the right (using just the purity estimate for $u$ where available). Sum in an eigenbasis of $D$, discard nonpositive contributions from $\lambda\le x$ and apply (3). This proves (6).

# Full comparison at $m=48$

As in [S,F], take half-degrees $j=(r,16-r,m-16)$ and the maximal squared volume $F$ over triples of unit inputs $A_i$ of these half-degrees. For fixed $A_2$ the maximum over $A_0,A_1$ is the top squared singular value for $Z=*A_2$ with signed conjugate complementation. Write $f$ for the paired trial, the right side of the theorem. A paired $Z$ gives largest value exactly $f$ [S].

Use transposition and the known two-, four- and six-particle results cited in [T]. Take any $4\le r\le8$ maximizing $F/f$ among these five cuts. If some nonpaired $Z$ maximizes there, keep it fixed. At $r=8$ choose equal first inputs by symmetric bilinear polarization as in [S]. This still gives an unrestricted maximizing triple for the same $Z$.

At the middle cut, [F, (1)] applies with $k=8$ and $48=6k$. Thus the respective absolute paired overlaps are bounded by $2/3,2/3,1/3$ in every orbital basis. By complementing the last input, $Z$ satisfies the hypothesis on the overlap in (1). At the other cuts use the sum-of-overlaps argument of [A] as in [T]; in particular at $r=7$ the bound $0.600391072$ holds on the last overlap, also for $Z$ by complementation. Use [A]'s tests I, II, III to check the initial caps on $D_i=R_2(*A_i)$ and $U_i=R_2(A_i)$. In particular $D=D_2$.

Write $d_0$ for the initial cap on $D$. Use the following cases and **final** caps $d$ on $D$, with shared endpoints included. Here $x$ is the spectral cutoff and a dash in the last column means no extra row in (6).
$$
 \begin{array}{c|c|c|c|c|c}
 r&\text{case}&\Delta&d&x&t\text{ for }a=0.66\\\hline
 4,5,6&-&\text{all}&d_0&4.9&-\\
 7&\mathrm P&[0.350,\infty)&d_0&4.9&0.0225\\
 7&\mathrm Q&[0.235,0.350]&d(505)&3.8&0.011\\
 7&\mathrm R&[0,0.235]&d(540)&3.8&0.011\\
 8&\mathrm A&[1.000,\infty)&d_0&5&-\\
 8&\mathrm B&[0.550,1.000]&d(1080)&4.2&0.0225\\
 8&\mathrm C&[0.440,0.550]&d(1150)&4.1&0.0225\\
 8&\mathrm D&[0.360,0.440]&d(1200)&4&0.0225\\
 8&\mathrm E&[0.300,0.360]&d(1240)&4&0.0225\\
 8&\mathrm F&[0.250,0.300]&d(1260)&3.9&0.0225\\
 8&\mathrm G&[0.200,0.250]&d(1275)&3.9&0.0225\\
 8&\mathrm H&[0.140,0.200]&d(1290)&3.9&0.0225\\
 8&\mathrm I&[0,0.140]&d(1300)&3.8&0.0225
 \end{array}
$$
The caps in Q, R and B through I follow from (1). A positive lower endpoint $\alpha$ gives the additional scalar
$$
 \operatorname{Tr}R_1(Z)^2-512/48-\alpha\ge0 . \tag{7}
$$
No purity restriction is imposed on the triples attaining the other cuts.

Take the finite rows of [T] with the middle-cut equality of [S], in the order in [S]. Specifically $T_{16}(0,1)-1=0$ immediately follows $F-f$ and $1$ at $r=8$. Comparisons between short positions are justified by maximality of the ratio (or solved cuts). A transfer of $l>0$ pairs to the last position leaves a short sum $16-l\le15$ covered by [C]. Use the self-product bound on input 0 only for $r<8$. Keep the move factors and use the final $d$ in the matrix rows involving the cap on $D$. Finish with (6) at zero, then the additional (6) wherever indicated, then (7) whenever the lower endpoint is positive.

# Data and verification

Read **phase32.jsonl.gz** as lines $[b,r,m,e,V,W,D',J,Y']$. First take $r=4,5,6$ with dash label $b$, then $r=7$ in order P, Q, R and $r=8$ in order A through I. Use $x=e/10$.

* At $r<8$, $V/10^9$ gives $\sigma,\eta_0,\eta_1,\eta_2$ as in [S]. At $r=8$, use $V=(0,32,32,16)$ with denominator 48 and unused first entry. The pairs $W$ give numerators and denominators of the **initial** bounds on $D_0,D_1,D_2,U_0,U_1,U_2$, in order.
* Take integer multipliers from $Y'$, multiplying the entries outside the zero-based index set $J$ by $D'>0$. The first five multiply equations and are unrestricted. Read lower triangles by rows, reflect and pair by trace, with off-diagonals counted twice. Check positive definiteness by integer elimination (including positivity on scalar rows), then exact cancellation of every coefficient including the constant.

Counts per record:
$$
 \begin{array}{c|c|r|r|r|r}
 r&\text{case}&|Y'|&\text{blocks}&\text{pivots}&\text{coordinates}\\\hline
 4&-&807&212&374&108\\
 5&-&813&216&378&110\\
 6&-&819&220&382&112\\
 7&\text{P and Q (each)}&827&226&388&114\\
 7&\mathrm R&826&225&387&114\\
 8&\text{A and I (each)}&832&229&391&116\\
 8&\text{B through H (each)}&833&230&392&116
 \end{array}
$$
In total there are 12414 multipliers, 3393 positive definite blocks, 5823 positive pivots and 1716 zero coordinates, separate from (2). The search used numerical semidefinite optimization with rational correction; only exact checks are needed to use these certificates.

The identities are impossible for a nonpaired maximum since the scalar $1$ contributes strictly positively and the other contributions are zero or nonnegative. A maximal ratio greater than one would require a nonpaired maximizing $Z$. Hence the largest ratio equals one; all five ratios equal one by the trial. Now each cut can be selected, which also proves the equality assertion.

## Reproduction and controls

Use Python 3.10+ with assertions enabled. Keep earlier scripts beside the new files for imports and keep the data compressed. The transfer calculation optionally uses gmpy2.

~~~sh
python3 -B verifyphase32.py
python3 -B replayphase32.py
python3 -B checkphase32.py
python3 -B checkphasewords32.py
~~~

The raw calculation uses **phasebound32.py**, the replay **replayphasebound32.py**. For the raw spectral rows the generator of [S] is first called at a safe auxiliary cutoff $5.5$; discard its last row. With $L_j=\Gamma(R_1(A_j))/2$, norming gives $L_0+L_1=\Gamma(\rho)/2$ and $D=U_2-I+2L_0+2L_1$. Thus $F_a$ has coefficients $(0,0,0,1,2-a,2-a)$ on the six centered columns of [T] (the first column is the identity). Indeed the constant left from centering is zero since
$\binom{32}2/\binom{48}2-1+2/3=p$.
To form the trace against $xI-D$ combine the three sandwiches against $U_2,dI-D,u_2I-U_2$ with weights $(x-d)/u_2,1,(x-d)/u_2$, where $u_2$ is the initial upper bound on $U_2$. Use each lower-triangle coefficient once in this quadratic evaluation, since [T]'s row list doubles off-diagonal entries. The replay forms (6) directly in complementary cubic coordinates, using transfer weights for the rest, including the one-body purity in (7) as in [W]. It tests the multipliers by elimination from the opposite corner.

The controls check 12393 paired entries at ordinary caps (without the 11 extra spectral rows and 10 purity rows), 420 determinant move comparisons, 120 high-precision differences for the initial caps and 344 rejections of corrupted data. On disjoint determinant inputs, the 11 shifted rows also agree with diagonal evaluation by the number of orbitals in the support of $Z$. The 30 boundary tests use [W]'s superposition with a determinant with 32 singles, at each threshold and on either side. Other tests include ten complex examples of the local bound, 39 small divided powers, 1023 sign patterns and 90 rejections involving prices. The final program checks both phase signs on complex coefficients, tests the removal inequalities and orbital decomposition on forms of degrees five and six with nonzero cross terms, and verifies that both recursions reject replacing the last cutoff by 3.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [A] [Pair caps and the complementary occupation estimate](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/six231.pdf).

* [C] [Every even cut through thirty fermions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/complete30.pdf).

* [T] [Thirty-two fermions: the maximum comparison, weighted recurrence and polynomial row definitions](https://github.com/DelicateNorman/pc-90157/blob/bf2d7559412083843a6d0c523a5e6a04b9620a74/thirtytwo.pdf).

* [B] [Bound on the coefficients of a two-body mode](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/close56.pdf).

* [S] [Polarization and the finite certificates at 108 and 110 orbitals](https://github.com/DelicateNorman/pc-90157/blob/7848084b8c7619170bca7bf23582537b0994db6d/same32.pdf).

* [F] [Paired overlap on two frames and the threshold of 104 orbitals](https://github.com/DelicateNorman/pc-90157/blob/75f8df4a4c4ce7e90dc836559ec8fa8e7e7761fc/frame32.pdf).

* [M] [Local occupation and partial sums at 102 orbitals](https://github.com/DelicateNorman/pc-90157/blob/2683f3ac4e2580cc5a5c2c89a564aaeb380293c9/major32.pdf).
* [O] [Projection on outside degree two and the threshold of 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/4607e0fc16866db26ceaf33a996da894a4e8df34/outer32.pdf).

* [G] [Simultaneous pair removals](https://github.com/DelicateNorman/pc-90157/blob/cdf7392c06aeb3c46c96ef44e18dc8957528c737/spectrum.pdf).

* [W] [Two weights and the threshold of 98 orbitals](https://github.com/DelicateNorman/pc-90157/blob/15dbfa0c5cea6b110edb1e01138febb9e3271f3e/blend32.pdf).
