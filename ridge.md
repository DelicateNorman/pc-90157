---
title: "Rigidity of Yang pairing at six particles and beyond"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Results

Let $r,k,l$ be positive integers with $m=r+k+l$. Use the ordinary exterior product on $\mathbb C^{2m}$ and orthonormal increasing determinants. Maximize $|[X Y Z]|^2$ over arbitrary complex unit forms of half-degrees $r,l,k$, respectively; brackets denote the top coefficient. Write
$$
 f=f(r,k,l)=\binom{r+k}r\binom{r+l}r\bigg/\binom mr,\qquad
 P_j=\frac{\omega^j}{j!\sqrt{\binom mj}},\qquad
 \omega=\sum_{s=1}^m e_{2s-1}e_{2s}.
$$
The trial $(P_r,P_l,P_k)$ has value $f$ by counting. All permutations give equivalent problems. Say **paired equality** if the maximum equals $f$ and all maximizing triples are the indicated powers in a common orthonormal basis, up to separate phases.

**Theorem 1.** Paired equality holds throughout the following ranges:

* $r=3$ with **arbitrary** $k,l$.
* $r=4$ with $m\le50$, or $\min(k,l)\le5$, or $k=l$, or $(k,l)$ in any of the 23 quadrants of [B, (2)] in either order, in particular $k,l\ge37$.

These are equality classifications. We use the sharp values from [S,B,F] as inputs. We do not assert a bound here for every remaining eight-particle cut.

**Theorem 2.** For arbitrary $r$ let
$$
 c_r=\max_{1\le h\le 2r} h^2(2r+1-h).
$$
The maximum equals $f$ if
$$
 l>r,\qquad \varepsilon=c_r\left(\frac{1}{2k}+\frac{1}{2(l-r)}\right)\le\frac16. \tag{1}
$$
If (1) holds also with $k,l$ interchanged, there is paired equality. In particular $k,l\ge6c_r+r$ suffice. The corresponding size condition in [D, Theorem 1] used $1/64$ for the value. Its entire range has paired equality here: it implies $k,l\ge32c_r$ and $c_r\ge4r^2$.

For the state formulation let $n=r+l$ and $k=m-n$. With inner product linear in the second entry let $A[h]_{I,J}=\langle e_I e_J,A\rangle$ at $|I|=h, |I|+|J|=\deg A$, and $R_h(A)=A[h]A[h]^*$. In the stated ranges, at trace $\binom{2n}{2r}$ the sharp largest eigenvalue of $R_{2r}$ on unit $2n$-forms is then $f=\binom nr\binom{m-n+r}r/\binom mr$. In the paired equality ranges, only $P_n$ up to phase and change of basis attains it. Indeed, at fixed $Z$ the maximum over the first two slots is the squared largest singular value of the split of $*Z$, where $*$ denotes signed conjugate complementation. Also $*P_k$ is $P_{m-k}$ up to phase. The unrestricted conjecture [R] is not settled.

# Rigidity from mixed traces

Use $a=2r$, $b=2l$, $c=2k$, $N=2m$. Suppose the maximum is $f$. A maximizing triple can be phased so the volume is $\sqrt f$. Then
$$
 XY=\sqrt f\, *Z,\quad XZ=\sqrt f\, *Y,\quad YZ=\sqrt f\, *X ,
$$
since each linear functional norms the remaining slot. We prove a criterion using
$$
 T_i(X,Y)=\operatorname{Tr} R_i(X)R_i(Y),\qquad
 S_j(Y,X)=\sum_i(-1)^i\binom{a-i}j T_i(X,Y).
$$
Use $T_0=1$ and sum up to the smaller degree. By the squared product and removal formulas [D,A],
$$
 \sum_{|I|=j}\|(\iota_{e_I}X)Y\|^2=S_j(Y,X),\qquad S_0(Y,X)=f,
$$
where $\iota_g$ is adjoint to multiplication by $g$. The same conventions apply to the other positions.

**Lemma.** If the lists $T_i(X,Y)$ and $T_i(X,Z)$ both agree with those of the paired trial, the triple is simultaneously paired.

## One removal forces a relation at two

Write $\partial_i=\iota_{e_i}$ and $L=XY$. Then for every $i$,
$$
 (\partial_i X)Y=\frac a{a+b}\partial_i L,\qquad
 X(\partial_i Y)=\frac b{a+b}\partial_i L . \tag{2}
$$
Indeed $\sum_i\|(\partial_i X)Y\|^2=S_1(Y,X)$, and
$\sum_i\langle \partial_i L,(\partial_i X)Y\rangle=a\|L\|^2$
by moving each derivative to a creation and counting degree. Hence the sum of squared differences in the first identity is $S_1(Y,X)-a^2 f/(a+b)$. This is zero on the paired powers by the derivation rule, so zero here. The other identity follows by subtraction.

For $h=1,2$ on $h$-forms $g$ use the conjugate-linear maps
$$
 Wg=\iota_g(*Z),\qquad B_Xg=(\iota_g X)Y/\sqrt f,\qquad
 B_Yg=X(\iota_gY)/\sqrt f .
$$
For another $h$-form $t$, norming gives
$$
 \langle Wg,B_Xt\rangle
 =\langle *Z,g(\iota_t X)Y\rangle/\sqrt f
 =\langle X,g(\iota_t X)\rangle=\langle t,R_h(X)g\rangle
$$
and similarly for $Y$ (moving past $X$ has even sign); the pairing with $Wt$ uses $R_h(*Z)$. Thus (2) gives
$$
 R_1(X)/a=R_1(Y)/b=R_1(*Z)/(a+b).
$$
Applying (2) to $X,Z$ also, all three one-body matrices divided by their degrees agree. They equal $I/N$ since $R_1(*Z)=I-R_1(Z)$ by the creation-removal anticommutator.

Now apply $\partial_j$ to the first identity of (2) and $\partial_i$ to the second with index $j$. Add: the two cross terms cancel because $\partial_i X$ has odd degree. Since $\partial_i\partial_j=-\partial_j\partial_i$, we obtain
$$
 B_X-B_Y=\frac{a-b}{a+b}W\qquad(h=2). \tag{3}
$$
This was computed on $g=e_i e_j$ and extends by conjugate linearity. Pairing with $Wg$ as above gives
$$
 R_2(X)-R_2(Y)=\frac{a-b}{a+b}R_2(*Z).
$$

Write $H_X,H_Y,H_Z$ for the traceless parts of the three two-body matrices. The traceless part of $R_2(*Z)$ is $H_Z$: moving two creations across two removals gives $I$ minus the sum of the two one-body actions of $R_1(Z)$ plus $R_2(Z)$ [A, Shared cubics]. The first two terms are scalar. Thus, including the equation from $X,Z$,
$$
 H_X-H_Y=\frac{a-b}{a+b}H_Z,\qquad
 H_X-H_Z=\frac{a-c}{a+c}H_Y .
$$
Their scalar coefficient rows are independent (the last two ratios have absolute value strictly below one). The positive triple $a(N-a),b(N-b),c(N-c)$ solves the scalar system. Consequently $H_X,H_Y,H_Z$ are these three multiples of a single traceless Hermitian matrix. Its squared Hilbert–Schmidt norm is determined by $T_2(X,Y)$, since
$$
 \operatorname{Tr}H_X H_Y=T_2(X,Y)-\binom a2\binom b2/\binom N2 .
$$
The paired trial obeys the same equations. Hence **all** trace products on $R_2(X),R_2(Y),R_2(*Z)$ are those of the paired trial. This uses the known traces, including $\binom{a+b}2$ for the last matrix.

## Forcing the Yang two-particle equality

Put $p=r+l$, $s=\binom r2/\binom p2$, and $J=B_X-sW$ at order two. In coefficients write $Wg=W_0\bar g$, $Jg=J_0\bar g$. Then
$$
 \begin{aligned}
 \|J_0\|_{\rm HS}^2 &= S_2(Y,X)/f -2s\binom a2+s^2\binom{a+b}2 ,\\
 W_0^*J_0 &= \big(R_2(X)-sR_2(*Z)\big)^t .
 \end{aligned} \tag{4}
$$
The first formula uses the sum of the diagonal pairings, the second the full pairing above. Thus the squared Hilbert–Schmidt norms of both matrices on the left match those of the paired trial. The first is nonzero, since $\operatorname{Tr}W_0^*J_0=\binom a2-s\binom{a+b}2=r l/(p-1)>0$.

We verify that the paired trial saturates the operator norm estimate on (4). Write $E_t=\omega^t/t!$ with $E_t=0$ at negative indices. For $i<j$ put $u_i=\partial_i\omega$ and $\omega_{ij}=\partial_j\partial_i\omega$. Then
$$
 \partial_j\partial_i E_t=\omega_{ij} E_{t-1}-u_i u_j E_{t-2}.
$$
For $X=P_r,Y=P_l,*Z=P_p$, the second term in $(\partial_j\partial_i X)Y/\sqrt f$ has relative coefficient $\binom{p-2}{l}/\binom p l=s$ compared with that in $\partial_j\partial_i P_p$, by $E_i E_j=\binom{i+j}i E_{i+j}$. This also holds for $r=1$ with a zero second term. Hence the range of $J_0$ is in the line of $P_{p-1}$. Now $W_0$ sends the unit pair $\omega/\sqrt m$ in these coordinates to $\sqrt\lambda P_{p-1}$, where $\lambda=p(m-p+1)/m$, by counting restored pairs. Multiply the trace-one value $(m-p+1)/(m(2p-1))$ in [R, Theorem 5.5] by $\binom{2p}2$ to obtain $\lambda$. Thus Yang's two-particle theorem says $\|W_0\|_{\rm op}^2\le\lambda$. The line therefore attains this squared norm for $W_0^*$.

Consequently $\|W_0^*J_0\|_{\rm HS}^2=\lambda\|J_0\|_{\rm HS}^2$ on the trial and hence on our maximizer. As $J_0\ne0$, we have $\lambda_{\max}(R_2(*Z))=\|W_0\|_{\rm op}^2=\lambda$. Here $1<p<m$, so [R] gives $*Z=P_p$ in some orthonormal basis up to phase. The other two inputs are then paired in that basis: the split at $2r$ against this power has relative singular factors
$$
 \sqrt{\frac{\binom rh\binom lh}{\binom{m-r}h\binom{m-l}h}}
 \quad(0\le h\le\min(r,l))
$$
on equal primitive levels, by [C, Paired overlap]. Every positive level has factor less than one since $k>0$, and the zero levels are the lines of $P_r,P_l$. This proves the lemma.

# Getting the mixed traces

Let $l>r$. Write $T_i=T_i(X,Y)$, $U_i=T_i(X,*Y)$, $0\le i\le a$. The needed transfer identities are [D, (3)–(5)]:
$$
 \begin{aligned}
 U_h&=\sum_{i=0}^h(-1)^i\binom{a-i}{h-i}T_i,\qquad U_a=\|XY\|^2,\\
 Q_i^{(d)}(V)&=\sum_{h=i}^a\frac{(-1)^{h-i}\binom hi^2}{\binom{2d+i+h+1}{h-i}}V_h,\\
 Q_i^{(k)}(T)&\ge0,\qquad Q_i^{(l-r)}(U)\ge0 .
 \end{aligned} \tag{5}
$$
Both families vanish at every odd $i$ on the paired powers. The second family equals $\binom{2(l-r)+2i}i w_{a-i}(X,Y)$ in the notation of [D]. Thus an identity for $fT_0-U_a$ as a **strictly** positive combination of the $a$ odd rows, together with invertibility of those rows on columns $T_1,\ldots,T_a$, forces the full mixed list of a maximizer to match the paired list: $T_0=1$ fixes the remaining coordinate. Call this the trace conclusion in orientation $(k,l)$. If it holds also in orientation $(l,k)$, the lemma applies.

# A larger uniform range: proof of Theorem 2

We give the improved continuation estimates in detail. We use the scaling of [D] but retain the sign of each parity separately. Put
$$
 \tau=\varepsilon/c_r,\quad \alpha=1/(2k\tau),\quad
 \beta=1/(2(l-r)\tau),\quad
 s_0=1,\qquad
 s_h/s_{h-1}=
 \begin{cases}
 a-h+1 & h\text{ odd},\\
 1/(h^2\tau)&h\text{ even}.
 \end{cases}
$$
Thus $\alpha+\beta=1$. Let $D$ send $T_h/s_h$ to $U_h/s_h$ by (5). For $(d,\theta)=(k,\alpha),(l-r,\beta)$ let $P_\theta$ send $V_h/s_h$ to $Q_{2i+1}^{(d)}(V)/s_{2i+1}$ for $0\le i<r$. Here $P_\theta$ denotes a matrix only in this section. Append the row selecting the last input coordinate to obtain $P_\beta^+$. Seek a combination with coefficients $x_i$ on the rows of $P_\alpha$ and $y_i$ on the rows of $P_\beta^+D$, $y_r=1$, annihilating every column except zero.

Use coordinates $A_i=T_{2i}/s_{2i}, B_i=T_{2i+1}/s_{2i+1}$. The leading matrices replace $D$ by the map with even components $A_i$ and odd components $A_i-B_i$, and $P_\theta$ by the rows $B_i-\theta A_{i+1}$, leaving the appended row unchanged. Thus the leading systems have rows
$$
 B_i-\alpha A_{i+1},\qquad A_i-B_i-\beta A_{i+1},\qquad A_r
$$
with the last row present just once. Their unique solution is $x_i=y_i=1$, by the odd columns then backward substitution.

For $0\le u\le1$ interpolate each $P_\theta$ linearly from its leading to actual matrix and leave the appended row unchanged. For $D$ use instead
$$
 (D_u)_{hj}=u^{\lfloor h/2\rfloor-\lfloor j/2\rfloor}D_{hj}\quad(h\ge j),
$$
zero above the diagonal and $0^0=1$. This starts at the leading matrix. Moreover $D_u^2=I$: the signed transform in (5) squares to the identity by binomial inversion and scaling preserves this; for $u>0$ we have a further diagonal similarity, then use continuity. Form the second system as the **product** of the interpolated factors. We work in the compact region
$$
 \tfrac34 y_i\le x_i\le\tfrac75 y_i,\qquad
 \tfrac12 y_i\le y_{i+1}\le2y_i \quad (0\le i<r),\qquad y_r=1 . \tag{6}
$$
In particular all entries are positive, even on its boundary.

## Bounds before the change of trace

For $e=\varepsilon\le1/6$ write
$$
 A=\sum_{d\ge1}\frac{(2e)^d}{(2d)!}<\frac7{40},\qquad
 H=\sum_{d\ge0}\frac{(2e)^d}{(2d+1)!}<\frac{53}{50}.
$$
For instance take $e=1/6$, sum through $d=3$ and bound the remaining terms by the first omitted term times $1/(1-1/270)$.

Combine the interpolated rows of $P_\theta$ with weights $z_i$, either $(\theta,z)=(\alpha,x)$ or $(\beta,y)$ (omit $y_r$). Let $L=7/5$ or $1$, respectively. Denote the resulting coefficients at columns $2i+1,2i+2$ by $O_i,-E_i$, and the coefficient at zero by zero. By (5) the signs agree with these names. We have
$$
 \begin{aligned}
 z_i\le O_i &\le z_i+L\theta^2 A y_i,\\
 \theta(1-e)z_i\le E_i &\le \theta\left(z_i+L(H-1)y_i\right).
 \end{aligned} \tag{7}
$$
Indeed for odd starting index $h$, the coefficient at $h+j$ has magnitude bounded by the product of $t^2s_t/(2d\,s_{t-1})$ over $t=h+1,\ldots,h+j$, divided by $j!$, using the binomial denominator in (5). Here $d$ denotes the parameter of $Q$, not the summation index in the series. The factors are $\theta$ at even $t$ and at most $\theta e$ at odd $t$. The first-step magnitude is exactly $\theta\,2d/(2d+2h+2)$, at least $\theta(1-e)$ since $2h+2\le2a\le c_r$ and $1/(2d)\le\tau$. For earlier rows $i-v$ with $v\ge1$ use $z_{i-v}\le L2^v y_i$. The two distances $2v,2v+1$ give the stated series bounds. These estimates include the last even column before appending a row. The bounds hold during interpolation since they hold also at the leading matrix. For $i<r-1$ the lower bound for $E_i$ improves to $\theta(1-e/4)z_i$: here $r\ge2$, $h=2i+1\le2r-3$ in the first step, and $2h+2\le4r-4\le r^2\le c_r/4$.

## Bounds for the column equations

Let $q^x,q^y$ be the rows made of $O_i,-E_i$ in (7), starting with zero in column zero. Let $e_a$ be the row selecting the last coordinate. The equations are
$$
 q^x+(q^y+y_r e_a)D_u=0,\qquad
 q^y+y_r e_a+q^x D_u=0 \tag{8}
$$
on columns $1,\ldots,a$. They are equivalent: right-multiply by $D_u$, noting that the row selecting coordinate zero is fixed. The second equation keeps the terminal contribution out of the earlier columns.

For $D_u$, column $j$ has sign $(-1)^j$ below and including the diagonal, allowing zeros. At distance $v$ its magnitude is the product of $(a-t+1)s_{t-1}/s_t$ over the $v$ indices entered, divided by $v!$, with an additional factor $u$ at every even index entered. These factors are one at odd indices and at most $e$ at even ones.

At odd column $j=2i+1$, moving the product in the first equation to the other side gives $O_i^x$ as a positive weighted sum of $O^y$ minus one of $E^y$, **plus** the terminal contribution. The same applies to $O_i^y$ in the second equation with $x,y$ exchanged and no terminal contribution. Discarding the favorable terms in these lower bounds gives
$$
 O_i^x\ge O_i^y-e\beta H^2 y_i,\qquad
 O_i^y\ge O_i^x-e(7/5)\alpha H^2 y_i .
$$
Indeed the coefficient multiplying $E_{i+v}$ is at most $e^{v+1}/(2v+1)!$ and $E_{i+v}\le \theta L H\,2^v y_i$. Thus by (7)
$$
 1-\tfrac75\alpha^2 A-e\beta H^2
 \ \le x_i/y_i\le\
 1+\beta^2 A+\tfrac75 e\alpha H^2 .
$$
The lower bound exceeds $3/4$ and the upper is less than $7/5$ since $\alpha+\beta=1$ and $A<7/40,H<53/50$.

At even column $j=2i+2$, use the first equation. If $j=a$ it gives $y_r=E_i^x+E_i^y$, strictly between $y_i/2$ and $2y_i$ by (7). Otherwise it gives
$$
 E_i^x+E_i^y+\text{later even costs}
  =\text{odd contributions}+y_r(D_u)_{a,j}.
$$

On the left the later $E^y_{i+v}$, $v\ge1$, cost at most $HA y_{i+1}$ in total, using $e^v/(2v)!$ and $y_{i+v}\le2^{v-1}y_{i+1}$. On the right the odd terms start at $O^y_{i+1}$ with coefficient one, so they sum to at least $y_{i+1}$ and at most $(1+A)H y_{i+1}$ using $e^v/(2v+1)!$ at distance $2v+1$. The terminal contribution is nonnegative and at most $A y_{i+1}$ since $a-j=2v$ with $v\ge1$ and $y_r\le2^v y_{i+1}$. Hence
$$
 \frac{(3/4)(1-e/4)}{(1+A)H+A}
 \le\frac{y_{i+1}}{y_i}\le\frac{(7/5)H}{1-HA}.
$$
These bounds are strictly inside $(1/2,2)$: the lower bound with the stated majorants exceeds $1/2$ by $17/2841$ or more.

This proves that a solution in (6) is interior for every $u$. The linear system for the $2r$ multipliers is square. At any such solution it is nonsingular: a nonzero kernel direction would give a line of solutions meeting the boundary. Thus the set of $u$ with a solution in (6) is relatively open by invertibility, and closed by compactness. It contains zero, hence contains one.

At $u=1$ all multipliers are positive. The remaining coefficient at column zero equals $f/s_a$ by evaluation on the paired powers, because the odd rows vanish there and the last row is $U_a/s_a$. Thus $fT_0-U_a$ has the desired positive combination. Nonsingularity of the multiplier system also gives invertibility of the odd rows on the nonconstant trace coordinates, by transposing and undoing the positive scalings. This proves the value in one orientation and the trace conclusion there. The lemma now proves paired equality when both orientations are available.

# Proof of Theorem 1

## Strict rows and determinants

For $r=3,4$ define $v_r(i)$ at consecutive indices starting at 7 and 15 respectively by the lists
$$
 \begin{aligned}
 &(160,66,44,35,29,26,24,22,20,19,18,18),\\
 &(9481,364,195,138,108,91,79,71,64,59,56,52,50,47,45,44,42,41,40,39,38,37,37).
 \end{aligned}
$$
For $k\ge i,\ l\ge v_r(i)$ the strict positive combinations for (5) are [D, (8)] and [B, (4)]. Recall that odd $w$ rows differ from the second family only by positive factors and reversal. The following finite calculation establishes invertibility without assuming that elimination pivots over a function field are nonzero at every specialization.

In each odd row $Q_i^{(d)}$ multiply by $\prod_{j=0}^{a-i-1}(2d+2i+2+j)$. Thus the coefficient at $V_h$ for $h\ge i$ is
$$
 (-1)^{h-i}\binom hi^2(h-i)!\prod_{j=h-i}^{a-i-1}(2d+2i+2+j).
$$
For increasing odd $i$, take first the cleared row at $(d,V)=(k,T)$ then that at $(l-r,U)$ after the substitution in (5). Omit column zero. Multiply the determinant by $(-1)^r$. Its degree in each variable is at most $\sum_{i\ \mathrm{odd}}(a-i)=r^2$.

For $r=4$ also include the two **reverse** corners $(38,35),(37,36)$. For each of the sixteen numerator and denominator polynomials in [B, (4)] translate $k,l$ by either of these corners. The coefficients are nonnegative and the constants positive. This extends strict positivity there.

For the signed determinants, translate by **all** the respective corners, including the two additional ones. Again all coefficients are nonnegative with positive constants. Here and below a corner includes its entire upper quadrant. Exact verification instructions follow at the end. We now have the trace conclusion in each indicated orientation. In particular the rigidity lemma applies at $k,l\ge18$ for $r=3$, and for $r=4$ at $k,l\ge37$ as well as the two pairs of mutually reversed quadrants.

## Transport of equality

Sort $k\le l$ in a listed quadrant. If $k$ is beyond the final index both directions are already covered. Otherwise assume $l\ge v_r(k)$; the lists are decreasing in the weak sense. We explain why positivity in **one direction** is useful. At equality the last trace is
$$
 T_a(X,Y)=\|\iota_X Y\|^2=\|X(*Y)\|^2=f(r,k+r,l-r). \tag{9}
$$
The first identity is the split definition, the second is complementation, and the last follows by agreement with the paired trace, because $*P_l$ is $P_{k+r}$ up to phase. Thus if paired equality holds at the new triple $(r,k+r,l-r)$, the pair $X,*Y$ already attains its maximum. Indeed we may choose a norming third slot to complete it. Therefore $X,Y$ were simultaneously paired up to phases, and $Z$ is forced by norming. This only uses a previously established equality case at the new triple.

The induction for (9) is on the smaller of $k,l$, **downwards** from the terminal regions. In detail:

* At $r=4$, the cases $k=35,36$ are covered by the reverse checks. At $k=33,34$ the new pair $(k+4,l-4)$ is at least $(37,36),(38,35)$ respectively. At $15\le k\le32$ one has $v_4(k)-4\ge v_4(k+4)$, so the move stays in the listed quadrants and increases the smaller entry.
* At $r=3$ and $15\le k\le17$, if $l\ge21$ both new entries are at least 18. The remaining ends are
$$
 (15,20),(16,19),(17,18),(16,20),(17,19),(17,20). \tag{10}
$$
At $7\le k\le14$, $v_3(k)-3\ge v_3(k+3)$ so again the smaller entry increases. We handle (10) directly, not by a move.

## The finite exclusions

For $r=3$ use the **value** theorem [S] first. All triples with minimum half-degree at most three have ratio to the paired value one, by [S] and its preceding results, including a zero half-degree by duality. Now suppose a nonpaired maximizing triple existed. Every norming, comparison, overlap and cap argument of [A,S] applies: its ratio is largest even on the unrestricted set of moves with minimum at most three. In particular this includes the narrower move sets of [A]. The nonpairing assumption supplies the overlap exclusion, and $F\ge f$ throughout, with $F$ the actual maximum (here equal to $f$). The exceptional order-six matrices use $F$ itself as cap. The constant row $1$ has strictly positive multiplier, so the contradiction still holds with $F-f=0$. Thus all 231 certificates of [A] and 64 of [S] exclude nonpaired equality.

For (10) use precisely the rows of [S, Proof of the theorem] including the two spectral bounds, with the comparison set $\min j'\le3$. **ridge6.jsonl** contains six records in the order (10), with exactly the format and scaling of the decompressed data in [S]. The checks there hold on all six, giving the same contradiction. The total numbers of integer multipliers, positive scalar and minor signs, and zero coefficients are 4,274, 1,850 and 574.

This covers six particles: by the partition in [A,S], outside the quadrants and the 295 cases above we need only $m\le27$ or $k\le6$. For $m\le27$ use [P]; in particular neither initial 54-orbital exception in [P] contains three. For $k=1,2$ use [R] (then the fixed paired slot argument following (4)) and [P, four particles], and for $k=3,4,5,6$ the equality theorems in [P, two six-forms; fourteen and sixteen fermions; six of eighteen]. For $r=4$ use [F] for $m\le50$ and the central segment $k=l\le36$, and [P] for $k\le5$ as specified there. Larger central cases are in the quadrants. This proves Theorem 1.

# Verification

The finite computations for Theorem 1 are as follows; Theorem 2 is analytic.

* **verifyridge.py** uses integer elimination on the cleared rows. For each shift compute the grid of the signed determinant at indices $0,\ldots,r^2$ in each variable. Successive forward differences at zero, first in one variable then in the other, give the coefficients in the basis $\binom xi\binom yj$ by univariate Newton interpolation twice. Thus positivity for integer arguments follows from the degree bounds. Use the same calculation for the reversed multiplier signs with degrees read from each polynomial of [B]. The counts including zeros are 1,200 and 7,225 determinant coefficients and 4,488 multiplier coefficients. The program checks the steps and verifies (10) in trace coordinates with [S].
* **replayridge.py** uses the ordinary monomial basis and exact symbolic arithmetic. Use $U$ coordinates and obtain $T$ by applying the same binomial transform again. Swap each pair of odd rows too; the two sign changes of $(-1)^r$ cancel. Reconstruct the projections by descending substitution in [D, (5)]. The cleared determinants have total degrees 15 and 28, with 93 and 276 terms respectively. Counts of nonzero translated terms are 1,128 and 6,975. For the two reversed corners, reconstruct the fractions from [B] and check 4,288 nonzero translated terms. The end cases are replayed with [S] in mixed transfer coordinates.
* **checkridge.py** supplements these checks with complex exterior products, a test of the complementary shift and two-removal sign, 66 rejections of altered parameters and multipliers, and exact checks of the bounds and interpolated systems. These examples illustrate the analytic argument, not a reduction of its parameter range to a grid.

# References and preceding proofs

[R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6. For comparison with the leading-order problem see [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8.

Zhang and Cui, preceding papers used in the proof for [PC-90157, issue #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [D] [Transfer identities, continuation method and six-particle quadrants](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/wide.pdf).
* [A] [Trace and cap arguments, 231 finite cases](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/six231.pdf).
* [S] [Six-particle bound, spectral estimate and 64 finite cases](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/spectrum.pdf).
* [B] [Central eight-particle proof and 23 quadrants](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/central8.pdf).
* [F] [Eight-particle equality through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/band8.pdf).
* [C] [Paired overlaps and rectangular projections](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/cross42.pdf).
* [P] [Index of all earlier proofs and verification commands](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/README.md), including [four particles](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/fourall.pdf), [two six-forms](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/sixall.pdf), [fourteen and sixteen fermions](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/sixteen.pdf), [six of eighteen](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/sixby12.pdf), [eighteen fermions](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/eighteen.pdf) and [54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/391dbda315576371f45555a66937fe69c4e25182/cross54.pdf).
