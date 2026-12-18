---
title: "Yang pairing at arbitrary cut order via a midpoint identity"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

For positive integers $r,k,l$ with $m=r+k+l$, write
$$
 a=2r,\qquad c_r=\max_{1\le h\le a}h^2(a+1-h),\qquad
 f=\binom{r+k}r\binom{r+l}r\bigg/\binom mr .
$$
Suppose
$$
 l>r,\qquad c_r\left(\frac1{2k}+\frac1{2(l-r)}\right)\le1. \tag{1}
$$
Then the maximum of $\|X Y\|^2$ over unit complex forms of degrees $2r,2l$ in $2m$ orbitals equals $f$. Here products are exterior products and increasing determinants are orthonormal. If (1) holds also with $k,l$ interchanged, every maximizing pair consists of normalized powers of a common equal pairing form, up to phases and a unitary basis change. In particular **$k,l\ge c_r+r$ suffice for both conclusions**.

This increases the right side in [H, Theorem 2] from $1/6$ to $1$, including equality in (1). For instance $r=10$ gives $c_r=1372$, so $k,l\ge1382$ suffice instead of $8242$ by the previous symmetric sufficient condition. The order of growth remains cubic. We do not prove optimality for unrestricted triples.

For the state formulation in [Q], put $n=r+l$ and $k=m-n$. The largest possible top eigenvalue of the reduction to $2r$ particles, at trace $\binom{2n}{2r}$, is the same maximum: for fixed state $V$, optimize $|\langle V,XY\rangle|^2$ by singular vectors, then optimize in $V$ first. Thus under both conditions the maximizing states are precisely the pairing powers of half-degree $n$. The inner product is linear in the second entry. The value condition alone can use any permutation of the three half-degrees: equivalently maximize $|[XYZ]|^2$ with a third unit form of degree $2k$, where brackets extract unit volume. Optimizing in any one slot gives the squared product norm of the other two by signed conjugate complementation.

# Trace coordinates

Write $R_j(X)=X[j]X[j]^*$ with $X[j]_{I,J}=\langle e_I e_J,X\rangle$, $|I|=j$, and let $*$ denote signed conjugate complementation. We use [W, Two trace vectors; Transfers and paired contact] and [H, Rigidity from mixed traces]. Here are the precise inputs. With $T_j=\operatorname{Tr} R_j(X)R_j(Y)$ and $U_j=\operatorname{Tr}R_j(X)R_j(*Y)$,
$$
 U_h=\sum_{j=0}^h(-1)^j\binom{a-j}{h-j}T_j,\qquad
 T_0=1,\qquad U_a=\|XY\|^2.
$$
For $0\le h\le a$ define
$$
 Q_h^{(d)}(V)=\sum_{j=h}^a
 \frac{(-1)^{j-h}\binom jh^2}{\binom{2d+h+j+1}{j-h}}V_j .
$$
The rows $Q_h^{(k)}(T)$ and $Q_h^{(l-r)}(U)$ are nonnegative. Both vanish at odd $h$ on the trial $X=P_r,Y=P_l$, where
$$
 P_s=\omega^s/\left(s!\sqrt{\binom ms}\right),\qquad
 \omega=\sum_{j=1}^m e_{2j-1}e_{2j}.
$$
Counting gives $U_a=f$ on that trial. In [W] the rows are positive multiples of squared lengths along two-copy transfer strings; (1) ensures the required ordering of degrees.

We prove that $f T_0-U_a$ is a **strictly positive** combination of the $a$ odd rows, whose restriction to columns $T_1,\ldots,T_a$ is invertible. This gives the value and forces all mixed traces at equality to be those of the trial. Under both conditions, complete the maximizing pair to a maximizing triple. Apply the trace conclusion to $X,Y$ and $X,Z$. The lemma of [H] then gives simultaneous pairing. It uses the first two derivative relations at a maximizing triple and equality in the two-particle theorem [R].

# Scaled system and deformation

Let $\tau=1/(2k)+1/(2(l-r))$, $\alpha=1/(2k\tau)$, $\beta=1/(2(l-r)\tau)$, so $\alpha,\beta>0$ and $\alpha+\beta=1$. Use the scales of [H]: $s_0=1$,
$$
 \frac{s_j}{s_{j-1}}=\begin{cases}
 a-j+1&j\ \text{odd},\\
 1/(j^2\tau)&j\ \text{even}.
 \end{cases}
$$
At the target point we divide each trace coordinate and each row $Q_j$ by $s_j$. We now specify a continuous system for $0\le u\le1$; only $u=1$ needs the interpretation in terms of traces.

Set $c_j'=u\tau j^2(a+1-j)$, in $[0,1]$ by (1). In indices $0,\ldots,a$ define a strictly lower bidiagonal matrix $M$ and diagonal sign matrix $J$ by
$$
 M_{j,j-1}=\begin{cases}1&j\ \text{odd},\\c_j'&j\ \text{even},\end{cases}
 \qquad J_{jj}=(-1)^j .
$$
Let $D=\exp(M)J$. At $u=1$ each subdiagonal step is $(a-j+1)s_{j-1}/s_j$. This gives precisely the change from scaled $T$ to scaled $U$, by multiplying consecutive steps and dividing by the factorial of the distance.

For $\theta=\alpha,\beta$ use rows $P_{\theta,h}$, $h=1,3,\ldots,a-1$, zero before column $h$, with value 1 there. Generate each further entry from the previous one by the factor
$$
 -\frac{\theta}{(j-h)(1+(h+j+1)\theta u\tau)}
 \begin{cases}1&j\ \text{even},\\c_j'&j\ \text{odd}\end{cases}
 \qquad(j>h). \tag{2}
$$
At $u=1$ these are the scaled $Q_h$ in their respective input coordinates: the unscaled consecutive ratio is $-j^2/((j-h)(2d+h+j+1))$.

Use weights $x_i$ for $\alpha$ and $y_i$ for $\beta$, $0\le i<r$, at $h=2i+1$. Their row sums are denoted $q^x,q^y$ (before applying $D$). Seek
$$
 q^x+(q^y+t e_a)D=0\quad\text{on columns }1,\ldots,a, \tag{3}
$$
where $e_a$ selects the last coordinate. Write $q^z=O^z-E^z$ for $z=x,y$ with $O^z$ supported at odd columns and $E^z$ at positive even columns. The subscript $i$ on $O^z,E^z$ refers to columns $2i+1,2i+2$ respectively. Put
$$
 S_i=(O_i^x+O_i^y)/2,\qquad B_i=(O_i^x-O_i^y)/2,\qquad E_i=E_i^x+E_i^y .
$$
Impose the normalization and inequalities
$$
 \sum_{i=0}^{r-1}S_i=1,\qquad x_i,y_i,t\ge0,\qquad
 S_{i+1}\le 3 S_i\quad(0\le i<r-1). \tag{4}
$$
The key is to prove strictness in (4) for every solution, without a prior positive lower bound on any weight.

# The midpoint

Since $JM=-MJ$, right multiplication of (3) by $\exp(M/2)$ gives
$$
 q^x\exp(M/2)+(q^y+t e_a)\exp(M/2)J=0
$$
on the same columns. The omitted coordinate does not affect them since all these matrices are lower triangular. Split by parity and multiply each equation on the right by $\cosh(M/2)^{-1}$, which is lower triangular and preserves parity. With $L=\tanh(M/2)$ we get
$$
 E^x+E^y-t e_a=(O^x+O^y)L,\qquad
 O^x-O^y=(E^x-E^y+t e_a)L. \tag{5}
$$
Only positive columns are asserted. In particular $t=E_{r-1}$.

All series terminate on $M$. Write $\tanh(z/2)=\sum_{n\ge0}(-1)^n b_n z^{2n+1}$. Then
$$
 b_0=\tfrac12,\qquad b_1=\tfrac1{24},\qquad 0<b_{n+1}\le b_n/8 .
$$
Indeed differentiation gives $(2n+1)b_n=\tfrac12\sum_{i+j=n-1}b_i b_j$ for $n\ge1$. For $b_{n+1}$ isolate $j=0$ and apply induction to $b_j$ for $j\ge1$. This bounds $(2n+3)b_{n+1}$ by $b_n/4+(2n+1)b_n/8$, as needed.

# Strictness on the closed region

Suppose (3) and (4) hold. In the next estimates $(z,\theta)$ is $(x,\alpha)$ or $(y,\beta)$. All contributions to each $O_i^z,E_i^z$ are nonnegative by (2), and
$$
 z_i\le O_i^z,\qquad E_i^z\le\theta O_i^z,\qquad
 0\le O_i^z-z_i\le \tfrac{\theta}{2}E_{i-1}^z\quad(i>0). \tag{6}
$$
For the last estimate every earlier row reaching column $2i+1$ has $j-h\ge2$. Also $O_0^z=z_0$. In particular $E_i\le 2\max(\alpha,\beta) S_i\le 2S_i$.

At even column $2i+2$ for $i<r-1$, the first equation of (5) expresses $E_i$ as an alternating sum starting with $S_{i+1}$, since $M_{2i+3,2i+2}=1$. Each successive magnitude is at most $3/8$ times the preceding one: the matrix power contributes just the product along the path, two more factors of magnitude at most one, and (4) bounds the growth of $S$. The second magnitude is at most $S_{i+2}/12$, read as zero if absent. Therefore
$$
 \tfrac34 S_{i+1}\le E_i\le S_{i+1}. \tag{7}
$$
For every $i$, $E_i=0$ implies $S_i=0$: within each row the step into column $2i+2$ from $2i+1$ has strictly positive magnitude even at $u=0$. Thus if $S_i=0$, (4) forces zero thereafter and the upper bound in (7) propagates zero backwards. This contradicts normalization. Now (7) implies $S_{i+1}\le(8/3)S_i<3S_i$.

At odd column $2i+1$ for $i<r-1$, the second equation of (5) gives
$$
 B_i=\frac{c'_{2i+2}}4(E_i^x-E_i^y)+R_i,\qquad |R_i|\le \tfrac25 S_i . \tag{8}
$$
Indeed the absolute entry of $E^x-E^y+t e_a$ at $2j+2$ is at most $4S_j$: off the last column use $E_j\le2 S_j$, and at the last it is $2E_j^x$. The term of $R_i$ at distance $2n+1$, $n\ge1$, is thus bounded by $2 b_n 3^n S_i$, with the factor $1/2$ from $B_i$. The majorants sum to at most $(1/4)/(1-3/8)=2/5$ times $S_i$.

By (6) and (7), $O_i^x-x_i\le\alpha S_i/2$ (also true for $i=0$). The leading term of (8) is at least $-\beta S_i/2$. Hence
$$
 x_i\ge S_i+B_i-\alpha S_i/2
 \ge (1-2/5-(\alpha+\beta)/2)S_i=S_i/10 .
$$
The upper estimate on $B_i$ gives $y_i\ge S_i/10$ by exchanging $\alpha,\beta$ and reversing the sign of $B_i$ in (8).

At $i=r-1$ the terminal sign matters. Equation (5) gives exactly
$$
 0\le B_i=\tfrac12 c'_a E_i^x\le\tfrac12\alpha(S_i+B_i).
$$
It follows that $O_i^x\ge S_i$ and
$O_i^y=S_i-B_i\ge 2\beta S_i/(2-\alpha)\ge\beta S_i$.
By (6) and (7) this leaves $x_i\ge(1-\alpha/2)S_i>0$, $y_i\ge\beta S_i/2>0$. These estimates cover $r=1$ as well. Also $t=E_{r-1}>0$.

# Continuation and conclusion

At $u=0$, $O_i^x=x_i$, $E_i^x=\alpha x_i$ and similarly for $y$. Equations (3) and (4) hold with $x_i=y_i=t=1/r$. The set of $u$ admitting a solution is closed: the conditions are continuous, and $x_i,y_i,t\le2$ by (6) and the terminal equation. It is relatively open as well. Indeed the $a$ equations (3) together with the normalization are square in $x,y,t$. At any feasible solution the coefficient matrix is nonsingular: otherwise a line of solutions would reach the boundary of the inequalities in (4), since the feasible set is bounded. This contradicts strictness. Invertibility and strictness ensure persistence near that parameter. Hence a solution exists at $u=1$.

Divide by $t>0$ and undo the scales. The coefficient at coordinate zero is determined by the trial, so this gives the claimed positive representation of $fT_0-U_a$. The odd rows restricted to the positive columns must be independent: any dependence would give a solution of the homogeneous equations (3) with $t=0$, independent of the one with $t>0$, contrary to nonsingularity after normalization. This proves the theorem.

# Reproduction and references

These checks supplement the analytic proof. Use Python 3.10 or later with assertions enabled. **checkmidpoint.py** solves the original equations over the rationals, replays them by forward transfer and polynomial substitution, solves (5) directly with $t=1$ at $u=0,1/3,9/10,1$ and compares the two solutions after scaling. It tests boundary cases and rejects corrupted identities. **stringmidpoint.py** (python-flint 0.9.0) solves for the value using the even string columns of [W, (5)] and tests the odd signs. The outside example $(4,36,36)$ fails that sign test, not the conjecture.

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
[R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):
[W] [Two trace vectors and paired contact](https://github.com/DelicateNorman/pc-90157/blob/e2aef8f1311c460fffc152d6cd291b450091ac30/wide.pdf);
[H] [Rigidity from mixed traces and Theorem 2](https://github.com/DelicateNorman/pc-90157/blob/e2aef8f1311c460fffc152d6cd291b450091ac30/ridge.pdf).
