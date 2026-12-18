---
title: "A convolution bound for Yang pairing at growing cut order"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $r,k,l$ be positive integers, $l>r$, and set
$$
 m=r+k+l,\quad a=2r,\quad c_r=\max_{1\le j\le a}j^2(a+1-j),\quad
 \tau=\frac1{2k}+\frac1{2(l-r)},\quad e=c_r\tau .
$$
All forms are complex, with orthonormal increasing determinants and ordinary exterior products.

**Theorem.** For each fixed $0<\lambda<\pi^2/4$, if $r$ is sufficiently large (depending only on $\lambda$) and $e\le\lambda$, then on $2m$ orbitals
$$
 \max_{\|X\|=\|Y\|=1,\ \deg X=2r,\ \deg Y=2l}\|XY\|^2
 = f=\binom{r+k}r\binom{r+l}r\bigg/\binom mr . \tag{1}
$$
If the criterion holds in both orders of $k,l$, all maximizing pairs are simultaneous normalized powers of the same equal pairing form, up to phases and unitary change of basis. The following **finite** choices suffice:
$$
 \begin{array}{c|c}
 r\ \text{at least}& e\ \text{at most}\\ \hline
 700000&2\\
 25000000&\pi^2/4-250/\sqrt r .
 \end{array} \tag{2}
$$
The second row implies the asymptotic statement. The order of growth of the sufficient dimensions is still cubic in $r$. The number $\pi^2/4$ arises from the first zero of a sine in the argument, not a claimed threshold for the conjecture.

For [Q] put $n=r+l$, $k=m-n$. The sharp maximum of the largest eigenvalue on retaining $2r$ of $2n$ fermions at trace $\binom{2n}{2r}$ is then $f$ under the value condition. Indeed maximizing $|\langle V,XY\rangle|^2$ first in $X,Y$ gives the squared top singular value of the split of the unit state $V$, and maximizing in $V$ first gives (1). Under the two conditions the maximizing states are precisely the paired powers of half-degree $n$. For the value one may permute the three half-degrees, by maximizing the squared absolute volume coefficient of a product of three unit forms, first in any one factor. The unrestricted finite conjecture remains open.

Our preceding [M] gives (1) for $e\le1$ at **all** orders. We give a further sufficient test that works uniformly even when $k$ and $l-r$ are very different. Assume $r\ge3$ and
$$
 \begin{gathered}
 1\le\lambda<\pi^2/4,\qquad e\le\lambda,\qquad 1<G\le 11/10,\qquad
 T=\sqrt\lambda(G+G^{-1})<\pi,\\
 D=a^2/c_r,\quad Z=2\sqrt{\lambda G},\quad
 A=\sqrt G\exp(Z)(Z^2+3Z)/2,\quad B=\sqrt G\exp(Z) Z,\\
 K=2\left(A+\frac{B}{G-1}\right)\frac{T}{\sin T},
 \qquad DK<1-G^{-1}.
 \end{gathered}\tag{3}
$$

# The finite equations

We recall the trace criterion used in [M] and proved in [W,H]. For a form $X$ use $R_j(X)=X[j] X[j]^*$ with split entries $\langle e_I e_L,X\rangle$ for $|I|=j$. Use inner products linear in the second argument and $*$ on forms for signed conjugate complementation. Set
$$
 V_j=\operatorname{Tr}R_j(X)R_j(Y),\qquad U_j=\operatorname{Tr}R_j(X)R_j(*Y).
$$
Then $V_0=1$, $U_a=\|XY\|^2$, and
$$
 U_h=\sum_{j=0}^h(-1)^j\binom{a-j}{h-j}V_j,\qquad
 Q_h^{(d)}(V)=\sum_{j=h}^a
 \frac{(-1)^{j-h}\binom jh^2}{\binom{2d+h+j+1}{j-h}}V_j .
$$
For odd $h$ the two rows $Q_h^{(k)}(V),Q_h^{(l-r)}(U)$ are nonnegative and vanish at paired powers by [W, (3)–(5) and paired contact]. These powers are $\omega^j/(j!\sqrt{\binom mj})$, with $\omega=\sum_{i=1}^m e_{2i-1}e_{2i}$; counting gives (1)'s value on them.

It suffices to express $f V_0-U_a$ as a strictly positive combination of the odd rows and show they are independent on columns $1,\ldots,a$. This also forces the full trace list at equality to be the paired one. When the test works with $k,l$ exchanged as well, complete a maximizing pair to a maximizing triple. The two lists for pairs containing the first position then give simultaneous pairing by [H, Rigidity from mixed traces], which uses the equality case of Yang's two-particle theorem [R].

## Eliminate one family

Let $\alpha=1/(2k\tau)$, $\beta=1/(2(l-r)\tau)$, so $\alpha+\beta=1$. For a continuous parameter $0\le u\le1$ set $v=u\tau$, $w_j=v j^2(a+1-j)$ on $1,\ldots,a$, and zero on the other integers. Then
$$
 0\le w_j\le\lambda,\qquad |w_{j+1}-w_j|\le\lambda D.
 \tag{4}
$$
Indeed the forward difference of $j^2(a+1-j)$ on $0\le j\le a$ is $-3j^2+(2a-1)j+a$, between $-a^2$ and $a^2$ by the vertex and endpoints.

**All matrices below on the finite interval use only indices $1,\ldots,a$.** First restrict the trace equations to these columns. We remove column zero before any upper triangular inverse. Write
$$
 m_j=\begin{cases}1&j\text{ odd},\\w_j&j\text{ even},\end{cases}
 \qquad b_j=\begin{cases}w_j&j\text{ odd},\\1&j\text{ even}.\end{cases}
$$
Let $M$ be lower bidiagonal with $M_{j,j-1}=m_j$ and diagonal zero, $J_{jj}=(-1)^j$ diagonal. Define unit upper triangular $P_\theta$ for $\theta=\alpha,\beta$ by
$$
 (P_\theta)_{h,t}=\frac{(-\theta)^{t-h}}{(t-h)!}
 \prod_{j=h+1}^t\frac{b_j}{1+(h+j+1)\theta v}.
$$
Use the row vectors $x,y$ supported on odd indices, writing $x_i,y_i$ for their values at $2i+1$ ($0\le i<r$). Let $t_*$ weight $U_a$ and let $e_a$ select column $a$. The equations are
$$
 xP_\alpha+(yP_\beta+t_* e_a)\exp(M)J=0 . \tag{5}
$$
At $u=1$ these are precisely the desired cancellation equations in scales $s_0=1$, $s_j/s_{j-1}=a+1-j$ at odd $j$, $1/(j^2\tau)$ at even $j$ [M]. Divide traces and row $h$ by their respective scales. Indeed the scaled consecutive ratios in $Q$ give $P_\theta$ and $\exp(M)J$ is the scaled binomial change of trace.

Since $JM=-MJ$, the change is an involution. Multiplying (5) by this involution and then by $P_\beta^{-1}J$ gives
$$
 H=P_\alpha\exp(M)C_\beta,\qquad C_\beta=JP_\beta^{-1}J,
 \qquad xH=y-t_*e_a .\tag{6}
$$
In particular only $x$ occurs at even columns before the last one. The inverse in [W, (5)] gives
$$
 (C_\beta)_{h,t}=\frac{(-\beta)^{t-h}}{(t-h)!}
 \prod_{j=h+1}^t\frac{b_j}{1+(t+j)\beta v}\qquad (h\le t).
$$
Indeed before conjugation by $J$ this is the forward coefficient $\binom th^2/\binom{2d+2t}{t-h}$ times $s_t/s_h$ with $\tau$ changed to $v$ in the scales and $2d=1/(\beta v)$. The finite binomial inversion is a rational identity and extends to these positive real parameters, and the formula extends by continuity at $v=0$.

# Constant coefficients on the integer line

Assume $(xH)_{2i}=0$ for $1\le i<r$. Suppose $x_i>0$ and $G^{-1}\le x_i/x_{i-1}\le G$ for $1\le i<r$. Extend this sequence constantly to the left and right, still using only odd sites in the full index. On the sequence indexed by $i\in\mathbb Z$ let $(Sx)_i=x_{i+1}$, $d_i=x_i-x_{i-1}$ and $L=S+S^{-1}-2I$.

Fix $0\le w\le\lambda$. Extend the product defining $H$ to the full integer line with every $w_j$ replaced by $w$ and every denominator **inside the products** replaced by one. Write this operator as $\bar H_w$. It is
$$
 \exp(-\alpha N)\exp(M_w)\exp(-\beta N)=\exp(M_w-N),
$$
where $M_w$ is the constant-parity version of $M$ and $N_{j-1,j}=b_j$ with the same replacement, all other entries zero. The two shifts commute since their product in either order is $w I$. Series on our sequences converge absolutely: the entries grow at most geometrically in distance and the series have factorial denominators.

Row action by $M_w-N$ sends odd input to the differences $d_i$ at even sites $2i$. Squaring gives $wL$ on each parity. Hence at sites $2i,2i+1$ the two outputs are respectively
$$
 (F_w d)_i,\quad (B_w x)_i,\qquad
 F_w=\sum_{n\ge0}\frac{w^n L^n}{(2n+1)!},\qquad
 B_w=\sum_{n\ge0}\frac{w^n L^n}{(2n)!}. \tag{7}
$$


## Inverse estimate

Write $F_w^{-1}=\sum_{n\in\mathbb Z}b(n)S^n$. We have
$$
 \sum_n |b(n)|G^{2|n|}\le 2T/\sin T . \tag{8}
$$
In fact $F_w$ is the series of $\sin z/z$ with $z^2=-wL$. The series of $z/\sin z$ about zero has nonnegative even coefficients and radius $\pi$. For the signs use $z/\sin z=((z/2)/\sin(z/2))\sec(z/2)$ and induction on the even coefficients. The secant coefficients are nonnegative by the differential equations for tangent and secant, with initial values $0,1$. The radius follows from the zeros of sine.
In $L^j$ the absolute Laurent coefficients are those of $(S+S^{-1}+2I)^j$. Their sum weighted by $G^{2|n|}$ at exponent $n$ is at most the sum of evaluations at $G^2,G^{-2}$, namely $2(G+G^{-1})^{2j}$. The inverse series therefore converges absolutely in this weighted norm and gives (8). The norm is submultiplicative by the triangle inequality on exponents; series multiplication proves the inverse identity. In particular it is valid on our sequences of growth at most $G$.

# Comparing finite and constant coefficients

We give the estimates in detail because the inverse uses errors at *other* columns, including those outside the finite interval. For $1\le i<r$ freeze $w=w_{2i}$. Then for every integer $n$,
$$
 |(F_w d)_{i+n}|\le D x_i G^{|n|}(A+B|n|). \tag{9}
$$
Also,
$$
 \begin{aligned}
 |(xH)_{2i+1}-(B_{w_{2i+1}} x)_i|&\le DA x_i &&(0\le i<r),\\
 |(xH)_a+x_{r-1}|&\le DA x_{r-1}.
 \end{aligned}\tag{10}
$$

Expand (6) by paths to a specified output site $j$. There are $p$ steps up, $q$ down and $s$ up in the index, in this order. For fixed $p,q,s$ the starting site $h$ is determined. Use only odd starts. With $b=p+q+s$, remove the common signed factor
$$
 \frac{(-\alpha)^p(-\beta)^s}{p!\,q!\,s!}.
$$
Apart from the denominators in the two products, the remaining weight is a product of $\lfloor b/2\rfloor$ factors $w_t$: each step **from an even site** $j'$ contributes $w_{j'}$ if down, $w_{j'+1}$ if up. All other steps contribute 1. The corresponding constant weight is $w^{\lfloor b/2\rfloor}$.

For (9) inside the interval, $j=2i+2n$ with $2\le j\le a-2$, and the finite output vanishes by (6). Each factor index $t$ lies within $b+2|n|$ of $2i$. By (4), telescoping the product costs at most
$$
 D\lambda^{\lfloor b/2\rfloor}\lfloor b/2\rfloor(b+2|n|).
$$
Each reciprocal denominator contributes a further relative loss at most $(2a+1)v\le D$ since $(2a+1)\lambda\le a^2$ for $a\ge6$. Thus the absolute weight error after removing the common factor is at most
$$
 D\lambda^{\lfloor b/2\rfloor}\left(b+\tfrac12 b^2+b|n|\right). \tag{11}
$$

When the path leaves $[1,a]$ or starts outside it, the finite term is absent. Such a path to an internal even column has $b\ge2$, and $2i$ lies within $b+2|n|$ of an outside site, where the profile in (4) vanishes. This again gives (11). When $j$ is even and outside $[2,a-2]$, use (7) with $w=0$ for the comparison instead of the finite product. Its even output is zero there by constant extension. The length-one terms cancel, and $w_{2i}\le\lambda D(2|n|+1)$, since $j\le0$ or $j\ge a$. This gives (11) as well.

For the first line of (10) freeze at the output itself, with $n=0$. An absent path to an odd column has length at least two, so the same estimates work. For the last line compare on the **finite** interval to zero profile with denominators one. The only contributions to $a$ are single upward steps from $a-1$, together giving $-(\alpha+\beta)x_{r-1}$. Each profile factor of a finite path is within $b+1$ steps of the zero at $a+1$; the product error for $b\ge2$ is bounded by $D(b+1)\lambda^{\lfloor b/2\rfloor}$ since we compare with zero. For clarity, here the actual product is already bounded by this with the denominators included. This fits (11) at $n=0$, and length one uses just the denominator estimate.

The starting entry is at most $x_i G^{|n|+(b+1)/2}$ in each comparison, using $i=r-1$ for the terminal one. At total length $b$ the absolute common factors sum to $2^b/b!$ before parity restrictions. Thus summing (11), using $\lambda^{\lfloor b/2\rfloor}\le\lambda^{b/2}$, gives exactly the bounds (9)–(10) by the exponential series and its first two moments.

# Strictness and continuation

Fix an interior index $1\le i<r$, using just **one** frozen value $w_{2i}$ in (9) for every shift. Applying (8) to (9) gives
$$
 |x_i-x_{i-1}|\le DK x_i < (1-G^{-1})x_i .
$$
Indeed $|n|G^{-|n|}\le1/(G-1)$ by the binomial theorem. This makes both ratio constraints strict, since $2-G^{-1}\le G$.

For the odd columns, $|(Lx)_j|\le 2(G-1)x_j$ and application of $L$ to a sequence bounded by $C x_j$ in modulus gives a bound $(2G+2)C x_j$. Hence
$$
 |(B_w x)_i-x_i|\le
 \frac{2(G-1)}{2G+2}\left(\cosh\sqrt{\lambda(2G+2)}-1\right)x_i < \tfrac34 x_i .
$$
For example $\lambda<5/2$, $\sqrt{\lambda(2G+2)}<13/4$ and $\cosh(13/4)<14$ by its series. Also $DA<1/11$ by (3). It follows from (10) that $y_i>0$ and $t_*>0$.

To justify existence, take only the $r-1$ even equations of (6) before the terminal one. Normalize $\sum x_i=1$ with $x_i\ge0$ and $G^{-1} x_{i-1}\le x_i\le G x_{i-1}$. These constraints imply every $x_i>0$. At $u=0$ the internal equations reduce to $x_i-x_{i-1}=0$, so there is a solution. The feasible parameter set is closed by compactness. At every feasible solution all inequalities are strict by the preceding estimates. The square system including normalization must then be nonsingular, since a nonzero kernel direction would give a line reaching the boundary of the bounded region. Invertibility and strictness make the feasible parameter set relatively open. This proves existence and uniqueness throughout $[0,1]$.

At $u=1$ recover $y,t_*$ by (6). Dividing by $t_*$ and undoing the positive scalings gives the desired combination, its constant fixed by evaluation at the paired trial. The full homogeneous system (5) has nullity one by the even system and (6); our normalized solution has $t_*>0$. Thus there is no dependence among the odd rows on positive columns, proving the claim under (3).

# Explicit ranges

Always $D\le4/r$ by taking $j=r$ in $c_r$. For $\lambda=2$ use $G=11/10$. Here $T<\pi$, $K<15500$ by direct bounds (checked below), so $DK<1/11$ at $r\ge700000$.

For $r\ge25000000$ put $\delta=250/\sqrt r$, $\lambda=\pi^2/4-\delta$, $s=\sqrt{\delta/5}$ and $G=1+s$. Thus $0<s\le1/10$, $0<\delta\le1/20$. Since $G-G^{-1}\le2s$,
$$
 T^2\le4\lambda(1+s^2)\le\pi^2-2\delta,\qquad T>3.
$$
Consequently $\pi-T\ge\delta/\pi$, and $T/\sin T\le 10/\delta$ since $\sin(\pi-T)\ge(99/100)(\pi-T)$ for $0<\pi-T<1/7$ and $\pi^2<9.9$. Also $Z\le\sqrt{11}<10/3$, $\sqrt G\le21/20$ and $\exp(10/3)<29$, giving $A<330$, $B<102$. We have
$$
 K\le\frac{2700}{s\delta},\qquad
 \frac{DK}{1-G^{-1}}\le
 \frac{4\cdot2700\cdot(11/10)\cdot 5}{r\delta^2}.
$$
The last expression is $59400/62500<1$, proving (2). The elementary numerical bounds may use $3.14<\pi<22/7$.

# Checks and references

Both scripts supplement the proof. Use Python 3.10 or later with assertions enabled. **checkconvolution.py** bounds constants by rational Taylor truncations, checks the inverse as Laurent polynomials through order 18 in $w$, and tests (11) termwise including missing paths and exterior columns. For the first row of (2), for example, take $Z<2.967$, $\sqrt G<1.049$, $T<2.842$, use the exponential through degree 19 with a geometric tail and the sine lower truncation at $2.842$ through degree 15. These give $K<15125$.

**replayconvolution.py** (python-flint 0.9.0) compares constant paths to the difference formula and solves finite systems in the original and restricted coordinates. The small orders are tests of the algebra, not an invocation of (2). Controls include a full inverse taken before deleting column zero, changing the terminal sign and altering individual multipliers.

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816).
[R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Conjecture 5.6.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):
[W] [The transfer formulas](https://github.com/DelicateNorman/pc-90157/blob/25ba635aaf604dd4eff81c25e407bfebbe7ad03d/wide.pdf);
[H] [Rigidity from mixed traces](https://github.com/DelicateNorman/pc-90157/blob/25ba635aaf604dd4eff81c25e407bfebbe7ad03d/ridge.pdf);
[M] [The midpoint identity](https://github.com/DelicateNorman/pc-90157/blob/25ba635aaf604dd4eff81c25e407bfebbe7ad03d/midpoint.pdf).
