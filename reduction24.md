---
title: "Reduction of Yang pairing in 24 orbitals to a single triple"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · comparison and three improved bounds"
---

# Result

For positive integers $a,b,c$ summing to twelve write $F_{abc}$ for the maximum squared volume coefficient $|[XYZ]|^2$ on unit forms of degrees $2a,2b,2c$ on $\mathbb C^{24}$. Use ordinary exterior products, increasing determinants orthonormal and inner product linear in the second argument. There is no restriction on the complex competitors. For $(a,b,c)=(k,n-k,12-n)$ this is the maximum largest eigenvalue at trace $\binom{2n}{2k}$ in [Q], by signed conjugate complementation of the third factor. All permutations give the same value.

The paired powers $P_j=\omega^j/(j!\sqrt{\binom{12}j})$ of $\omega=\sum_{i=1}^{12} e_{2i-1}e_{2i}$ in a common orthonormal basis give, by counting,
$$
 f_{abc}=\binom{a+b}a\binom{12-b}a/\binom{12}a,\qquad
 R_{abc}=F_{abc}/f_{abc}\ge1 .
$$

**Theorem.** Put $F=F_{336}$ and $F_0=84/11=f_{336}$. Then
$$
 F_{345}\le(6/5)F\quad\Longrightarrow\quad F=F_0 .
 \tag{1}
$$
Under this hypothesis every maximizing triple for $(3,3,6)$ consists of simultaneous paired powers up to a common unitary and independent phases. Unconditionally,
$$
 \frac{84}{11}\le F_{336}<\frac{63}8,\qquad
 \frac{60}{11}\le F_{237}<5.5345,\qquad
 \frac{70}{11}\le F_{246}<6.72 .
 \tag{2}
$$
The previous upper bounds were $8.3,5.675,6.817$ [P].

**Consequence.** A strict violation at $(3,3,6)$ forces $R_{345}>(36/35)R_{336}$ since $f_{345}=98/11$. By [M, (3)] only $(3,3,6)$ and $(3,4,5)$ could have the largest positive relative excess in 24 orbitals. Thus **only $(3,4,5)$ can have it**. More explicitly, if $R_{345}=1$ then (1) applies, and the other three unsettled values and their equality cases follow by [M, (1)] and [T, (1)]. The other positive triples have an entry one [R], two entries two [E], or are balanced [B]. This reduces the inequalities to one case but does not prove its sharp value.

# A mixed trace inequality

The new ingredient uses the two-copy decomposition and the lift of reduced matrices simultaneously on three ordered pairs of forms. The notation below is local to this section.

Use the split matrix $(A_i)_{I,J}=\langle e_I e_J,A\rangle$, $|I|=i$, $|J|=\deg A-i$, and put $R_i(A)=A_i A_i^*$, $\rho_A=R_1(A)$. Define
$$
 T_i(A,B)=\operatorname{Tr}(R_i(A)R_i(B)).
$$
For complex unit forms $X,Z$ of degrees $6,12$, assume
$$
 2\rho_X+\rho_Z=I,\qquad
 \|X^2\|^2=\|XZ\|^2=F\ge F_0 .
 \tag{3}
$$
Then with $p=T_2(X,X)$ we claim
$$
 2p-T_2(X,Z)\ge 3(F-F_0)-1/80 .
 \tag{4}
$$
We give all rows for a rational certificate.

## Nonnegative coordinates

Take $A,B$ of degrees $a,b$ (here ordinary degrees, $a\le b$, $a+b\le24$). On the tensor product of exterior algebras let
$$
 E=\sum_i L_{e_i}\otimes\iota_i,\qquad
 \iota_i=L_{e_i}^* ,
$$
where $L$ denotes exterior multiplication by the subscript.
As in [T, Moving indices between two copies], $E^*E-EE^*$ is the second degree minus the first, by anticommutation in each factor. At bidegree $(a,b)$ decompose $A\otimes B$ into the orthogonal subspaces obtained by applying $E^{a-j}$ to $\ker E^*$ in bidegree $(j,a+b-j)$, $0\le j\le a$. Let $m_j\ge0$ be the squared component norms, summing to one.

Indeed recursively split off $\ker E^*$ from $\operatorname{ran}E$. For a starting vector $v$ as above, $E^* E^r v=r(a+b-2j-r+1)E^{r-1}v$. Moving adjoints proves orthogonality also after further raising, and gives, for $0\le l\le b$,
$$
 \begin{aligned}
 S_l&=\|(E^l/l!)(A\otimes B)\|^2
 =\sum_j \binom{b-j}l\binom{a-j+l}l m_j\\
 &=\sum_{i\le\min(a,l)}(-1)^i\binom{b-i}{l-i}T_i(A,B).
 \end{aligned}
 \tag{5}
$$
Use zero for out-of-range binomials. For the last line expand $E^l/l!$ as the sum of $L_{e_I}\otimes L_{e_I}^*$ over $l$-subsets up to a common sign. Fixing the second output determinant of degree $b-l$ gives $A$ times its removal from $B$, up to sign. Apply the split product formula and sum over these removals as in [A, (1)–(2)], counting $\binom{b-i}{l-i}$ choices in the second split column. In particular $\|AB\|^2=S_b=\binom{a+b}a m_0$.

Thus $T_i$ has the following coefficient in column $j$:
$$
 t_i(j)=\sum_{l=0}^i(-1)^l\binom{a-j}l\binom{b-j}l\binom j{i-l}.
 \tag{6}
$$
To check, sum with weights $(-1)^i\binom{b-i}{s-i}$ over $i\le s$. For fixed $l\le b-j$ the inner sum is the coefficient of $x^{s-l}$ in
$(1+x)^{b-l}(1-x/(1+x))^j$, giving $\binom{b-j-l}{s-l}$. The remaining sum gives $\binom{b-j}s\binom{a-j+s}s$ by Vandermonde. This triangular inversion proves (6).

For $A=B$ of even degree, $T_a=1$ and $t_a(j)=(-1)^{a-j}$. Thus all odd $j$ have zero mass. We use **all** $j$ for the mixed pair.

## Positive Gram matrices

For an operator on forms define $\mathcal C(K)=\sum_i\iota_i K\iota_i^*$ and let $\mathcal D$ be its Hilbert–Schmidt adjoint. As in [T, Lifting the reductions], decompose
$$
 R_i(A)=\sum_{l=0}^i
 \frac{\binom{a-l}{i-l}}{\binom{24-2l}{i-l}}\,
 \frac{\mathcal D^{i-l}}{(i-l)!} A_l^0,\qquad
 \mathcal C(A_l^0)=0 .
$$
Here we use $i\le5$. Indeed $\mathcal C R_i(A)=(a-i+1)R_{i-1}(A)$ by counting, and $\mathcal C\mathcal D-\mathcal D\mathcal C=24-2l$ on degree $l$. Thus subtracting the terms $l<i$ leaves the indicated kernel component. Moving adjoints gives orthogonality and squared norm factor $\binom{24-2l}{i-l}$ for the divided lift.

Consequently $M_i(A,B)=\langle A_i^0,B_i^0\rangle_{\rm HS}$ has coefficient $w_i(j)$ given by
$$
 w_i=t_i-\sum_{l<i}
 \frac{\binom{a-l}{i-l}\binom{b-l}{i-l}}{\binom{24-2l}{i-l}}\,w_l .
 \tag{7}
$$
The matrices are Hermitian, so the Gram entries are real. In particular
$$
 d^2 M_i(X,X)-2d M_i(X,Z)+M_i(Z,Z)\ge0
$$
for any real $d$. By (3), $Z_1^0=-2X_1^0$.

## The 18 columns

Take three blocks of columns $(a,b,j)$ with labels $x,y,z$ also denoting the respective zero-one block indicators:
$$
\begin{array}{c|c|l}
 & (a,b)& j\\\hline
 x &(6,6)&0,2,4,6\\
 y &(6,12)&0,1,2,3,4,5,6\\
 z &(12,12)&0,2,4,6,8,10,12 .
\end{array}
$$
Use the nonnegative masses of $(X,X),(X,Z),(Z,Z)$ in these blocks. Put $f=\binom{a+b}a{\bf1}_{j=0}$. Compute (6)–(7) in each column. The target row is $B=(2x-y)t_2$. Use the following twelve rows $A_1,\ldots,A_{12}$, in order:
$$
 x,\quad y,\quad z,\quad (y+2x)w_1,\quad (z-4x)w_1,\quad
 (x-y)f,\quad x(f-F_0),
$$
followed by $(d^2 x-2d y+z)w_i$ for
$$
 (i,d)=(2,19/10),(3,-7),(3,-6),(5,-24),(5,-25).
$$
After summation against the masses, the target gives the left side of (4), rows one through seven give $1,1,1,0,0,0,F-F_0$ by (3), and the last five give nonnegative numbers.

Determine $c_i$ by imposing $B=\sum_i c_i A_i$ on all columns **except**
$$
 (y,1),(y,5),(z,0),(z,2),(z,4),(z,10)
$$
in block notation. This nonsingular rational system gives
$$
 c_1+c_2+c_3=-\frac{6683860102515}{650480145807976}>-1/80,\quad
 c_7=\frac{31271737117257}{10284271079968}>3 .
$$
All of $c_8,\ldots,c_{12}$ are positive, and on the six excepted columns $B-\sum_i c_i A_i$ is positive in every entry. Here and below verifyreduction.py checks the finite arithmetic. Concretely, transpose the retained columns into twelve equations, augment by the target, then in each variable use the first remaining nonzero pivot, divide its row by the pivot and eliminate that variable in the other eleven rows. Substitute the resulting last column in the six residuals. Multiplying by the masses now proves (4).

# Diagonal reduction and two regimes

For fixed $Z$ the supremum over two six-forms may be taken on the diagonal by $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram identity. Take a maximizing triple $(X,X,Z)$ phased so $[X^2 Z]=\sqrt F$. For fixed other slots each functional is $\sqrt F$ times inner product against its maximizing input, by Cauchy–Schwarz. Hence (3) holds: products have the complementary norms, and testing occupation of an orbital in each slot counts it once in the volume.

We prove a contradiction in each of the following regimes:
$$
\begin{array}{c|cc|l}
 & H & L &\text{assumption}\\\hline
 I &84/11&6/5& F_{345}\le(6/5)F,\quad X\text{ not paired}\\
 II &63/8&4432631/3415500& F\ge63/8 .
\end{array}
$$
Both give $F\ge H$, $F_{345}\le LF$, and $X$ not paired. In II use [P], $F_{345}\le31028417/3036000$, and $H>F_0$.

Use an orthonormal eigenbasis $g$ of $R_2(X)$, and for each member put
$$
 u=\|L_g^*X\|^2,\quad t=\operatorname{Tr}\rho_g\rho_X,\quad
 d=\|g Z\|^2=2t-1+\|L_g^* Z\|^2,\quad
 f=(u-d/5)^2/d
$$
with $f=0$ if $d=u=0$. By [U, Directional and moment bounds] and [S, (6)],
$$
 0\le u\le5/2,\qquad 2t-1\le d\le6-5t,\qquad
 d\le L-1+(2-L)t+Lu,\qquad d\le t+21/(4u)\quad(u>0).
 \tag{8}
$$
For clarity the transfer uses $F\|L_g^*Z\|^2=\|X(gX)\|^2\le F_{345}(1-t+u)$. The final estimate in (8) uses a squared nearest paired overlap $P\le1/4$ for $X$. We check the weak endpoint $F=F_0$ separately since [U] assumes a strict excess.

Indeed if $1/4<P<1$, write $w$ for the fraction of the nonconstant squared mass in level one in a nearest basis, and $Q=|\langle P_6,Z\rangle|$ there. Testing the $Z$ and $X$ functionals on $P_6,P_3$ as in [U] gives, also without strict excess,
$$
 Q\le P+c(1-P),\qquad
 \sqrt P\le \sqrt P Q+\sqrt{r(1-P)(1-Q^2)},\quad
 c=(1-5w)/12,\quad r=(1+3w)/12 .
$$
The first uses $P-w(1-P)/3>0$. Thus $Q<1$, and squaring after subtraction gives $P(1-c)(1-r)\le r(1+c)$. This is impossible since $(1-c)(1-r)>0$ and
$(1-c)(1-r)-4r(1+c)=(1-w)(23-15w)/48\ge0$.
The alternative $P=1$ was excluded. Therefore the weighted bound of [U] applies: in paired coordinates for $g$ the weight sum $s$ satisfies $u s^2\le18+12P\le21$ and $d\le t+s^2/4$.

Write $v=\operatorname{Tr}\rho_X^2-3/2\ge0$. The sums over the eigenbasis from [U, (6)–(7)] are
$$
 \begin{aligned}
 &\sum u=15,\quad\sum d=66,\quad
 \sum(t-1/2)=0,\quad\sum u(t-1/2)=5v,\\
 &p=\sum u^2\ge p_0+Cv,\qquad
 p_0=75/11+(5/6)(H-F_0),\qquad C=80/63,\\
 &\sum f\le(3-4v+p)/H-9/25 .
 \end{aligned}
 \tag{9}
$$
In particular $d=0$ forces $u=0$ by $\sqrt F u\le\sqrt d\|X L_g^*X\|$. The contraction argument of [U] gives $F(\sum f+9/25)\le3-4v+p$, so substituting $H$ does not require any occupation floor. The lower bound on $p$ uses the lift through order three and $F\ge H$.

Now $\sum ud=10v+T_2(X,Z)$ by the formula for $d$ and the eigenbasis. Hence (4) gives the extra constraint
$$
 \sum(2u^2-ud)\ge3(H-F_0)-1/80-10v .
 \tag{10}
$$

# Scalar contradiction

Use row $j=1$ if at most one $u$ is at least $6/5$ and row $j=2$ otherwise. Divide the seven coefficients by $10^6$:
$$
\begin{array}{cc|rrrrrrr}
 &j&b&c&h&k&r&e&s\\\hline
 I &1&-65600&11700&470&11000&206100&-231650&56300\\
 I &2&-46600&8600&190&4200&131000&94000&37550\\
 II&1&-55550&10280&85&3800&183540&-170850&56050\\
 II&2&-40616&7682&47&1870&126990&48555&39130
\end{array}
$$
In each row we have
$$
 f\ge bu+cd+(h-ku)(t-1/2)+ru^2+e\,{\bf1}_{u\ge6/5}
          +s(2u^2-ud).
 \tag{11}
$$

Assuming (11), sum over all $g$. The indicator terms sum to at least $je$ by the two signs. Use (9)–(10), noting $r>1/H$, $s>0$. The lower bound exceeds the upper bound for $\sum f$ by at least $\Delta+\delta v$ where
$$
 \begin{aligned}
 \Delta&=15b+66c+je+rp_0+s(3(H-F_0)-1/80)-(3+p_0)/H+9/25,\\
 \delta&=C(r-1/H)+4/H-5k-10s .
 \end{aligned}
$$
The minima over the four rows are $\Delta=1036193/693000000$ and $\delta=10061/39690000$, both positive. This gives the contradiction.

## Finite check of (11)

At $d=0$ use $u=0$, $t\le1/2$. Otherwise set
$$
 w=ku-h,\quad U=h/k,\qquad A_0=1/25-c+su,\quad
 V=(2/5+b)u+(r+2s)u^2+e\,{\bf1}_{u\ge6/5}.
$$
The gap is $u^2/d+A_0d-V+w(t-1/2)$. Substitute $t\le(d+1)/2$ when $w\le0$, and the two lower bounds on $t$ from the last two estimates in (8) when $w\ge0$. This gives a lower bound $u^2/d+A d-B$ as follows:
$$
\begin{array}{c|c|c|c}
 &\text{range}&A&B\\\hline
 1&[0,U]&A_0+w/2&V\\
 2&[U,b']&A_0+w/(2-L)&V+wL(1+2u)/(2(2-L))\\
 3&[a',5/2]&A_0+w&V+w(1/2+21/(4u))
\end{array}
$$
Take $(a',b')=(2.05640,2.05660)$ in I and $(1.96074,1.96076)$ in II. Set $M=0.300$ except in II row 2 where $M=0.277$. All $A$ are positive and $0<U<M<6/5<a'<b'<5/2$.

* In range 1 check $4A-(2/5+b+(r+2s)u)^2>0$. In range 2 through $M$ check $4u^2 A-B^2>0$. This suffices by AM–GM.
* For the rest of range 2, and range 3, combining $d\le6-5t$ with the respective lower bounds on $t$ gives $d\le D=1+5Lu/(7-L)$ and $d\le D=1+35/(8u)$, respectively. Check $u^2-AD^2>0$ and $u^2+AD^2-BD>0$ to see that $u^2/d+A d$ decreases up to $D$ where it exceeds $B$. Multiply the two tests in range 3 by $u^2$. In range 2 above $M$ use $[M,6/5]$ and $[6/5,b']$ with the corresponding indicator held fixed on each closed interval.

For each indicated polynomial $G$ on $[a,b]$ expand
$$
 (1+x)^n G((a+bx)/(1+x))
$$
using degree bounds $2,4$ for the first two tests and $3,4$ for the endpoint tests in ranges 2 and 3. If all coefficients are positive this proves the sign including the endpoints. Otherwise bisect that interval and repeat on both halves. With intervals processed separately per polynomial this terminates with $39,34,69,73$ positive coefficients in the displayed row order. These rational steps prove (11). The program does not accept unresolved intervals.

# Equality and consequences

In (1), every diagonal maximizer has paired $X$, so $F=F_0$ and $Z$ is a phased $P_6$ in the same basis by norming the third slot. At an arbitrary maximum with inputs $X,Y,Z$, fix $Z$ and polarize. This produces a diagonal maximum for that same $Z$, so $Z$ is paired. With fixed $P_6$ the top bilinear direction in the other two slots is simple by the paired levels in [U]: the first positive-level relative factor for $(3,3)$ is $1/3$ and later ones are smaller. Thus the original $X,Y$ are both phased $P_3$ as well.

Regime II proves $F<63/8$. For $\Phi_m(R)=R(mR-2)/(6R+9)$ we have [M, (1)]
$$
 \begin{aligned}
 (60/11)\Phi_{38}(F_{237}/(60/11))-F_{237}&\le F,\\
 (70/11)\Phi_{41}(F_{246}/(70/11))&\le F+F_{345}.
 \end{aligned}
$$
The left sides are increasing above their respective trials [M]. At the proposed upper endpoints in (2) they exceed $63/8$ and $63/8+31028417/3036000$, respectively, by $176593/905277000$ and $71239/646668000$. This proves (2).

# Sources and dependencies

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp 22-orbital results](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/sharp22.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/extension.pdf); [B] [Balanced 24-orbital theorem](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/balanced24.pdf); [U] [Two six-forms](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/upper24.pdf); [T] [Two ten-forms](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/ten24.pdf); [S] [Stability and bounds](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/stability24.pdf); [M] [Two mixed comparisons](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/mixedcuts24.pdf); [P] [Phase test](https://github.com/DelicateNorman/pc-90157/blob/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb/phases.pdf).

The certificate in verifyreduction.py requires only Python with assertions and the included scalar.py. The separate checkreduction.py tests the two-copy formulas by determinant expansion and does not enter the proof.
