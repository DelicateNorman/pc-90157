---
title: "Sharp balanced Yang pairing in 72 orbitals by testing a square and a cube"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

On $\mathbb C^{72}$ take ordinary exterior multiplication, increasing determinants orthonormal, inner product linear in the second argument. Write $[\,]$ for the coefficient of unit volume. Set $p=24$, $m=36$, $N=72$.

**Theorem.** For arbitrary unit $p$-forms $A,B,C$,
$$
 |[ABC]|^2\le f=\binom{24}{12}^2\bigg/\binom{36}{12}=1181716172/202275.
$$
Equality holds if and only if the forms, up to separate phases, are all the unit normalization of $\omega^{12}$ in the same orthonormal basis, where $\omega=\sum_{i=1}^{36}e_{2i-1} e_{2i}$. The value follows by counting partitions of the pairs. By signed conjugate complementation on the third slot the first two slots test the split matrix in [Q]. Thus for 24 of 48 particles in 72 orbitals at trace $32247603683100$ this is the sharp largest eigenvalue. Precisely the normalized $\omega^{24}$ up to basis and phase attain it.

We strengthen the leading eigenvalue bound by testing on subsets of a paired basis. We then test the fourth and sixth projections of the same tensor on a square and a cube of a top direction. The joint estimate keeps the common errors together. For the third projection we need a further estimate using the smaller of two occupation bounds. Decimals below denote exact values.

# Setup

For a form $Y$ let $Y_i$ be its split matrix at sizes $i,\deg Y-i$, with entries $\langle e_I e_J,Y\rangle$. Use $R_i(Y)=Y_iY_i^*$, $\rho_Y=R_1(Y)$, multiplication $L_g$, adjoint removal $\iota_g$, and star defined by $[YZ]=\langle *Y,Z\rangle$. Write $F$ for the maximum squared volume.

By the diagonal reduction and multiplicity argument [B, The hypothetical maximum], we need only exclude a nonpaired diagonal maximizer. To recall the argument, maximize the sum of pairwise squared overlaps among maximizers. A nonproportional pair can be rephased to $\alpha U\pm\beta V$ with $U,V$ orthonormal, $\alpha,\beta>0$, $\alpha^2+\beta^2=1$. Replacing both by $U$ or both by $V$ preserves maximality by the triangle inequality applied to $\alpha^2U^2-\beta^2 V^2$. With probabilities $\alpha^2,\beta^2$ the overlap sum strictly increases on average. For equality repeat on the closed set of maximizers with a multiple largest singular value on fixing some slot: a nonproportional pair always gives this multiplicity on fixing the remaining slot, and both replacements keep it. A paired diagonal maximizer has simple top by the relative factors $\binom{12}j/\binom{24}j$ on the pair strings, at most $1/2$ for $j>0$ [A].

Suppose $X$ is a nonpaired diagonal maximizer with volume $\sqrt F$. Norming of the slot functional, then counting occupation of each orbital in the three slots, give
$$
 F\ge f,\qquad *(X^2)=\sqrt F X,\qquad \rho_X=aI,\quad a=1/3 .
$$
Put $R_i=R_i(X)$, $q_i=\operatorname{Tr}R_i^2$, $B=R_2$, and let $x=u_1\ge u_2\ge\cdots$ be the eigenvalues of $B$. Thus
$$
 q_0=1,\quad q_1=p/3,\quad q_i=q_{p-i},\quad
 n=\binom N2=2556,\quad t=\sum_i u_i=\binom p2=276,\quad q_2=\sum_i u_i^2 .
$$
Reflection is by signed transposition. Also set $n_0=\binom{2p}2=1128$.

# Tests on the leading directions

At a nearest paired power, rephase to have coefficient $x_0\ge0$. By [A, Upper estimates on four eigenvalues], the first nonconstant level contributes minus half its squared weight $y$ to the normalized repeated bracket with the paired power. Indeed the tangent to the special unitary orbit fills the positive real eigenspace of the primitive two-form bracket, by twice differentiating the norm and top power as there. Its dimension here is $72^2-1-36^2-36\cdot37=\binom{72}2-1$. Nearest-point orthogonality leaves the negative space. The next relative factor is $11/46<1/4$. Testing the norming equation at the paired power in absolute value gives
$x_0\le |x_0^2-y/2|+(11/46)(1-x_0^2-y)$.
Since $x_0<1$, either sign gives $x_0\le1/3$.

**Lemma.** Let $X$ be any complex unit 24-form on 72 orbitals with $\rho_X=I/3$. Suppose its absolute overlap with every equal paired power $P_{36,12}$ in every orthonormal basis is at most $1/3$, where $P_{m,k}=\omega^k/(k!\sqrt{\binom mk})$ with $\omega$ the sum of $m$ disjoint unit pairs. Then $x=\lambda_{\max}(R_2(X))<7.714$.

These hypotheses therefore hold for the proposed nonpaired maximum. The notation in the lemma is local; in particular $m$ may denote a reduced number of pairs and $n$ counts particles outside them.

## Coordinate bound

Suppose $x\ge H=7714/1000$. Choose a unit top eigenvector in paired coordinates [R, Lemma 5.7] $g=\sum_i r_i e_{2i-1}e_{2i}$ with $r_1\ge\cdots\ge r_{36}\ge0$. For one such pair $P$ write $g=rP+v$, $Z=\iota_P X$, $Y$ the part of $X$ avoiding both indices, and $z=\|Z\|^2\le a=1/3$. Then $\|Y\|^2=1-2a+z\le2a$. The eigenvector equation gives $(x-z)r=\langle Y,vZ\rangle$ and $x^2r^2\le a(x-\|\iota_v Z\|^2)$ by comparing the part of $\iota_g X$ avoiding the pair against $Z$ (the part containing the pair has squared norm $\|\iota_v Z\|^2$).

On the 70 complementary orbitals, each output of two-particle removal from $Z$ has 20 particles and blocks at least ten of the 35 paired coordinates. Cauchy on the at most 25 remaining terms gives
$\|\iota_v Z\|^2\le(25/2)\langle Z,\Gamma(\rho_v)Z\rangle$,
where the factor two counts both orbitals of each occupied pair. The commutator $[\iota_v,L_v]=\|v\|^2-\Gamma(\rho_v)$ now gives
$$
 (x-a)^2 r^2/(2a)\le \|vZ\|^2
 \le a(1-r^2)+(23/25)(x-3x^2r^2).
$$
Consequently $w_i=\sqrt{x}r_i$ satisfies
$$
 w_i^2\le T(x)=\frac{138x^2+50x}{639x^2-150x+75}\le T(H)
$$
by differentiation on $[7,\infty)$.

## Flat tests on fewer pairs

Take $d=0,1,2,3,4$, $m=36-d$. Write $U_d^{\rm act}=\|\iota_{\omega_m/\sqrt m}X\|^2$ on the first $m$ pairs. Orthogonal spectral expansion gives
$$
 \left(\sum_{i=1}^m w_i\right)^2\le m U_d^{\rm act}.
$$
We show the following upper bounds, respectively:
$$
 67/9,\quad1597/210,\quad27137/3570,\quad620297/81972,\quad119/16.
$$
Decompose by the number $n$ of particles on the last $d$ pairs; let $p_n$ be the squared weights, summing to one with mean $2d/3$. For $n$ even, let $y_n$ be the squared weight in the active paired line $P_{m,12-n/2}$ tensored with the entire outside space of degree $n$.

On the active part in degree $24-n$, write $24-n=2j+h$ where $h$ is the primitive degree in the pairing strings. The squared lowering factor is $j(m-h-j+1)/m$ by the commutator $[\iota_{\omega_m},L_{\omega_m}]=m-\deg$. Its maximum occurs at $h=0$ for even $n$, $h=1$ for odd $n$. At even $n$, all other levels lose at least one. Put $t=(24-n)/2$. The maximum is $t(m-t+1)/m$ for even $n$ and that value minus $1/2+1/(4m)$ for odd $n$. Thus $U_0^{\rm act}\le 25/3-(1-1/9)=67/9$. When $d=4$, all maxima are at most $121/16-3(n-2)/16$ by direct evaluation for $n=0,\ldots,8$. Averaging gives $119/16$.

For $1\le d\le3$, average the squared overlap with the full paired power over independent unit phases on the last $d$ pairs. Choose their basis by the canonical pair decomposition of the outside two-form multiplying $P_{m,11}$ in $X$. All its coefficients are on whole pairs, so the average includes all of $y_2$ with multiplier $\binom{m}{11}/\binom{36}{12}$. The outside vacuum and top degree always contribute in full. Precisely,
$$
 \sum_{n\in\{0,2,2d\}} b_n y_n\le1/9,\qquad
 b_n=\binom m{12-n/2}/\binom{36}{12}.
$$
Count distinct indices only. Set $b_n=0$ for other even $n$; in particular we make no simultaneous diagonalization assumption on the outside four-form at $d=3$.

Set $c_n=(n-2d/3)^2/(4m)$. The preceding level formulas and the mean of $n$ give
$$
 U_d^{\rm act}\le1/3+2m/9-
 \sum_{n\ \mathrm{odd}}(c_n+1/2+1/(4m))p_n
 -\sum_{n\ \mathrm{even}}\big((1+c_n)p_n-y_n\big).
$$
For $d=1,2,3$ respectively choose $(A,B,C)$ as follows:
$$
 (316/315,-52/105,3/2),\quad
 (3589/5355,-1157/7140,3/2),\quad
 (67/99,-16/99,20825/9108).
$$
For $0\le n\le2d$ check $A+Bn\le c_n+1/2+1/(4m)$ if odd and $A+Bn\le c_n+\min(1,Cb_n)$ if even. Then the total subtracted is at least $A+2dB/3-C/9$, proving the asserted bounds.

## Majorization

Write $U_d$ for the respective upper bounds and $[q]_+$ for the floor of $\sqrt q$ to eight decimal places plus $10^{-8}$. Define $S_0=0$, $S_j=j[T(H)]_+$ through $j=31$ and $S_{36-d}=[(36-d)U_d]_+$ for $0\le d\le4$. We have $\sum_{i\le j}w_i\le S_j$. The increments $v_j=S_j-S_{j-1}$ are decreasing in the weak sense, nonnegative. In units of $10^{-8}$ the first 31 equal 48241997 and the remaining five are 47222956, 37518754, 27386997, 23830899, 5609042. Thus
$$
 x=\sum w_j^2 \le\sum v_j^2=15426616738012541/2000000000000000 < H,
$$
by summation by parts against the decreasing nonnegative sequence $w_j+v_j$. This contradiction proves the lemma.

The coordinate argument also applies to any unit eigenvector at $v\ge1/3$: replace $x$ by $v$ and stop before taking the uniform bound at $H$. Thus
$$
 \rho_g\preceq G(v)I,\qquad G(v)=\frac{138v+50}{639v^2-150v+75}.
$$
It is decreasing and convex on $[1/2,\infty)$ by differentiation. For $v<1/3$ use $\rho_g\preceq I$.

## Two and three directions

For a row with $D=2$, $x\le H$ implies $x+u_2<L$. The last row means $u_3<H$.

$$
\begin{array}{c|rrr|rr}
D&H&L&e&\lfloor1000y_7\rfloor&\lfloor1000 B_{p,7}\rfloor\\\hline
2&5.150&10.110&.09561&5458&5396\\
2&5.550&10.130&.09643&5497&5399\\
2&6.000&10.160&.09898&5505&5408\\
2&6.450&10.210&.10317&5520&5422\\
2&6.910&10.280&.10942&5527&5443\\
2&7.120&10.330&.11269&5579&5454\\
2&7.290&10.380&.11546&5652&5464\\
2&7.515&10.430&.12028&5644&5480\\
2&7.714&10.470&.12548&5583&5498\\
3&4.100&12.300&.18109&6176&5687
\end{array}
$$
Indeed under a violation the top $D$ eigenvalues sum to at least $L$, and the sum of the corresponding one-body matrices is bounded by $eI$: use $G(H)+G(L-H)$ by convexity in the first nine rows and $3G(H)$ in the last. Apply the removal argument [A, Two, three and four directions]. For $d=p,p-1$ compute backwards from $B_{d,\lfloor d/2\rfloor+1}=0$:
$$
 c_{d,s}=1-\frac{2(s+1)}{s(m-\lceil d/2\rceil+s+1)},\qquad
 B_{d,s}=1+c_{d,s}B_{d,s+1}+(d-2s)e/s .
$$
All $c_{d,s}$ are positive. Starting with $y_1=L$ take six forward steps
$$
 y_{s+1}=\left(y_s-1-\frac{2Da\prod_{i=1}^s B_{p-1,i}}{s\prod_{i=1}^s y_i}\right)/c_{p,s}.
$$
As shown there, the ratio of summed squared removal norms at successive word lengths on $X$ is bounded above by $B_{p,s}$ and below by $y_s$ while these lower bounds stay positive. This uses the sphere average quotient $s+1$ independently of $D$. The six steps stay positive but $y_7>B_{p,7}$, a contradiction.

# A mixed trace bound

For a unit 25-form $Y$ set $b_i=\operatorname{Tr}(R_i(X)R_i(Y))$. Then
$$
 b_{22}\le48132010599479/47076402567<1023. \tag{1}
$$
Here are reproducible details. Use the divided transfer and strings of [C, (2)], moving one index at a time from $X$ to $Y$. In that formula the first degree is now $p=24$, the second $p+1$. The $b_i$ are convex combinations with common weights of the following columns, $0\le j\le24$:
$$
 b_i(j)=\sum_{v=0}^i(-1)^v\binom{p-j}v\binom{p+1-j}v\binom j{i-v}.
$$
Indeed the divided transfer of order $r$ has squared factors $\binom{p-j}r\binom{p+1-j+r}r$ by the commutator. Its squared norm is the sum of $(-1)^i\binom{p-i}{r-i}b_i$ over $i\le r$ by the split formula. This gives the columns by triangular inversion.

Let $I=(0,1,3,7,20,21,23,24)$ and $J'=(4,6,10,12,15,17,22,24)$. Solve
$\sum_{i\in I}c_i b_i(j)=b_{22}(j)$ for $j\in J'$. The matrix is nonsingular. For all 25 indices the left side is at least the right side; $c_i<0$ for $i=3,7,20,21,23$, $c_{24}>0$. These finite comparisons after clearing denominators are in verifybalanced72.py. Average, using $b_0=1$, $b_1=25/3$, $b_{24}=\|\iota_X Y\|^2\le1$ by testing $X$ multiplied by a unit orbital, and $b_i\ge0$. This gives (1) since $c_0+25c_1/3+c_{24}$ is the displayed fraction.

## Two contractions of a primitive multiplier

For maps between exterior powers use the common-index contraction $\mathcal C V=\sum_i\iota_{e_i}V L_{e_i}$ and its Hilbert--Schmidt adjoint $\mathcal D V=\sum_i L_{e_i}V\iota_{e_i}$. At degrees $d_1,d_2$ their commutator $[\mathcal C,\mathcal D]$ is $N-d_1-d_2$. Put
$$
 W_j g=gX,\qquad U=\mathcal D B,\qquad D=W_3^*W_3=U-R_3
$$
by the split formula and $\rho_X=aI$. Hereafter $D$ is this matrix. Let $A$ be the orthogonal projection of $R_3$ onto $\ker\mathcal C$. It is Hermitian. Write $\theta_3=\operatorname{Tr}A^2$, $s=\operatorname{Tr}(A^2 U)$. We show
$$
 \|\mathcal C(W_3 A)\|_{\rm HS}^2\le44s+137\theta_3 . \tag{2}
$$

To see the role of (1), consider the map from families of three-forms $z_I$, indexed by two-subsets, to 25-forms:
$$
 K(z)=\sum_{|I|=2} z_I (\iota_{e_I}X) .
$$
For a unit $Y$ as above,
$$
 \|K^*Y\|^2=\sum_{|I|=2,\,|J|=3}|\langle \iota_{e_J}Y,\iota_{e_I}X\rangle|^2=b_{22}.
$$
This is the split Gram identity on the common degree 22. Therefore $\|K\|^2\le1023$. Moreover
$$
 \tfrac12\mathcal C^2(W_3 A)e_i
 =\sum_{|I|=2} A(e_I e_i)(\iota_{e_I}X) .
$$
Indeed, the first contraction on a two-form input $v$ gives $-\sum_j A(e_j v)(\iota_{e_j}X)$ by $\mathcal C A=0$ and the odd degree three. In the second contraction the terms hitting $A$ vanish again after interchanging the two input indices. The two minus signs cancel and passing from ordered to increasing pairs gives the factor two. Since each three-subset occurs three times,
$$
 \|\mathcal C^2(W_3 A)/2\|_{\rm HS}^2\le 3\cdot1023\theta_3 .
$$

On maps from degree 3 to $p+3$ the squared factors of $\mathcal C$ and $\mathcal C^2/2$ on a string starting at input degree $j$ are respectively
$$
 (3-j)(46-j),\qquad \binom{3-j}2\binom{47-j}2
$$
by the commutator. For $j=0,1,2,3$ the first is at most 44 plus $2/45$ times the second. Thus the squared norm on the left of (2) is at most
$44\operatorname{Tr}(A^2D)+(6\cdot1023/45)\theta_3$.
This gives (2) since $D\preceq U$. Both the order-zero and order-one strings are included.

# Affine quantities

Define
$$
 S_r=\sum_{i=0}^{p-r}(-1)^i\binom{p-i}r q_i,\qquad
 \theta_i=q_i-\sum_{j<i}\frac{\binom{p-j}{i-j}^2}{\binom{N-2j}{i-j}}\theta_j .
$$
Use $X\otimes X$ in place of $X\otimes Y$ in the mixed trace calculation. Only even starting indices occur: the weight sum is one and the same sum with signs $(-1)^j$ equals $q_p=1$ by inversion. For $r=0,2,\ldots,p$ recover $\lambda_r$ in order from
$$
 S_r=\sum_{j=0,2,\ldots,r}\binom{p-j}{p-r}\binom{2p-j-r}{p-r}\lambda_j,
 \qquad Z_j=\binom{2p-2j}{p-j}\lambda_j .
$$
Thus $Z_j\ge0$ and $S_0=\|X^2\|^2=F$. Each $\theta_i\ge0$ is the squared norm of the primitive projection of $R_i$, consistently with (2): the divided contraction of order $i-j$ gives $\binom{p-j}{i-j}R_j$, and the corresponding divided lift from the primitive space has squared factor $\binom{N-2j}{i-j}$ [A].

Define $M_j g=(-1)^j *((\iota_g X)X)/\sqrt F$. As in [A, (5), (9); B, (2)],
$$
 W_j^*M_j=R_j,\quad \|M_j\|_{\rm HS}^2=S_j/F,\quad
 W_2^* W_2=B+aI,\quad \mathcal D M_2=2M_3+W_3/2 .
$$
These follow respectively by norming, the divided transfer, the split formula, and the three-removal product rule on $X^2$. Write
$$
 J=t^2/(t+na),\quad \mathcal S=(S_2-J(F-f))/f,\qquad
 \phi(v)=v^2/(v+a),\quad \eta(v)=v/(v+a).
$$
Cauchy--Schwarz on each eigenvector gives $S_2/F\ge\sum_i\phi(u_i)\ge J$, hence $\mathcal S\ge S_2/F$.

## Orthogonal projections

Write $\mathcal D^{[i]}=\mathcal D^i/i!$ and likewise for $\mathcal C$. For $0\le j\le6$ let $Y_j$ be the primitive projection of $M_j$. Put
$$
 t_{ji}=\binom{p-i}{j-i}\bigg/\binom{2p-2i}{j-i},\qquad
 c_j=t_{j0},\quad \tau=t_{42},\quad r=t_{64},\quad s_*=t_{62}.
$$
Then
$$
 M_j=\sum_{i=0,2,\ldots\le j} t_{ji}\mathcal D^{[j-i]}Y_i,
 \qquad \|Y_i\|_{\rm HS}^2=Z_i/F\quad(i\ \text{even}). \tag{3}
$$
Indeed $Y_0=W_0$ by norming. Moving a removal across the star and counting the indices left in the first factor gives $\mathcal C M_j=(p-j+1)M_{j-1}$ [B, Fourth-order projection]. Thus $\mathcal C^{[j-i]} M_j=\binom{p-i}{j-i}M_i$. Since the divided lift from the kernel in degree $i$ multiplies squared norm by $\binom{2p-2i}{j-i}$, projection gives the coefficients initially with both parities. Comparing squared norms to $S_j/F$ gives (3) by induction, including zero primitive part at odd indices. Here $\mathcal D^{[j]}W_0=W_j$.

# Joint test of the fourth and sixth projections

On each interval $l\le x\le u$ with $l\ge6$ in the certificate below, for every part marked by a positive multiplier, we will prove
$$
 \frac{Z_4+Z_6/4}{f}+\lambda\mathcal E\ge z,\qquad
 \mathcal E=\mathcal S-\phi(l)-\frac{(t-l)^2}{n_0-l-a}. \tag{4}
$$
The positive numbers $\lambda,z$ depend on the interval and part of the certificate. We give all details of how to bound the errors from the same leading direction in both tests.

Use paired coordinates of a unit top eigenvector $g$, with real nonnegative weights $r_i$. Write $L=L_g$, $H=\iota_g$, $b=x+a=\|LX\|^2$, $g_0=1/36$, $j_0=1-g_0$, $j_1=1-2g_0$ and
$$
 V=\Gamma(\rho_g),\quad g'=\sum r_i^3 e_{2i-1}e_{2i},\quad
 \gamma=\langle g,g'\rangle,\quad w=g'-\gamma g,\quad
 \Delta=LHX-xX,\quad J_g=(V-2a)X,\quad d=\|\Delta\|.
$$
Here $\Gamma$ is the sum of the single-orbital actions, diagonal in these coordinates. Define
$$
 e=G(x),\qquad o=\sqrt{g_0(e-g_0)},\qquad
 j=\sqrt2(24e-2a),\qquad z_0=o\sqrt{10.48-x+a}.
$$
Then $g_0\le\gamma\le e<2g_0$ and $\|w\|^2\le\gamma(e-\gamma)\le o^2$ by $r_i^2\le e$. By the two-direction bound and $w\perp g$, both $wX$ and $\iota_w X$ have norm at most $z_0$. Also $\|J_g\|\le j$ by the mean $2a$ and range $[2-48e,24e]$ of $V$ on $X$ [B, (5)]. Both $\Delta,J_g$ are orthogonal to $X$.

By Yang's theorem [R, Theorem 5.5], the squared operator norm of removing any unit two-form in degrees $24,26,28,30$ is at most, respectively,
$$
 h_0=25/3,\qquad h_2=26/3,\qquad h_4=161/18,\qquad h_6=55/6.
$$
These are $i(36-i+1)/36$ at degree $2i$. Use adjoints for creation. In particular $d^2\le h_0 x-x^2$, so $0\le d<5$.

## Moments of the powers

Write $\mathcal R_i=\|H^iX\|^2$, $\mathcal F_i=\|L^iX\|^2$, $E_v=\Delta+vJ_g$. The commutators $[H,L]=1-V$, $[H,V]=2\iota_{g'}$, $[V,L]=2 L_{g'}$ give for $i=2,3$
$$
\begin{aligned}
 LH^iX&=\alpha_i H^{i-1}X+H^{i-1}E_{i-1}-i(i-1)H^{i-2}\iota_w X,\\
 HL^iX&=\beta_i L^{i-1}X+L^{i-1}E_{-i}-i(i-1)L^{i-2}(wX),\\
 \alpha_i&=x-(i-1)a-i(i-1)\gamma,\qquad
 \beta_i=x+ia-i(i-1)\gamma .
\end{aligned} \tag{5}
$$
For example, commuting $H$ through $L^i$ produces $iL^{i-1}(1-V)-i(i-1)L^{i-2}L_{g'}$ in addition to $L^iH$. In the other direction use $HLX=bX+\Delta-J_g$ and commute $L$ through $H^i$. The commutators follow by the anticommutation relations or by counting in paired coordinates.

Write $(y,v)$ for the real part of the inner product. Pair (5) with $H^{i-1}X,L^{i-1}X$, respectively. Using $\iota_w X\perp HX$ and $wX\perp LX$ gives
$$
 \mathcal R_2=x\alpha_2+(\Delta,E_1),\qquad
 \mathcal F_2=b\beta_2+(E_{-1},E_{-2}).
$$
At order three substitute the order-two formulas for $LH^2X,HL^2X$ once more. With
$$
 \Psi(y,v,z)=(y,v)-2(z,v)-6(y,z)+12\|z\|^2
 =\|(y+v)/2-4z\|^2-\|(v-y)/2-2z\|^2
$$
the result is
$$
\begin{aligned}
 \mathcal R_3&=\alpha_3\mathcal R_2+\alpha_2(\Delta,E_2)
                       +\Psi(HE_1,HE_2,\iota_w X),\\
 \mathcal F_3&=\beta_3\mathcal F_2+\beta_2(E_{-1},E_{-3})
                       +\Psi(LE_{-2},LE_{-3},wX).
\end{aligned}
$$
For instance, the last term $-6(H^2X,H\iota_wX)$ on the removal side becomes $-6(HE_1,\iota_w X)+12\|\iota_w X\|^2$. The creation computation uses $LE_{-2}$ instead.

Put $A_i=x-(i-1)a-i(i-1)e$, $B_i=x+ia-i(i-1)g_0$. The following bounds keep the common $d$:
$$
\begin{aligned}
 R&=x A_2+d^2-dj,\qquad
 R'=A_3R+A_2d^2-2(x-a-2g_0)dj-(\sqrt{h_0}j+4z_0)^2/4,\\
 D_-&=b(b+a-2e)+d^2-3dj,\qquad D'_-=(D_-/b+1-28e)D_-,\\
 D_+&=\min\{bh_4,bB_2+(d+j)(d+2j)\},\\
 U_0&=B_3D_++B_2(d+j)(d+3j)+h_2(d+2j)(d+3j)\\
    &\qquad+\sqrt{h_2}z_0(8d+18j)+12z_0^2,\qquad D'_+=\min\{h_6D_+,U_0\}.
\end{aligned}
$$
Then $\mathcal R_2\ge R$, $\mathcal R_3\ge R'$, and
$$
 D_-\le\mathcal F_2\le D_+,\qquad D'_-\le\mathcal F_3\le D'_+ .
$$
Indeed, use the difference of squares for $\Psi$ on the removal side and triangle inequalities on the creation side. For $D'_-$ also use
$\mathcal F_3\ge\|HL^2X\|^2+(1-28e)\mathcal F_2\ge\mathcal F_2^2/b+(1-28e)\mathcal F_2$
by the commutator and Cauchy. The lower bounds are positive on the intervals used, as checked below.

For $Q_i=L^iX/\sqrt{\mathcal F_i}$, $i=2,3$, let $q,q'$ be the lengths of the components of $HQ_2,H^2Q_3$, respectively, perpendicular to $LX$. Their inner products with $LX$ are $\sqrt{\mathcal F_2},\sqrt{\mathcal F_3}$. We may bound $q,q'$ above by
$$
\begin{aligned}
 Q_*&=\min\{\sqrt{h_4-D_-/b},\, K_2/\sqrt{D_-}\},
     &K_2&=\sqrt{h_2}(d+2j)+2z_0,\\
 Q'_*&=\min\{\sqrt{h_4h_6-D'_-/b},\, K_3/\sqrt{D'_-}\},
     &K_3&=B_3 K_2+h_4\sqrt{h_2}(d+3j)+6h_4z_0.
\end{aligned}
$$
The first bounds follow by projection and Yang. For the second bounds, use (5) at $i=2$; at $i=3$ apply $H$ once more, retaining only components perpendicular to $LX$. In the scalar test on the entire rectangle we clip any negative radicand to zero, since a negative value already excludes actual data.

## Joint projection

Write $P_i=g^i$, $i=2,3$. The norm bounds are $\|P_2\|^2=2(1-\gamma)\le 2j_0$ and $\|P_3\|^2\le6j_0j_1$. For the latter, the squared norm is 36 times the third elementary symmetric polynomial of the $r_i^2$, maximized at equal weights by pairwise averaging.

Use a real orthonormal basis of two-forms beginning with $g$, followed by vectors $v_i$. Let $\Pi$ project onto $g$, $T=\bigwedge^2 G_g$ with $(G_g)_{ij}=\langle e_i e_j,g\rangle$. Then $T$ is real symmetric, $\|T\|\le e$ and $Tg=g'$. For a real two-form $v$, the product rule gives
$$
 \iota_v P_2=2(\Pi-T)v,\qquad \iota_v P_3=3g(\Pi-2T)v .
$$
Indeed for $v=e_i e_j$ the terms removing from two distinct copies involve $-(\iota_{e_i}g)(\iota_{e_j}g)$, with two and six ordered choices respectively. In particular, summing over $v=g,v_1,\ldots$ gives for maps $U_j$ on degree $j$ with output degree $p+j$
$$
\begin{aligned}
 (\mathcal D^{[2]}U_2)P_2&=2\sum_v ((\Pi-T)v)\,U_2v,\\
 (\mathcal D^{[4]}U_2)P_3&=3\sum_v g((\Pi-2T)v)\,U_2v,\\
 (\mathcal D^{[2]}U_4)P_3&=3\sum_v ((\Pi-2T)v)\,U_4(gv).
\end{aligned} \tag{6}
$$
The two ways to split $P_3$ agree by transposition since the exchanged degrees are even.

Write $c(y)=(t-y)/(n_0-y-a)$, $c=c(x)$, $v_*=\eta(x)-c$. Then
$$
 Y_2=(c-c_2)W_2+v_* W_2\Pi+E,
 \qquad
 \|E\|_{\rm HS}^2=S_2/F-\phi(x)-(t-x)c\le\mathcal E .
$$
This follows by projection using $W_2^* M_2=B$ and $\|W_2\|_{\rm HS}^2=n_0$. The sum of the two subtracted terms, as a function of $x$, has derivative $(\eta-c)(2-\eta-c)>0$ here. Moreover $Eg\perp LX$.

Pair the expansions (3) for $M_4,M_6$ evaluated at $P_2,P_3$ with $Q_2,Q_3$ respectively. The resulting left sides are $\mathcal R_i/\sqrt{\mathcal F_i}$ by $W_{2i}^*M_{2i}=R_{2i}$. **Multiply the first pairing by five and add the second.** Define
$$
 C_4=c_4+6\tau(c-c_2)+2\tau v_* j_0,\qquad
 C_6=c_6+15s_*(c-c_2)+3s_* v_* j_1 ,
$$
$$
 T_*=
 5\left(\frac R{\sqrt{D_+}}-C_4\sqrt{D_+}-2\tau v_* Q_* z_0\right)
 +\frac{R'}{\sqrt{D'_+}}-C_6\sqrt{D'_+}-6s_* v_* Q'_* z_0 .
$$
Both $C_i$ and $v_*$ are positive (directly on $6\le x\le7.714$). Subtract the $W$ terms, including those in $Y_2$. The remainder is at least $T_*$ in real part: the full lifts of $W_2$ give $6W_4,15W_6$. The $\Pi$ terms in (6) use $g-g'=(1-\gamma)g-w$ and $g-2g'=(1-2\gamma)g-2w$. For $wX$ use orthogonality to $LX$ and the bounds on $q,q'$.

The remaining right side is bounded above by
$$
 \sqrt{B_E\mathcal E}+\sqrt{B_4 Z_4/F}+\sqrt{B_6 Z_6/F}
$$
with
$$
\begin{aligned}
 B_E={}&\big[10\tau(j_0 Q_*+\sqrt{h_4}o)
 +3s_*(j_1 Q'_*+2\sqrt{h_4h_6}o)\big]^2\\
 &+378e^2(10\tau+6s_*\sqrt{h_6})^2,\\
 y_*={}&5+3r\sqrt{h_6}(j_1+2o),\\
 B_4={}&2j_0 y_*^2+36r^2 e^2\cdot435+24y_* r e o\sqrt{h_6},\qquad
 B_6=6j_0j_1 .
\end{aligned}
$$
Here is the calculation.

* The first two lines of (6) applied to $E$ give the bracket in $B_E$ for the column at $g$ by $Eg\perp LX$, using Yang for the $w$ terms. The remaining columns involve removals by $Tv_i$ on $Q_2$ and $HQ_3$. Since $\sum_i |Tv_i\rangle\langle Tv_i|\preceq e^2 I$, their sums of squared norms are at most $378 e^2$ and $378 e^2h_6$ respectively by the two-particle trace on 28-forms. Apply the triangle inequality on these columns and Cauchy--Schwarz with $\|E\|_{\rm HS}$.
* For $Y_4$ the testing functional is a Hilbert--Schmidt pairing with a sum of rank-one maps. Write $|u\rangle\langle v|$ for the map $z\mapsto u\langle v,z\rangle$. The sum is
$$
 |y\rangle\langle P_2|-6r\sum_i|\iota_{Tv_i}Q_3\rangle\langle gv_i|,
 \quad y=5Q_2+3r((1-2\gamma)HQ_3-2\iota_w Q_3).
$$
  Thus $\|y\|\le y_*$. On $g^\perp$ in two-forms multiplication by $g$ is a contraction, by $[H,L]=1-V$ and $Hv_i=0$. Hence the squared norm of the second term is at most $36r^2\cdot435e^2$ by the two-particle trace on 30-forms. For the cross term the real coefficients $\langle gv_i,P_2\rangle$ have sum of squares at most $4o^2$ since $HP_2=2(g-g')$. Apply Yang to the removal on $Q_3$ by the corresponding linear combination of $Tv_i$, of norm at most $2eo$. This gives the last summand of $B_4$.
* The $Y_6$ term uses just $\|P_3\|^2\le B_6$.

Consequently, by Cauchy--Schwarz and $F\ge f$, sufficient scalar tests for (4) are
$$
 T_*>0,\qquad T_*^2\ge z(B_4+4B_6+B_E/\lambda). \tag{7}
$$

## Verifying (7)

Use the interval data described below. For each row containing positive $\lambda$ start with $[l,u]\times[0,5]$ for $x,d$. Use interval endpoints outwards throughout. Use $G(l)$ for the upper occupation cap, $c(l)$ as an upper value and $c(u)$ as a lower one, with $v_*\le\eta(u)-c(u)$. In the positive terms of $R,R'$ take lower endpoints and in the subtracted terms take upper ones. For example, on $d\in[d_-,d_+]$ use
$$
 R\ge l(l-a-2G(l))+d_-^2-d_+ j_{\max},
 \qquad j_{\max}=\sqrt{2}(24G(l)-2a).
$$
Compute $D_+,D'_+$ from above, $D_-,D'_-$ from below, using lower numerators and upper denominators for lower positive ratios and the reverse for upper ones. Keep checking positivity where required. Enclose each square root by its floor to nine places and that floor plus $10^{-9}$.

If the tests on this rectangle do not yet hold for every required pair $(\lambda,z)$, bisect $x$ if six times its width exceeds the width in $d$, and bisect $d$ otherwise. Recompute using the subinterval endpoints. The precise elementary operations in boxesbalanced72.py give 9076 terminal rectangles with strict positive lower quantities and (7). The independent intervals72.py uses integer interval arithmetic on a grid of step $10^{-14}$ and subdivision into thirds. It verifies the same implications in 15994 terminal rectangles.

# Intervals and spectral error

Use the 43 closed intervals specified in balanced72.json. Each row has endpoints $l,u$, a sum bound $L$, a contact $h$ and a cap $M$ on an error defined below. The intervals cover $[0,7.714]$ in order, touching at endpoints. Row zero ends at $5.620$; rows 7--42 use (4). The meanings of $L,V,b,R$ from this point refer to this spectral calculation, not to the joint test.

Write
$$
 \alpha=(a/(a+h))^2,\quad d(b)=\frac a{(h+a)(b+a)},\quad
 z_b(v)=\eta(h)+d(b)(v-h),\quad
 Q_b(v)=(1-\alpha)v-\alpha h^2/a+\alpha(v-h)^2/(b+a).
$$
We have
$$
 2v z_b(v)-(v+a)z_b(v)^2=Q_b(v)+d(b)^2(v-h)^2(b-v).
$$
Put $W_0=q_2-2ht+nh^2$, $R_0'=\mathcal S-(1-\alpha)t+\alpha h^2 n/a$.
We define a matrix $V$ in an eigenbasis of $B$ and use
$Y=M_2-W_2 V$, $\epsilon=\|Y\|_{\rm HS}^2$. For eigenvalues $v=u_i$ with multipliers $V_i$, this error equals $S_2/F-\sum_i(2vV_i-(v+a)V_i^2)$.

**Row zero.** Take $b=b_*=4.2$, $W=W_0$, $d_0=d_1=d(b)$ and $V_i=z_b(u_i)$ on every eigenvector. Define
$$
 R=R_0'-\alpha W_0/(b+a)+d(b)^2\sum_{v=5.62,\,4.54}(v-h)^2(v-b).
$$
Since $u_3<4.1$ only the top two can contribute negative terms to the correction to $Q_b$. The function $(v-h)^2(v-b)_+$ is convex and nondecreasing on the nonnegative line. With both eigenvalues at most $5.62$ and their sum at most $10.16$, the loss is bounded by the sum at $5.62,4.54$ by increasing the sum to the limit and taking an endpoint.

**Other rows.** Take $b=L-x$, $b_*=L-u$, $W=W_0-(l-h)^2$, $d_0=d(u)$ and $d_1=d(b_*)$. Use $\eta(x)$ at the top and $z_b(v)$ on all others. The spectral bounds give $u_i\le b$ for $i>1$. For $l\le y\le u$ put
$$
 R(y)=R_0'-\alpha\left(\frac{W_0-(y-h)^2}{L-y+a}+\frac{(y-h)^2}{y+a}\right).
$$
Keeping $\phi(x)$ at the top gives the error bound below with $R(x)$. We may replace it by $R=R(l)$ or $R(u)$, whichever is larger. Indeed $R(y)$ is convex in $r=1/(L-y+a)$: the second derivative divided by $\alpha$ is
$4g'(y)/r^3+((L+2a)r-2)g''(y)/r^4$ with $g(y)=(y-h)^2/(y+a)$, nonnegative since $y\ge l>L/2$.

**Common conclusion.** Let $I$ be all indices for row zero and all except the first otherwise, and put $w_i=(u_i-h)^2$. We have
$$
 0\le\sum_{i\in I}w_i\le W,\qquad
 \epsilon+d(b)^2\sum_{i\in I}w_i(b-u_i)_+\le R . \tag{8}
$$
Also $V\succeq(\eta(h)-h d_1)I+d_0 B$, since all slopes, including $d(x)$ if the top is treated separately, lie between $d_0,d_1$.

# Third-order estimate

Suppose $R\le M$ and $W\le w$ with $w,\delta$ from the selected part of the row. Let $b^*=L-l$ except in row zero, where $b^*=b_*=4.2$. Set
$$
 \beta=3/2+3(\eta(h)-h d_1),\quad
 K=\frac{18(46/68)^2}{4\delta},\quad
 \kappa=\frac{1-G(b_*)}{b_*-1/2},
$$
$$
 H_*=\min\left\{w\kappa,\ \frac{w}{2b_*^2}+\frac{M}{(b_*-a)^2d(b^*)^2}\right\},\qquad
 P_*=\max\{11/d_0,K H_*\}.
$$
For row zero set $A_0=r_1=0$. Otherwise put
$$
 A_0=G(l)(u-h)^4d_0^2,\qquad r_1=G(l)(u-h)^2(d_0^2+d_1^2).
$$
In all rows set $A_1=r_1+w d_1^2 G(b_*)$. We claim
$$
 \left(\beta-\delta-\frac{137}{4P_*}\right)\theta_3
 \le P_* R+K(A_0+A_1 W). \tag{9}
$$

Indeed $W_3^*\mathcal D Y=2U-D(3I_3/2+\mathcal D V)$, where $I_3$ is the identity on three-forms. Also $D=(46/68)U-\mu I_3-A$ for a scalar $\mu$: $\mathcal C R_3=22B$, $\mathcal C U=68B$ plus a scalar matrix since $\mathcal C B$ is scalar. Pair with $A$, which annihilates scalars and all lifts. Taking real parts as in [A, (10)--(11)] gives
$$
 \beta\theta_3+d_0s
 \le \sqrt{(44s+137\theta_3)\epsilon}
   +\frac{46}{68}|\operatorname{Tr}(A U\mathcal D V)|.
$$
Here we used (2) and $3I_3/2+\mathcal D V\succeq\beta I_3+d_0 U$. Bound the first term by $P_*\epsilon+d_0s+137\theta_3/(4P_*)$.

For the second term set
$C_B=\mathcal C((B-hI_2)^2)$, $C_V=\mathcal C((V-\eta(h)I_2)^2)$ with $I_2$ the two-form identity. By [A, (13)],
$$
 |\operatorname{Tr}(A U\mathcal D V)|^2\le 9\theta_3\operatorname{Tr}(C_B C_V).
$$
This is the compression of the crossed blocks in the product of lifts: centering preserves the pairing, the direct lift is killed by $A$, and the two compressions together cost at most three in norm.

Write $\rho_i$ for the one-body matrix of a unit eigenvector at $u_i$; each has trace two. Then $C_B=\sum_i w_i\rho_i$, and in $C_V$ the terms carry additional factors $d(b)^2$ on $I$ and $d(x)^2$ at the separately treated top, if any. For $i\in I$,
$$
 \rho_i\preceq\left(G(b_*)+\kappa(b-u_i)_+\right)I_1 .
$$
Indeed interpolate between $1$ at $1/2$ and $G(b_*)$ at $b_*$, since $G(1/2)\le1$, $G$ is convex and $b\ge b_*$. Below the chord interval use $\rho_i\preceq I_1$, and above it use monotonicity. There is a second estimate with $r_i'=(b-u_i)_+$:
$$
 \rho_i\preceq\left(G(b_*)+\frac{r_i'}{2b_*^2}+\frac{(r_i')^2}{(b_*-a)^2}\right) I_1,\qquad i\in I .
$$
For $u_i\le a$ the squared term alone is at least one. For $u_i\ge b_*$ use monotonicity. On $[a,b_*]$ replace $r_i'$ by $b_*-u_i$, a decrease. To verify the resulting inequality for $G$, subtract $G(v)$ from the scalar on the right and cancel $b_*-v$; for each $b_*$ in the data the numerator and denominator after substituting $v=(a+b_* y)/(1+y)$ have nonnegative coefficients, with denominator positive. Equivalently multiply the cancelled numerator and denominator separately by $(1+y)^3$ on substitution. The endpoint $b_*$ follows by continuity.

For $i,k\in I$, the half trace of $\rho_i\rho_k$ is at most the **smaller** of the two scalar bounds, since both matrices are positive of trace two. In particular the excess over $G(b_*)$ is at most
$$
 \frac{r_i'+r_k'}{4b_*^2}+\frac{r_i'r_k'}{(b_*-a)^2}
$$
by $\min(r_i',r_k')^2\le r_i'r_k'$. Multiply by $d(b)^2w_i w_k$ and sum. By (8) the excess contributes at most
$$
 \left(\frac{w}{2b_*^2}+\frac{M}{(b_*-a)^2 d(b^*)^2}\right)(R-\epsilon)
$$
since $d(b)\ge d(b^*)$. The earlier chord estimate also bounds the contribution by $w\kappa(R-\epsilon)$. Use the smaller. If the top is treated separately, apply $\rho_1\preceq G(l)I_1$ on every term involving it. This adds at most $A_0+r_1 W$ by monotonicity of $(x-h)d(x)$ and $(x-h)^2d(x)$ for $x\ge l$. We get
$$
 \tfrac12\operatorname{Tr}(C_B C_V)\le A_0+A_1 W+H_*(R-\epsilon).
$$
Completing the square with $\delta\theta_3$ gives (9) since $K H_*\le P_*$.

# The finite certificate and conclusion

The accompanying **balanced72.json** is part of this proof. It consists of an array of column lists and an array of interval rows. Use zero-based numbering. Each row has fields
$$
 1000l,\ 1000u,\ 1000L,\ 1000h,\ I_W,\ \text{parts},\ 1000M,\ I_R .
$$
The sum bound $L$ comes from the direction table using a cap at least $u$. A part has entries $w,100\delta,100\lambda,1000z$, then the column-list indices for that part. The $w$ values are increasing in each row. A zero $\lambda$ omits (4). In $I_R,I_W$ and the indices of a part, use one index for row zero, otherwise first the left endpoint and then the right.

For each endpoint choice (just the single $R$ in row zero) expand the following targets:

1. $M-R$ using $I_R$.
2. $w_{\rm last}-W$ using $I_W$.
3. For each part, the left side of (9) minus its right side.

Use the constant one followed by the eleven columns from the specified list. A letter m with an index denotes $\theta$ with that index, and Z denotes $Z$ with that index. The other column labels mean:

* F: $F-f$.
* R: the chosen $R$.
* lo: $W$ minus the preceding limit $w$, taking zero as the preceding limit on the first part.
* z: the left side of (4) minus its right side, only for positive $\lambda$.

The first two targets do not use lo or z; the first does not even require R as a column. In particular there is no assumption on $W$ in verifying the initial limits.

Every target and column is affine in $q_2,\ldots,q_{12}$. Evaluate at zero and each coordinate vector, prepending $1,8$ and completing by reflection. For each target solve the resulting twelve by twelve system with the column evaluations on the left. Exact elimination gives 1179 nonsingular systems with strictly positive coefficients: the floor of $10^9$ times their minimum over all 14148 entries is 39. These small positive signs are sensitive to dropping small matrix entries in numerical searches. No floating-point signs are used in this certificate.

Now choose $R$ as in (8). Positivity for the first two targets implies $R<M$ and $W<w_{\rm last}$. Take the part whose closed interval of limits contains $W\ge0$. Its lo column is nonnegative; (4) supplies the z column when required. Thus all columns used for the third target are nonnegative, forcing strict positivity in contradiction to (9). This excludes a nonpaired diagonal maximum and proves the theorem including the equality statement.

Verification files are listed in README.md. In particular replaybalanced72.py independently reconstructs all coefficients in the two-copy string basis, using the alternating primitive projector. Tests on small exterior spaces in checkbalanced72.py check signs and normalization only.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/1dc66b51a62ac14b94b501c8a4eaaa82130bef6b) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [A] [Sharp balanced Yang pairing in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1dc66b51a62ac14b94b501c8a4eaaa82130bef6b/balanced54.pdf). [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/1dc66b51a62ac14b94b501c8a4eaaa82130bef6b/balanced60.pdf). [C] [Mixed trace estimate and the 66-orbital case](https://github.com/DelicateNorman/pc-90157/blob/1dc66b51a62ac14b94b501c8a4eaaa82130bef6b/balanced66.pdf).
