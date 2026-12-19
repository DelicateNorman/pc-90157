---
title: "Two outside pairs and Yang pairing in 70 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication with increasing determinants orthonormal. The inner product is linear in the second slot. Put $R_j(Z)=Z[j]Z[j]^*$ with $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=j$, $|J|=\deg Z-j$. The trace on unit inputs is $\binom{\deg Z}j$ as in [Q].

**Theorem.** For every complex unit 32-form $Z$ on $\mathbb C^{70}$,
$$
 \lambda_{\max}(R_{14}(Z))=\lambda_{\max}(R_{18}(Z))
 \le f=\binom{16}7\binom{26}7\bigg/\binom{35}7=\frac{17102800}{15283} .
$$
The maximizers are precisely the normalized sixteenth pairing powers, up to phase and orbital unitaries. Competitors are unrestricted. With [F,N,T], this covers the 14/18 split of 32 particles in even dimensions 34–62 and from 70 onward. Our remaining gaps at 32 particles are 14/18 at 64–68 and 16/16 at 56–88, even only. The general conjecture remains open.

Two constraints on a four-orbital complement come from keeping opposite phases together and testing the second harmonic against a skew form. To retain one-body information we charge the change of the leading mode to a deficit in the partial sums. A square-trace cutoff then allows the shifted spectral comparison to use smaller thresholds on parts of each interval.

# Proof of the theorem

Take $m=35$, half-degrees $j=(7,9,19)$ and unit inputs $A_i$ of degree $2j_i$. As in [U,S], maximize $F=|[A_0 A_1 A_2]|^2$ where brackets give the volume coefficient. For fixed $A_2$ the maximum is the common top eigenvalue in the theorem at $Z=*A_2$, by the singular value characterization. The trial of common normalized pairing powers gives $f$. Suppose a maximizing triple is not simultaneously paired. Normalize volume to $\lambda\sqrt f>0$, $\lambda\ge1$. Use the norming equations and the moves of [S]: one to three pairs $0\to1,0\to2,1\to2$, and just two or three pairs $1\to0$. Moves to 2 have short sum at most 15 [C]. Between the other slots the minimum becomes 4, 5 or 6 [U], except for the exchange of 7 and 9. Thus no 16/16 estimate is assumed. The self test at slot 0 uses [C].

Use $E_i=e_{2i-1}e_{2i}$, $\omega=\sum_i E_i$ and $P_{16}=\omega^{16}/(16!\sqrt{\binom{35}{16}})$ in any orthonormal frame. Let $\iota$ denote adjoint exterior multiplication. We will prove
$$
 a=|\langle P_{16},Z\rangle|\le K=0.2963,\qquad
 \|\iota_\omega Z\|^2\le U(a)
$$
in every frame, where $U(a)$ is the minimum of
$$
 272.85,\quad 270.50+68a^2,\quad 275.96-90a^2,\quad
 \max(271.32,277.07-120a^2).
$$
All decimals denote rationals.

# Four frequencies

We use [T, Four inequalities on the slice through A coupled phase test]. We specify all changes and how to check the continuous bounds. Write $s$ for the sum of real $d_i$ on a uniform 16-subset of the 35 positions, with $\sum d_i=0$, $\sum d_i^2=1$, $\nu=\mathbb E s^2=152/595$, $S=s/\sqrt\nu$. The maximum $|s|$ is bounded by $\sqrt{304/35}<2.948$. Use the real structure of [K,T] in a pairing frame, so real vectors have real coordinates on whole-pair determinants. Identify functions on the slice with whole-pair vectors as in [T]. Write $\Pi_l$ for the projection of primitive degree $2l$ restricted to this subspace. Set
$$
 g_l=[285-(16-l)(20-l)]/35,\quad A=0.04,\quad C=1.077,
 \quad b=Cg_2-1,\quad c=Cg_3-1.
$$
Here $b=541/35000$ and $c=4241/4375$. The sine polynomial $P$ has odd coefficients through degree nine
$$
 (17143937983831,-8371997637205,1203504772910,-75550935191,1949004531)/10^{13}.
$$
For each frequency in the following table take $F,H$ to be the corresponding odd and even polynomials in **harmonicphase70.py** (lists F,H through F4,H4, from constant through ninth coefficient, scaled by $10^{-13}$).
$$
\begin{array}{c|rrr|rrr}
t&10^5h_t&10^5s_t&10^5r_t&\mathbb E H&\mathbb E[sF]&\text{fourth}\\\hline
.76&92700&35678&970&927041025&180331853&-9695025\\
.60&95430&28960&391&954336019&146383055&-3905330\\
.70&93800&33231&709&938001744&167965554&-7079831\\
.50&96820&24470&192&968221482&123713371&-1918333
\end{array}
$$
The last three entries in each row are lower bounds in billionths. Verify
$$
 \begin{aligned}
 (\mathbb E[SP])^2-\|\Pi_0P\|^2/A-\|\Pi_2P\|^2/b-\|\Pi_{\ge3}P\|^2/c&>L=0.32178,\\
 \mathbb E H>h_t,\qquad \mathbb E[sF]&>s_t\sqrt\nu,\\
 (\mathbb E H)^2+(\mathbb E[SF])^2-44\|\Pi_1H\|^2-\mathbb E[H^2+F^2]&>-r_t .
 \end{aligned}
$$
Use [K,U,T]'s inclusion singular values with 35 positions, marked and Newton expansions (103, 7, 12, 103 terms), four independent draws, charging longer products by absolute values, and separate degree 20 on the signed cubes, or the rational orthant test. Each sign calculation uses 135751 sorted indices. The first lower bound rounded down in billionths is 321878326. The degree-28 Bernstein error test of [T] and independently the degree-30 translated Taylor test there give
$$
 |P-\sin(1.715 s)|<\epsilon=0.00151 \quad (|s|\le2.948),\qquad
 |H-\cos(ts)|,\,|F-\sin(ts)|<10^{-5}\quad(|s|\le3).
$$
The two upper error bounds for P in ten-billionths are 14994403 and 14994402. All polynomial checks use exact arithmetic.

For any global absolute paired overlap bound k write $V(k)=(k+\epsilon)^2/L$. For any rephasing of Z and its real or imaginary part B, the first polynomial estimate implies
$$
 \|B_1\|^2\le V(k)+ A\|B_0\|^2+b\|B_2\|^2+c\sum_{l\ge3}\|B_l\|^2, \tag{1}
$$
by diagonalizing the real first direction as S and using the sine difference of the paired tests and weighted Cauchy [T]. Use [A,U,S] for the initial two-body caps, the sum bound $3\sigma/(2-\sigma)$ and the first two paired coefficient bounds, with
$$
 (\sigma,\eta_0,\eta_1)=(0.710881850,0.719537084,0.657850358).
$$
For the last coefficient use [T, Bounding paired overlap] with $e=.0262$, $K=.2963$, the three binomial ratios of [S] at $m=35$ and (1) at the maximum overlap as k. There the imaginary first level vanishes. Check the positive denominators and take the lesser of the two price ratios in [T] (again the higher levels bind). The Schur quartic is strictly negative by degree-four Bernstein coefficients on eight intervals and independently by bounds on 4096 intervals. Thus $a\le K$, and $V(K)<.2757$.

In an arbitrary frame rephase the paired coefficient to $a\ge0$, and put $u=\|(\operatorname{Im} Z)_1\|$, $G_*=\sum_{l\ge2}g_l\|Z_l\|^2$. The squared gain is $285+35(a^2-G_*)$. Assuming it exceeds $U(a)$, for $a\in[l,h]\subset[0,K]$ let $M$ be the lower bound on $U$ from taking l in the increasing term and h in the decreasing terms. Then $G_*<g=h^2+(285-M)/35$. As in [T], (1) on the real part and then on both parts implies
$$
 r=1-(1+A)h^2-.2757-Cg<u^2,\qquad r<.2757 .
$$
Also $u^2\le(86/25)(K-l)$ by [V], checking the fourth moment of S by the negative slope formula and contrasts of sizes 1,17. If neither upper bound excludes the cell, verify $r>0$. Use the phase $e^{\mathrm i ts}$ with the direction of the imaginary first level. As in [T], use Cauchy with weight 45 on the real first level (hence 44 in the fourth test). The combined squared mass w above level one is at most $35g/33$, and $\|(\operatorname{Re} Z)_1\|^2/45+w\le B_*=(1-l^2-r+44(35g/33))/45$. Test that for some t
$$
 h_t l+s_t\sqrt r>K+.00002+\sqrt{r_t B_*},
$$
contrary to the paired bound and the fourth test. Verify with adaptive bisection and directed square roots at spacing $10^{-10}$ (113 cells); separately with 2963 equal cells and two squarings with sign checks. This proves the asserted gain bound.

# All four projections on six orbitals

Use [F]'s six-orbital setting. Let $A,D$ be scalars, $B,C$ exterior forms of degrees two and four in dimension six, and V a unit volume. Suppose
$$
 \left|A+\langle B,\omega\rangle+\langle C,\omega^2/2\rangle+D\langle V,\omega^3/6\rangle\right|\le1
$$
for every $\omega=\sum_{i=1}^3 z_i E_i$ with $|z_i|=1$ in every orthonormal frame. Set $d=\langle V,E_1 E_2 E_3\rangle,\ \eta=d z_1 z_2 z_3,\ b_i=\langle B,E_i\rangle,\ c_i=\langle *C,E_i\rangle$. By the complementary formula of [F] the expression inside the modulus is $A+\sum b_i z_i+\eta\sum\overline{c_i z_i}+\eta D$.

For every unit scalar $\xi$ one has
$$
 |A+\xi\bar D|^2+\|B+\bar\xi *C\|^2\le1 .
$$
In fact for any real $\phi$ fix $\eta=e^{2i\phi}\bar\xi$. The real part after multiplication by $e^{-i\phi}$ is
$$
 \mathrm{Re}\, e^{-i\phi}\left(A+\xi\bar D+\sum (b_i+\xi c_i)z_i\right).
$$
Choose a canonical basis for $B+\bar\xi *C$ with nonnegative coefficients $x_i=b_i+\xi c_i$. Put $r=|A+\xi\bar D|$. For each $i$, choose $\phi$ making the constant real nonnegative, put $z_i=e^{i\phi}$, and average the other two phases with their product fixed; this gives $r+x_i\le1$. For each pair $i\ne j$ set $z_i=z_j=e^{i\phi}$, and subtract the test with both phases negated, keeping the third unchanged. Half the real difference gives $x_i+x_j\le1$. Thus every pair in $(r,x_1,x_2,x_3)$ sums to at most one. If the largest is at most $1/2$, their squares sum to at most one. Otherwise the sum of squares is at most $t^2+3(1-t)^2$ where $t$ is the largest, again at most one by convexity on $[1/2,1]$.

Averaging over opposite $\xi$ proves the sharp bound
$$
 |A|^2+\|B\|^2+\|C\|^2+|D|^2\le1. \tag{2}
$$


## Equality in (2)

Fix $\xi$ again, diagonalize as above, and put $w_0=e^{-i\phi}, w_i=e^{-i\phi}z_i$. The product constraint becomes $w_1w_2w_3=(\bar\xi/d)w_0$. Choose $w_0$ initially to align the constant (arbitrarily if zero), and the other three initially one. Correct the phase of the product by changing the last three arguments by $\delta/4$ and the first argument by $-\delta/4$, where $|\delta|\le\pi$. The resulting real part is at least $(r+x_1+x_2+x_3)/\sqrt2$. This is a valid test: for the new $w_0$ choose $\phi$ with $w_0=e^{-i\phi}$ and put $z_i=e^{i\phi}w_i$. Thus $r+\sum_i x_i\le\sqrt2$.

This excludes the all-halves vertex. Alternatively if $t=\max(r,x_1,x_2,x_3)\le1/\sqrt2$ the sum of squares is bounded by $\sqrt2\,t$, and equality at $t=1/\sqrt2$ would require two entries $1/\sqrt2$, impossible by the pair-sum constraints. For $1/\sqrt2<t<1$ the earlier convexity argument gives strict inequality. Thus equality at fixed $\xi$ requires a single nonzero entry, of size one.

If the four-term bound is an equality then the fixed-$\xi$ bound is an equality for every $\xi$, by averaging that $\xi$ and $-\xi$. By continuity $r$ is either identically one or identically zero. In the former case $B=C=0$, and exactly one scalar is nonzero. In the latter case $A=D=0$, and $B+\bar\xi *C$ is a decomposable unit two-form for every $\xi$. Constancy of its norm implies orthogonality of $B,*C$ and $\|B\|^2+\|C\|^2=1$. Its exterior square vanishes identically in $\bar\xi$, so the two summands are decomposable when nonzero and $B\wedge *C=0$. Here a two-form of zero square is simple by its canonical form. For two nonzero summands their planes meet in a line and are distinct by orthogonality. Thus in a suitable orthonormal basis $B=b e_1e_2,\ *C=c e_1e_3$, with $|b|^2+|c|^2=1$. This also allows either summand zero. Conversely, the absolute value of the paired test is at most $|b|\,|\omega_{12}|+|c|\,|\omega_{13}|\le1$ by the unit row norm of the skew matrix of the pairing and the complementary formula. This proves sufficiency as well.

# A complement of four orbitals

For any choice of paired active positions, the **weighted norms** are obtained as follows. In outside degree $2j$ project onto the unit paired power on the n active pairs of half degree $16-j$. Take the norm of the remaining outside form times $\sqrt{\binom n{16-j}/N}$, with $N=\binom{35}{16}$. For three outside pairs the sum of the four squared weighted norms is at most $K^2$ by expanding the full pairing and using (2) after division by K. For two outside pairs the sum of all three squares is at most $K^2$ by canonicalizing the outside two-form and averaging independent pair signs. For four outside pairs one has the two bounds with $j=0,1,4$ and $0,3,4$ respectively [J]. One may also use $j=0,2,4$ with coefficient $6/70$ on the middle square: choose a random permutation of the eight outside orbitals before averaging signs. Six four-subsets of the seventy are retained on average.

## Opposite phases

Use the active pairing on 33 positions. Let $M_i$ denote total mass at outside particle count i. Set $G=\|\iota_{\omega_{33}}Z\|^2+M_3+2M_4$. Project the active even-degree sectors onto the corresponding active paired powers and scale by $\sqrt{\binom{33}{16-j}/\binom{35}{16}}$ at $2j$ outside particles. Write $A,B,C$ for the norms of the scalar, two-form and top contributions so obtained. Set $Y=\max(A,C),\ Z_*=\min(A,C),\ T=Y-Z_*$.

For a pairing on the last four orbitals multiplied by a common unit phase z, the overlap (choosing the convention linear in the test) is $a_0+z b_0+z^2 c_0$ with $|a_0|=A, |c_0|=C$. The average of the gains for z and $-z$ is at least G by the outside lowering gains 1 and 2 at outside degrees three and four, respectively. In a canonical basis of the projected outside two-form one can choose a cross pairing giving $b_0=0$, or use its canonical pairs with aligned phases to give $|b_0|=b\ge B$. Thus the first choice gives
$$
 G\le270.50+68T^2,\qquad G+90(Y+Z_*)^2\le275.96.
$$
The bound $G+90[(Y+Z_*)^2+B^2]\le275.96$ also holds, using the second choice and averaging the two signs with $a_0,z^2c_0$ aligned.

Split off $G\le271.32$. For $G\ge271.32$, $T^2\ge 0.82/68>0$ and $2Z_*\le Y$ by the last display (indeed $Y+Z_*\le3T$). The fourth gain bound yields, for $G>271.32$,
$$
 G+120(Y^2+5Z_*^2)\le G+120(Y+Z_*)^2\le277.07.
$$
Use the low branch at equality.

Choose z aligning the middle coefficient with the larger endpoint; this is possible also when the larger endpoint is the top degree. For the absolute overlaps $a_\pm$ at the two signs,
$$
 a_+^2-a_-^2 \ge 4b(Y-Z_*)\ge4BT.
$$
Using the decreasing affine bound at the plus sign and the increasing one at the minus sign gives
$$
 G\le273.23-180BT-11a_-^2\le273.23-180BT .
$$
Consequently $G+165 B^2<272.90$: otherwise the concave quadratic
$$
 \frac{180^2(272.90-G)(G-270.50)}{165\cdot68}-(273.23-G)^2
$$
would be nonpositive. Its values at $271.32,272.85$ are $174293/1870000$ and $45559/233750$ respectively. All bounds are valid with either endpoint dominant. The fourth-envelope row is used only in the two strict high branches.

In particular there are three cases: high G with A dominant, high G with C dominant, or $G\le271.32$. In the high cases $Z_*^2\le.00343665$ by $4Z_*^2\le(\sqrt{4.64/90}-\sqrt{.82/68})^2$.

# The second harmonic

Let $Z_i$ denote the sector with i particles outside the first 33 pairs. In this section level subscripts on a real part refer instead to full primitive levels. Use $A_0,B_0,C_0$ for the weighted norms just called A,B,C (local labels, distinct from the three inputs).
By (1), in every paired frame the real part X of every rephasing satisfies
$$
 \|X_1\|^2\le V+A\|X_0\|^2+\sum_{l\ge2}(C g_l-1)\|X_l\|^2
$$
with $A=1/25,C=1.078,V=.276$ and $g_l=[285-(16-l)(20-l)]/35$. This is weaker than $C=1.077,V=.2757$ from (1), since $g_l$ increases from $g_2>0$ on the remaining levels. For a full pairing let $\mathcal J$ be its induced real structure, and consider the operator
$$
 S=(1-285 C/35) I+(C/35)\iota_{\omega}^*\iota_{\omega}-(1+C+A)P,
$$
where P projects to the normalized full pairing line. The displayed real inequality is exactly $\langle X,SX\rangle\le V$ by the squared gains. Since S commutes with the real structure, maximizing over rephasings gives
$$
 \langle Z,SZ\rangle+|\langle\mathcal J Z,SZ\rangle|\le2V.
$$
Fix the active pairing and any outside pairing. Replace Z by $\sum t^i Z_i$ where $Z_i$ is the part at i outside particles and $|t|=1$, a change of orbital frame preserving the hypotheses. Averaging the Hermitian term and using the second Fourier coefficient of the bilinear term gives
$$
 |\langle\mathcal J Z_1,SZ_1\rangle+2\langle\mathcal J Z_0,SZ_2\rangle|
 \le2V-1+(C/35)(285-G)+(1+C+A)(A_0^2+2B_0^2+C_0^2)=:D_* .
$$
Here $A_0,B_0,C_0$ denote the three weighted norms called A,B,C above. We used the outside pairing's squared norm two and dropped the nonnegative gain from outside degree two.

Write $M_{ij}$ for the mass in outside degree i and active primitive degree j, $T_i=\sum_{j\ge2} M_{ij}$, and
$$
 L_{ij}=s(34-j-s),\qquad s=(32-i-j)/2 .
$$
Represent the $i=j=1$ component of Z by a $66\times 4$ coefficient matrix B, with a column for each outside orbital. The active vector in such a column is lifted by exterior multiplication by $\omega_{33}^{15}/(15!\sqrt{\binom{32}{15}})$, an isometry by the primitive formula. In the active paired frame denote the linear matrix part of the antiunitary by $J_0$ (on each pair $e_1\mapsto e_2,\ e_2\mapsto-e_1$). Put $P_1=B^t J_0B$, $a=1-15C/35=.538$. At i=1 the diagonal block of S is the scalar $1+C(L_{1j}-285)/35$ on each j. At j=1, if the outside antiunitary is $v\mapsto J_o\bar v$, then the normalized active lifts intertwine the real structures. The induced antiunitary sends B to $J_0\bar B J_o^t$. Thus after removing the scalar a the bilinear term is $\sum_{rs}(P_1)_{rs}\overline{(J_o)_{rs}}$, as $J_0^t=-J_0$ and $J_0$ is real. A pairing can maximize this to the nuclear norm by canonicalizing the skew matrix and aligning phases. At $i=0,2$ the cross term on the paired lines has absolute value at most $2\sqrt2 b\sqrt{M_{00}M_{20}}$ where
$$
 b=\left|\frac C{35}\sqrt{288}-(1+C+A)\sqrt{\binom{33}{16}\binom{33}{15}}/\binom{35}{16}\right|.
$$
On the remaining levels use the active gain at most 255 and outside gain at most two. Cross terms between the active lines and higher primitive degrees vanish. Thus
$$
 a\|P_1\|_*\le D_*+\sum_{j>1}|1+C(L_{1j}-285)/35|M_{1j}
 +2\sqrt2 b\sqrt{M_{00}M_{20}}+2(C/35)\sqrt{510T_0T_2}=:R .
$$
The two product terms admit the usual positive rational prices. Use $\sqrt2 b\le.072404$ and $C\sqrt{510}/35\le.695562$.

## Two traceless one-body probes

Split the 66 active orbitals into the first 62 and the next four (the middle group), preserving pairs. Split B by rows as $B_c,B_m$ and write $n=\|B_c\|_F^2$, $m_*=\|B_m\|_F^2$, $T=\sum_i T_i$. Denote $N_*=\|P_1\|_*$ (nuclear norm), and use $J_c,J_m$ for the two linear blocks of $J_0$, with $\Theta_m v=J_m\bar v$. Since $\|B_c^t J_c B_c\|_*\le n$ by trace-norm Cauchy, one has $\|B_m^t J_m B_m\|_*\le N_*+n$ by triangle.

There is a Hermitian one-body observable U supported on the middle group, odd for $\Theta_m$, of norm at most one, with expectation on Z of its summed action at least
$$
 m_*-n-N_*- M_{31}-2T.
$$
Indeed take the sign of $F-\Theta_m F \Theta_m^{-1}$, $F=B_m B_m^*$. Its contraction with F is half that difference's trace norm, at least $m_*-\|B_m^t J_m B_m\|_*$. This follows from the positive matrix inequality $\operatorname{Tr}(\sqrt F-\sqrt H)^2\le\|F-H\|_*$ applied to $H=\Theta_m F \Theta_m^{-1}$: $\operatorname{Tr}\sqrt F\sqrt H\le\|\sqrt F\sqrt H\|_*=\|B_m^t J_m B_m\|_*$ by polar decomposition. To see the matrix inequality put $L=\sqrt F-\sqrt H$ and test $F-H=L\sqrt F+\sqrt H L$ against the sign of L. The result is $\operatorname{Tr}|L|(\sqrt F+\sqrt H)\ge\operatorname{Tr}L^2$ by taking diagonal entries in an L basis. The summed action respects active primitive levels and acts there as on the unlifted primitive: $\mathrm i U$ extended by zero generates unitaries preserving the pairing since U is odd for its antiunitary. Thus the summed action commutes with raising and lowering, vanishes on degree zero and has norm at most one on degree one. On higher degrees at most two positive and at most two negative eigenvalues give norm at most two.

A second Hermitian observable W of norm one supported on the four outside orbitals, with two positive and two negative eigenvalues, has summed expectation at least
$$
 m_*-2n-N_*- T_1-M_{31}-T_3-2M_2,
$$
where $M_2$ is total mass in outside degree two. Choose positive eigenspace equal to the leading two eigenvectors of the outside reduction of the middle rows of B. Denoting the singular values of $B_m$ by $s_1\ge\cdots\ge s_4$, the contribution is $m_*-2(s_3^2+s_4^2)$. One has $\|B_m^t J_m B_m\|_*\ge2(s_3^2+s_4^2)$: in a singular basis its nuclear norm is that of $\operatorname{diag}(s) Q\operatorname{diag}(s)$ with Q unitary. Test against Q to lower bound by $\sum_{ij}s_i s_j|Q_{ij}|^2$, at least $2s_1s_4+2s_2s_3$ by rearrangement. The first rows cost at most n; outside observables do not mix active primitive levels. The remaining charges follow by the occupancy spectra.

Use $N_*\le R/a$ in both displays. These two probes each have Hilbert-Schmidt norm at most 2 and are orthogonal to each other and to the three number observables on pair 32, pair 33 and the four outside orbitals, after centering. For U this follows from oddness for the antiunitary on each preserved pair; for W from zero trace. Thus nonnegative combined prices on these estimates and arbitrary prices on the three number observables share a single one-body Cauchy cost. No commutativity between the state and these observables is required.

# Simultaneous bounds on three partial sums

Use $D=R_2(Z),\ \rho=R_1(Z),\ \mu=16/35,\ \Delta=\operatorname{Tr}(\rho-\mu I)^2$. Take a unit eigenmode of D of eigenvalue y and choose its canonical pairs, with coefficients $a_i$ nonnegative decreasing. In this section put $c_i=\sqrt y\,a_i,\ S_j=\sum_{i\le j}c_i$. Let $p_i$ be the mean of the two occupations at position i, and $P_i=p_i-\mu$. Write $b$ for the vector of 31 zeros followed by $-.018,-.0245,-.0315,-.0315$. Assume here $\Delta\le\gamma$ and $b\cdot P\le\nu_*$.

We bound $(1-f)S_{31}+(f-g)S_{32}+g S_{33}$ for $0\le g\le f\le1$ by testing D on
$$
 \omega_{31}+f E_{32}+g E_{33}.
$$
The square of the partial-sum combination is bounded by the squared lowering gain $L(f,g)$ on Z. The following finite calculation upper bounds that gain. The first 31 pairs are the core. Call the next two positions the middle and the final two the outside as in the preceding section.

## Row order for planes70.jsonl.gz

Each record is $[j,5f,5g,10^6 x]$ where j identifies cases 1,2,3 from the opposite-phase argument. The entries of x are multipliers. Take every inequality with the operator on the left and its scalar charge on the right. The projection rows refer to squared weighted norms. The notation $G,A_0^2,B_0^2,C_0^2$ and masses likewise denotes either quadratic forms or their values. Set $Q=A_0^2+C_0^2$, $H=Q+B_0^2$.

* Start with eleven rows with charge $K^2$. Take H for the first 33 pairs with middle signs $(+,+),(-,+),(+,-),(-,-)$. Take the full four-term sum (2) for the core plus just position 32 with either sign, then just 33 with either sign. Take the three four-outside-pair rows in the order already given.
* Take $G,\ G-68Q,\ G+90H,\ G+M_2/3$ with charges $272.85,270.50,275.96,272.85$. For the last average over random outside pairings: averaging independent signs, then permuting the four orbitals, retains on outside degree two a fraction $2/6$.
* Use the two one-body probe bounds above, writing their respective lower bounds as $X-N_*$. Substitute $N_*\le R/a$ and take the form $aX-[R-(2V-1)]$, with charge $2V-1$ **plus** a times the corresponding one-body expectation. For the two product terms in R use
$$
 .072404(t M_{00}+M_{20}/t)+.695562(s T_0+T_2/s).
$$
Use all $(t,s)$ with s varying fastest. For the first probe use $(.15,.5,2,8)$ and $(.5,1,2)$; for the second use $(.2,1,5)$ and $(.5,1.5)$ respectively. Recall here $a=.538,\ V=.276$.
* In cases 1 and 2 let $Y,Z_*$ be the larger and smaller endpoint norms in that case. Use
$$
\begin{aligned}
 -G&\le-271.32,&G-68Y^2&\le270.50,\\
 Z_*^2&\le.00343665,&G+165B_0^2&\le272.90,\\
 G+120(Q+4Z_*^2)&\le277.07,&G+90(H+2Z_*^2)&\le275.96 .
\end{aligned}
$$
In case 3 use only $G\le271.32$ here.
* Use $b\cdot P\le\nu_*$. Finish with the occupation numbers on position 32, position 33, the four outside orbitals, and the identity. Their four multipliers $s,t,w,r$ are unrestricted; all earlier multipliers must be nonnegative.

Form the constant cost by summing all charges with their multipliers, omitting the two one-body expectations and using $32(s+t+2w)/35+r$ for the last four. Add
$$
 \sqrt{\gamma\left\{2\left[s^2+t^2+2w^2-(s+t+2w)^2/35\right]
 +4(.538)^2(u^2+v^2)\right\}},
$$
where u and v sum the first and second probe multipliers, respectively. This last cost follows by centering and Hilbert-Schmidt Cauchy, as the probes have the stated orthogonality to the three number observables. The separate row $b\cdot P\le\nu_*$ already has its own scalar charge.

## Block verification

Verify that the combination of the left sides strictly dominates $L(f,g)$. Separate outside degree $l=0,\dots,4$, middle single flags $i,j=0,1$, and primitive degree $u=0,\dots,31$ on the core. Omit parity mismatches. Use indices $(s,t)$ with $0\le s\le1-i,\ 0\le t\le1-j$ for the middle whole occupations and put
$$
 r=(32-u-i-j-l)/2-s-t,\qquad 0\le r\le31-u,\qquad D_{st}=\binom{31-u}{r}.
$$
Use the core divided powers on an orthonormal primitive basis, the ordinary middle determinants and any outside basis of degree l. Since all actions in the comparison act as identities on unmarked multiplicities, only the indicated small matrices are needed. The diagonal metric is $D_{st}$. For lowering, the three terms from each index have coefficients $32-u-r,f,g$: decrease r, s or t by one, omitting negative outputs. Take their Gram with the output metric. The full active lowering uses $f=g=1$; add $\max(0,l-2)$ times the metric to get G.

For a weighted projection on the core plus any of the middle positions, require $u=0$, no singles within those positions, agreement in all middle occupations outside that projection, and the specified outside degree relative to it. Use the product of the two diagonal metric entries divided by N times the middle signs of the differing positions. This follows by expansion in determinants. When $l$ is even the projection onto the leading active level is the unsigned H divided by $\binom{33}{16-l/2}/N$. When odd it requires $u+i+j=1$ and its matrix is the product of the metric entries divided by $\binom{32}{(31-l)/2}$ by the primitive lift. At $l=1$ the leading component is in the middle rows exactly for $u=0$. The absolute-value sum in R at $l=1$ is evaluated by the active gain and leading projector: on primitive degrees at least three its sign before absolute value is negative. Occupation rows use the diagonal values $2s+i,2t+j,l$ with the metric.

There are 304 blocks per record, 663 pivots. Independently use the reciprocal metric, obtain the lowering Gram by its diagonal and single moves, and compute the leading projector as the spectral polynomial taking value one at the largest nominal gain and zero at the remaining primitive gains. Explicitly, for gain operator T in this metric use $\prod_{j>l\bmod 2}(T-L_{lj}I)/(L_{l,l\bmod 2}-L_{lj})$ over allowed primitive degrees. The order of elimination is reversed. The 315 records, five choices for each case and each of the 21 directions, give 208845 positive pivots in either verification. Use the least resulting upper bound for each case and direction separately.

# Occupation intervals

The table gives closed bounds $\alpha\le\Delta\le\gamma$, with $\gamma=0$ meaning **no upper bound**, and the main spectral cutoff $x_0$. On the first row use the initial cap d on D from [A,U]. Otherwise put $d=(11200-h)/1225$.
$$
\begin{array}{rrrrrr}
1000\gamma& h&1000\alpha&10000t&100a&100x_0\\\hline
0&0&1200&460&66&535\\
1200&910&600&537&66&408\\
600&935&400&374&66&392\\
400&946&265&304&66&385\\
265&955&195&246&66&378\\
195&969&150&211&66&375\\
150&980&131&20&78&372\\
131&983&120&20&78&371\\
120&984&110&20&78&370\\
110&985&100&3&78&369\\
100&986&91&3&78&368\\
91&987&83&3&78&367\\
83&988&76&3&78&366\\
76&989&70&3&78&366\\
70&990&65&3&78&365\\
65&991&60&3&78&365\\
60&991&55&3&78&364\\
55&992&50&3&78&363\\
50&993&45&3&78&363\\
45&994&40&3&78&362\\
40&995&35&3&78&361\\
35&996&30&3&78&360\\
30&997&25&3&78&360\\
25&998&20&3&78&359\\
20&999&15&3&78&358\\
15&1001&10&3&78&356\\
10&1003&5&3&78&355\\
5&1006&0&3&78&353
\end{array}
$$

## Individual prefixes and joint planes

We prove $D\preceq d I$ in the bounded rows. Suppose $y\ge d$. Later we also use this calculation at $y\ge d-.05$ for $\gamma\le.15$. Write $d'$ for the respective lower bound. Use the following upper bounds on $S_j$:
$$
 \begin{aligned}
 &S_0=0,\quad S_{34},S_{35}\le \sqrt{272.85},\\
 &P=\mu+\sqrt{\gamma(35-j)/(70j)},\qquad
 F_y(p)=\frac{(p+.9 y)p(1-p)}{y^2[.9+.1p]-(2y-1)p^2},\\
 &S_j\le j\sqrt{d' F_{d'}(P)}\ \ (P\le13/25),
 \quad S_j\le j\sqrt{19d'/[80(d'-1)]}\ \ \text{otherwise},\qquad 1\le j\le30 .
 \end{aligned}
$$
Use [S, (1),(2)] and [T, Partial sums] at $q=20$. Here $y F_y(p)$ is decreasing for $y>1$ by dividing the fraction by $y^2$ (the numerator decreases and the denominator increases). The supporting tangent at P is verified by the double-root test as in [S], or by the second-derivative test there. In the first calculation move $1/j$ out of the first root and put $j^2$ inside the second. Reverse these choices in the replay.

For $5\le b'\le11$, $n=35-b'$, also use [T]'s outside occupation bound
$$
 S_n^2\le G_i-2is+32sb'/35+|s|\sqrt{2\gamma b'n/35},
$$
where $G_i=(16-i)(n-15+i)$, $s=(G_{i+1}-G_i)/2,\ 0\le i<b'$. The replay checks every primitive degree and includes the factor $s^2$ inside the root. In all these prefix computations including the planes round roots up to the next grid value, at spacings $10^{-12}$ and $2^{-46}$ respectively. When a root is used to bound a subtracted term the direction is of course chosen to enlarge the feasible interval.

Let $S_*=15.6$. If $S_{31}\le S_*$, use also $S_j\le S_*+(j-31)z$ for all j with $z=c_{32}\in[0,S_*/31]$. This follows by ordering. Use the lesser of these bounds and the preceding individual bounds. Test the two ends and each knot where the two bounds agree. Independently bisect the z interval when needed using its left endpoint before position 31 and right endpoint afterwards.

Otherwise take $S_{31},S_{32},S_{33}$ inside the polytope defined by the 21 planes just proved (square root of each gain bound), $S_*\le S_{31}\le S_{32}\le S_{33}\le\sqrt{272.85}$ and $S_{31}+S_{33}\le2S_{32}$. Enumerate feasible triple intersections, or start with the ordered tetrahedron and clip by the other inequalities, finding new vertices along edges with two common tight planes. Use the three coordinates of each vertex as the corresponding prefix bounds, leaving all others at their individual bounds.

At each test take decreasing slopes $v_j$ of the least concave majorant of the prefix bounds, with j now indexing tests. Use adjacent pooling and independently largest forward secants as in [S]. Each actual prefix vector is bounded by a convex combination of the prefix vectors of the $v_j$: on each knot interval the original bounds are affine, and on the polytope interpolate the three vertex coordinates together. Thus some combination weakly majorizes the decreasing vector c.

## Charging a shift to a deficit

We have $\sum P_i=0,\ \|P\|^2\le\gamma/2$. For $d'=d$ use $\nu_*=\sqrt{(\gamma/2)\|\operatorname{center}(b)\|^2}$ rounded up, where centering subtracts the mean. Check $\|v_j\|^2<d$ at every test. Indeed $c$ dotted with the majorizing combination is at least $c\cdot c$ by summation by parts, so $y=\|c\|^2<d$ by Cauchy, a contradiction. There are 4409 tests; the least clearance rounded down in billionths is 12238.

Suppose $\gamma\le.15$ in a bounded row. Set $J=\Gamma(\rho-\mu I)/2$, where $\Gamma$ sums the one-body action on the two orbitals. Use $d'=d-.05$ and $t_0=t-.0002$. For any unit eigenmode g with $y\ge d'$ we claim
$$
 \langle g,Jg\rangle\ge -t_0-.58(d-y). \tag{3}
$$
Subdivide the centered range of $b\cdot P$ from the negative to the positive radius above at the interior points $i/1000$ for $i=-10,-8,\dots,6$. In each closed interval $[l,\nu_*]$ use its upper endpoint in the planes. For the small-prefix case use the full interval. With $\lambda=.21$ and coordinatewise squares verify
$$
 \begin{aligned}
 &(v_j)_1^2\le .30,\qquad
 \|v_j\|^2+\lambda\sqrt{\gamma/2}\|\operatorname{center}(v_j^2-db)\|\\
 &\hspace{28mm}+.30\lambda^2\gamma/2 < d+\lambda d(l+t_0).
 \end{aligned}
$$
The first verification squares after checking the sign; the second rounds the root up.

To see sufficiency denote the majorizing combination by $\bar v$ and write $M=\sqrt{.30}$. Then $c_i\le M$ and $c\cdot\bar v\ge\|c\|^2$ by summation by parts. Viewing j as random with the weights of the convex combination gives
$$
 y\le\mathbb E[\|v_j\|^2-\|v_j-c\|^2].
$$
On the other hand
$$
 -\lambda P\cdot c^2\le -\lambda d l+\lambda\sqrt{\gamma/2}
 \big(\|\operatorname{center}(v_j^2-d b)\|+2M\|v_j-c\|\big).
$$
Add the expectation and complete the square, and use the last test. Since $P\cdot c^2=y\langle g,Jg\rangle$, we get
$$
 \langle g,Jg\rangle\ge -t_0-\frac{(1/\lambda+t_0)(d-y)}{y}.
$$
This gives (3) since $.58d'\ge1/\lambda+t_0$. There are 24140 shift tests in the first verification. Counting both norm and shift tests, the replay uses 26834 vertices and 108 small cells.


# Two cutoffs

For $x_0$ from the table we need
$$
 \sum_i(\lambda_i(D)-x_0)_+\le d-x_0. \tag{4}
$$
For the first row this follows by the spectral tests of [U] with the initial cap; test coefficients and independently individual counts. For the bounded rows use [S, The excess above $x$] as in [T] with $m=35,\ q=20,\ c_m=19/80$. Explicitly on failure take $2\le s\le496/x_0$ modes above $x_0$ with sum exceeding $T=d+(s-1)x_0$. Use
$$
 \begin{aligned}
 e&=c_m[1/(d-1)+(s-1)/(x_0-1)],\\
 z_0&=32s/35+\sqrt{2s\gamma(e-s/35)},\qquad
 c=2[1+(s-1)x_0/d]/35,\\
 L_*&=\min\{16e,s-1+16c_m/(T/s-1)\},\qquad
 b_i'=1-2(i+1)/[i(20+i)] .
 \end{aligned}
$$
Use the descending degree-31 and ascending degree-32 recurrences with the variance gain v at the first step only and the occupation bound $z_0-c+L_*\sqrt{v/T}$ there by [V,S]. The same subdivisions and roundings as [S] give positive lower bounds through ratio 17 for 3604 counts on 5364 and 6017 intervals respectively. This contradicts zero mass after 17 removals.

Put $p=240/(35\cdot34)$, $E=d-p$, and $S=\operatorname{Tr}(D-pI)^2$ in this section only. In each band use the records of **harmonic70.jsonl.gz** in decreasing cutoff order. The first record uses $x_0$ and each subsequent record a smaller x. Each record imposes $S\ge s_0$ with $s_0\ge0$. The last record has $s_0=0$. For each record after the first check
$$
 \text{preceding lower threshold}\ \le E^2+(x-p)^2 .
$$
Thus for each state there is a first applicable record. If this is not the initial record of the band we then have $S\le E^2+(x-p)^2$.

For the chosen cutoff x use the following two rows, at $a=0$ and the positive a in the table, with $B=D-pI-aJ$:
$$
 \operatorname{Tr} B^2(D-xI)\le (E+a t)^2(d-x). \tag{5}
$$
It suffices that for each unit eigenvector g at $y>x$ we have
$$
 \|Bg\|^2\le(E+at)^2\frac{y+x-2p}{d+x-2p}, \tag{6}
$$
where in a band with only one cutoff we can replace the fraction by one. Indeed for the main cutoff use (4). Otherwise if there is just one mode above x use the fraction at most one; for two or more, sum (6) after multiplication by $y-x$. The numerator factor becomes $(y-p)^2-(x-p)^2$. Deducting the last term at least twice leaves at most $E^2-(x-p)^2$ by the square-trace condition. This proves (5), including the trivial case of no such modes, without assuming that D commutes with B.

At $a=0$, (6) holds as $z^2/(z+x-p)$ increases for $z>0$. For the second row, on each interval starting at $y_0$ use
$$
 \|Bg\|^2\le (y-p)^2-2a(y-p)r(y)+a^2 u
$$
with u bounding the expectation of $J^2$ and $r(y)$ bounding that of J from below. Use $u=\gamma/[8(y_0-1)]$ by [H]. The first interval starts at the cutoff and ends at $d-.1$, with $r(y)=y/20-\mu$ by restoration. On the next interval from $y_0=d-.1$ to d use the centered estimate [S]
$$
 r(y)=-\sqrt{(\gamma/2)[19/(80(y_0-1))-1/35]}.
$$
For the rows using (3) stop this second interval at $d-.05$ and use (3) on $[d-.05,d]$. In the unbounded row use only the first interval, extending to d and using $u=(19/35)^2$. For a single cutoff use the version of (6) without the fraction. Use endpoint tests by convexity, since $2a\cdot .58<1$. In the raw calculation use the smallest x of the band as the starting point, and check both extreme cutoffs after clearing the affine denominator in (6). In the replay test each x separately, solving for the required lower bound on the expectation. This verifies (5).

# Integer comparison and equality

In each record the fields are
$$
 [1000\gamma,h,1000\alpha,10000t,100a,100x,100s_0,V,W,D',J',Y].
$$
Read the initial caps from W as six numerator-denominator pairs in the order of [U]; $V/10^9$ gives $\sigma,\eta_0,\eta_1,K$. Replace the third cap by d when $h>0$. Use [U, Integer certificates] at $r=7,m=35$: the five equations, $F-f$, 1, mixed weights and projections, moves, the self test, self weights with Z in the last slot, square projection Grams, removal matrices and the three cubic groups in that order. The one-pair moves are those stated at the start. Append (5) at zero and at the listed a, then $S-s_0$ if $s_0>0$ and $\Delta-\alpha$ if $\alpha>0$.

In forming S use the square of the last complement from the shared cubic generators. More precisely if $U_i=R_2(A_i)$ and $L_i=\Gamma(R_1(A_i))/2$ then $D=U_2-I+2(L_0+L_1)$ by the norming equations. Take the trace of its square and subtract $496p$. This choice matters for literal coefficient cancellation: relative to the independent self-trace expression for S, the difference is 68, 68 and 6 times the first three norming equations, respectively.

Multiply entries of $Y$ outside the zero-based list $J'$ by $D'>0$. The first five multipliers are free. Read the rest as lower triangles by rows, reflecting for the trace pairing. The raw and transfer calculations check positive definiteness by opposite elimination orders and exact cancellation in all coordinates including constants. There are 87931 multipliers, 24602 positive definite blocks, 41715 positive pivots and 12426 zero coordinates. This is impossible with a strictly positive contribution from the constant 1 and all other terms zero or nonnegative. The common paired trial thus maximizes, and all maximizing triples are simultaneously paired, proving the theorem.


# Reproduction

Keep previous scripts in the same directory and leave the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for speed.

~~~sh
python3 -B verifyharmonic70.py
python3 -B replayharmonic70.py
python3 -B checkharmonic70.py
~~~

The 109 terminal records include 81 square-trace lower tests. The controls check 51520 paired entries at ordinary caps, 2943 moves on disjoint determinants, 1090 cap differences, 109 shifted, 81 square and 105 purity rows. Each phase comparison agrees coefficient by coefficient and with eight direct grouped projections (1626 tuples). Compare the two block calculations entrywise after rescaling, including six choices determining each lowering quadratic. The controls reject 60 plane changes, 220 coverage changes and 26 multiplier changes, and check a failed polynomial threshold. No numerical optimization is used to verify the result.

\newpage

# References

[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431):

* [C] [Every even cut through 30 fermions](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/complete30.pdf).
* [H] [Simultaneous removals and the one-body correction](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/phase32.pdf).
* [K] [All even cuts from 92 orbitals and the degree-11 polynomial](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/kernel32.pdf).
* [U] [Unequal cuts, all dimensions at 10/22 and 12/20](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/unequal32.pdf).
* [V] [Covariance and the 14/18 split in 80 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/covar32.pdf).
* [J] [Joint prefix tests and the 16/16 split in 90 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/joint90.pdf).
* [A] [Initial caps and order-two comparisons](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/six231.pdf).
* [S] [Sharp single-mode estimate and four unequal cuts](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/sharp14.pdf).
* [F] [The 14/18 split at 74 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/six74.pdf).
* [N] [The 14/18 split at 60 and 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/nine62.pdf).
* [T] [A coupled phase bound and Yang pairing in 72 orbitals](https://github.com/DelicateNorman/pc-90157/blob/3eb53aa145d10ccc9652b811c21198a0ac857207/tilt72.pdf).
