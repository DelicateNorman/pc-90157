---
title: "The Yang pairing bound at every even cut of twenty-four fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** For integers $m>12$, $1\le r<12$, every unit complex twenty-four-form $\Psi$ on $2m$ orbitals satisfies
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{12}r\binom{m-12+r}r\bigg/\binom mr .
$$
Equality holds precisely for the normalized powers
$$
 P_{12}=\frac{\omega^{12}}{12!\sqrt{\binom m{12}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of basis. There is no restriction on the competing states.

Here multiplication is exterior, increasing determinants are orthonormal and the inner product is linear in the second entry. For a form $Z$ of degree $b$ write $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=b-h$, and $R_h(Z)=Z[h]Z[h]^*$. Thus the trace in the theorem is $\binom{24}{2r}$ as in [Q].

Use [S] for $r\ne6$ and [M] through $m=30000$. The remaining problem is to prove the sharp bound
$$
 f=924\binom{m-6}6\bigg/\binom m6
$$
at trace 2704156 for the middle split at arbitrarily large $m$, with equality classification. We will do this on the whole interval $m\ge30000$. This replaces the factor 1.001201 from [M]. Our new ingredient is a third-moment bound that allows for the deviation of the one-body reduction from a scalar matrix.

# A purity-dependent spectral inequality

**Lemma.** Let $Z$ be any unit twenty-four-form and $m\ge30000$. Use
$$
 D=R_2(Z),\quad \rho=R_1(Z),\quad P=\operatorname{Tr}\rho^2,\quad
 c=\frac{12(m-11)}m,\quad p=\frac{132}{m(m-1)},\quad
 x=\frac{33}{10},\quad y=\frac{41}{10}.
$$
Then
$$
 \operatorname{Tr}\big[(D-pI)^2(D-xI)\big]
 \le(c-p)^2(c-x)+320\left(P-\frac{288}m\right). \tag{1}
$$
The correction is nonnegative since $\operatorname{Tr}\rho=24$. It vanishes for the paired trial. Write $d_i$ for the eigenvalues of $D$. We use $d_i\le c$ by [R] and $\sum_i(d_i-y)_+\le c-y$ by [C, Lemma].

Let $s$ count the eigenvalues above $x$. For $s=0,1$ the result follows immediately. Otherwise $2\le s\le83$ since $\operatorname{Tr}D=276$. Relabel these $s$ eigenvalues first.

## The case of larger purity

Suppose
$$
 P\ge P_s^*=\frac{10+43(s-1)}{1000}.
$$
The function $g(t)=(t-p)^2(t-x)$ is increasing and convex on $[x,c]$. On $[x,y]$ use $g(t)\le g(y)$ and on $[y,c]$ use the secant from $y$ to $c$. By the excess inequality at $y$,
$$
 \sum_{i=1}^s g(d_i)\le s g(y)+
 \frac{g(c)-g(y)}{c-y}\sum_{i=1}^s(d_i-y)_+
 \le g(c)+(s-1)g(y).
$$
The remaining terms are nonpositive. Since $288/m<10/1000$ and $g(y)\le y^2(y-x)<320\cdot43/1000$, this proves (1) in this case.

## The case of smaller purity

Suppose $P<P_s^*$. We will obtain the stronger excess estimate
$$
 T_1:=\sum_{i=1}^s d_i\le c+(s-1)x. \tag{2}
$$
It gives (1) since the positive terms satisfy $g(d_i)\le(c-p)^2(d_i-x)$.

Choose corresponding orthonormal eigenvectors $v_i$ and put $E=\sum_{i=1}^s R_1(v_i)$. Two bounds hold at once:
$$
 E\preceq eI,\quad e=\frac{5s}{46},\qquad
 E\preceq\frac{23}x\rho . \tag{3}
$$
For the first, [C, One eigenvector] proves $R_1(v_i)\preceq I/(4(d_i-1))$ for $d_i>1$; its square identity does not require the higher threshold $y$. For the second, contract one common index in $x\sum_{i=1}^s v_i v_i^*\preceq D$. This is a positive map, taking each rank-one term to $R_1(v_i)$ and $D$ to $23\rho$ since the second index can be singled out in 23 ways.

### Even and odd removal estimates

For an input $U$ of degree $n$, let $L_i=\iota_{v_i}$ be adjoint to multiplication by $v_i$. Write $U_J=L_{j_1}\cdots L_{j_t}U$ for ordered words of length $t$ and define
$$
 T_t(U)=\sum_{|J|=t}\|U_J\|^2,\qquad
 E_t(U)=\sum_{|J|=t}\langle U_J,\Gamma(E)U_J\rangle .
$$
Here $\Gamma(E)$ sums the actions of $E$ on the remaining orbitals. The empty word gives $T_0(U)=\|U\|^2$; $T_1(Z)$ agrees with (2).

For $1\le t\le\lfloor n/2\rfloor$ we use
$$
 T_t(U)^2\le T_{t-1}(U)\big[T_t(U)+T_{t+1}(U)+E_t(U)/t\big]. \tag{4}
$$
To explain why the same formula works in odd degree, suppress $U$ and put $G_i=v_i[1]$, $H=\sum L_i^*L_i$. The commutator in [G, A bound for simultaneous removals] is
$[L_i,L_j^*]=\delta_{ij}I-\Gamma(G_jG_i^*)$.
Cauchy–Schwarz applied to the lists $U_J,H U_J$ of length $t-1$, followed by this commutator and commutation of the $L_i$, gives
$$
 T_t^2\le T_{t-1}(T_t+T_{t+1}-B_t),\qquad
 B_t=\sum_{|J|=t-1}\sum_{i,j}
   \langle L_i U_J,\Gamma(G_jG_i^*)L_j U_J\rangle .
$$
With $v=\sum_i z_i v_i$ for independent standard complex Gaussians of second moment one and $L=\iota_v$, the same pairing of factors as in [G] gives
$$
 0\le\mathbb E\langle L^t U,\Gamma(R_1(v)) L^t U\rangle=t!(E_t+t B_t).
$$
Indeed pairing the two factors of $R_1(v)$ together gives $t!$ copies of $E_t$, pairing them into opposite words gives $t^2(t-1)!$ copies of $B_t$. This proves (4), with no condition on parity or normalization.

Apply (4) in degree **23**. Define $b_{12}=0$ and
$$
 b_t=1+b_{t+1}+\frac{23-2t}{t}e,\qquad t=11,\ldots,1.
$$
Then $T_t(U)\le b_t T_{t-1}(U)$ for $1\le t\le12$: at the top the left side vanishes, and otherwise use downward induction and $E_t(U)\le(23-2t)eT_t(U)$, cancelling $T_t(U)$ only when positive.

Now return to $Z$ in degree **24**, writing $T_t,E_t$ for its sums. Diagonalize $E$ in orbitals $a$ with eigenvalues $\epsilon_a$. Since single removals commute with the pair removals,
$$
 E_t=\sum_a\epsilon_a T_t(\iota_a Z)
 \le b_t E_{t-1},\qquad
 E_0=\operatorname{Tr}E\rho\le\frac{23}x P .
$$
The first estimate uses the odd-degree bound on each individual $\iota_a Z$; the last uses the second inequality in (3). In particular the original purity controls the cost of the crossed terms at all stages.

### Finite rational comparison

If (2) fails, $T_1>2399/200+(s-1)x$ since $c\ge12-132/30000>2399/200$. For the 82 possible multiplicities perform the following small rational computation. Set
$$
 r_1=2399/200+(s-1)x,\qquad a_0=1,\qquad u_0=(23/x)P_s^* .
$$
For $t=1,\ldots,12$ check $r_t>0$ and take
$$
 a_t=a_{t-1}r_t,\quad u_t=b_t u_{t-1},\quad
 r_{t+1}=\frac1{10000}\left\lfloor10000\left(r_t-1-\frac{u_t}{t a_t}\right)\right\rfloor .
$$
All checks pass and the minimum $r_{13}$ is $2399/1250$ at $s=2$. Rounding down is only to keep the fractions small. Indeed $T_t/T_{t-1}\ge r_t$ and $T_t\ge a_t$ imply, by (4) and $E_t\le u_t$,
$$
 \frac{T_{t+1}}{T_t}\ge\frac{T_t}{T_{t-1}}-1-\frac{E_t}{tT_t}\ge r_{t+1}.
$$
The induction starts at $T_0=1$ and the assumed failure. It gives $T_{13}>0$, impossible. This proves (2) and the lemma.

# Application to the middle cut

We use [M, A repeated factor, Rows of the seven identities, Cancellation and equality] as parts of the proof. We specify the new row, explain validity on this interval, and give the exact identity checks.

As there, let $F$ be the maximum squared absolute volume coefficient of $A_0 A_1 A_2$ on unit inputs of half-degrees $6,6,m-12$. This equals the maximum in the theorem at $r=6$ by signed conjugate complementation $*$ in the last slot and singular value maximization. The trial of simultaneous paired powers attains $f$ by counting. Fix the last slot of any maximizing triple. Polarization of the symmetric bilinear form on the first two slots permits us to take $A_0=A_1=X$, $A_2=Y$ without changing that last slot. Phase for positive volume. By norming, $XX=\sqrt F\,*Y$ and $2R_1(X)+R_1(Y)=I$ as in [M].

Use all rows in exactly the order of [M] up to but **excluding** its final scalar. Their validity does not require $m\le30000$: all projection degrees are admissible, $F\ge f$ permits the Gram enlargement, and the comparisons in [M, (1)] use only $(5,7,m-12)$ and $(5,6,m-11)$, proved at every dimension by [S,C]. These rows start with three vanishing equations, then $F-f$, and continue with nonnegative scalars and positive semidefinite matrices.

Take $Z=*Y$ in (1), so $D=D_2$ in the notation of [M]. By complementation $\rho=I-R_1(Y)=2R_1(X)$. Thus
$$
 P-\frac{288}m=4\left(T_1(0,0)-\frac{72}m\right),
 \qquad T_1(0,0)=\operatorname{Tr}R_1(X)^2 .
$$
Here the two-argument notation refers to the traces of [M], not the word sums. Append as the last scalar the nonnegative quantity
$$
 (c-p)^2(c-x)+\operatorname{Tr}\big[(D_2-pI)^2(xI-D_2)\big]
 +1280\left(T_1(0,0)-\frac{72}m\right),\qquad x=33/10 . \tag{5}
$$
It needs no new coordinates.

## Polynomial identity

After decompression **exact66.json.gz** contains 116 polynomials in $m$, lists of integers with the constant coefficient first, possibly empty for zero. Use them as multipliers in the given order, reading the lower triangles of matrix multipliers by rows, reflecting and using trace products (off-diagonal terms count twice). Perform these exact checks:

1. Expand the sum. All 33 coefficients of [M] are identically zero as rational functions of $m$. These include the constant, six self traces of $X$, twelve mixed traces of $X,Y$, four self traces of $Y$ and ten unordered real cubic traces.
2. Leave the three equation multipliers free. For every other multiplier matrix $B$, including scalars, let $d_i$ be the degree of its $i$-th diagonal entry and $d=\max_i d_i$. All $d_i\ge0$. Form
$$
 H_{ij}=m^{d-(d_i+d_j)/2} B_{ij}.
$$
Every entry with a noninteger exponent has $B_{ij}=0$. The entries of $H$ have degree at most $d$, and every coefficient matrix in $H(30000+z)$ through degree $d$ is positive definite. Since this scaling is congruence by the invertible diagonal with entries $m^{(d-d_i)/2}$, each $B$ is positive definite for every $m\ge30000$.

The trace product of positive semidefinite matrices is nonnegative and with a positive definite multiplier can vanish only when the tested matrix vanishes. It follows that $F=f$ and all the tested matrices vanish. In particular the first diagonal entry of the compressed $K_2(0)$ of [M] vanishes. As there, it tests a nonzero map whose real Hilbert–Schmidt inner product with multiplication by $X$ is $6(m-12)/(m-7)>0$. At $F=f$ there is no enlargement, so vanishing forces $*X$ to attain its two-particle cap. By [R], $*X$ and thus $X$ are paired, and $XX=\sqrt F\,*Y$ gives pairing of the fixed last slot. This proves the theorem. It also gives simultaneous pairing of every maximizing triple up to separate phases by [M] and the paired-slot gap recalled there.

# Reproduction

Run all three scripts with assertions enabled in the same directory as the files of [M]. Use Python 3.12 with python-flint 0.9.0 and optionally gmpy2 for the replay. Leave the data compressed.

* **verifyexact66.py** checks the rounded rational iteration and the polynomial identity. The common denominator of the rows has degree 44, giving cleared entries of degree at most 48; it is nonzero on the interval by the formulas. The maximum multiplier degree is 72. The sign test uses 2,572 positive definite coefficient matrices.
* **replayexact66.py** uses the odd bounds expanded as sums and propagates the ratios without rounding. It also uses transfer weights, scalar polarization and complementary cubic coordinates as in [M]. In this basis the degree of the cleared sum is at most $48+72+12=132$. The replay checks all 33 coordinates at 133 consecutive integers starting at 30000, or 4,389 checks. It computes the coefficient matrices by binomial sums in reverse order with opposite elimination pivots.
* **checkexact66.py** tests complex removal words and one-body contractions in degrees 8, 9, 23 and 24, checks all rows on paired trials at five dimensions, checks 25 explicit spectra including disjoint pairing products, and tests 132 rejections of modified inputs.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [G] [Six-particle bound and simultaneous removal estimates](https://github.com/DelicateNorman/pc-90157/blob/b1df7d6904a650d45ccc06601de33b857467d2f4/spectrum.pdf).
* [C] [Every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/b1df7d6904a650d45ccc06601de33b857467d2f4/close56.pdf).
* [S] [All even cuts except the middle one for 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/b1df7d6904a650d45ccc06601de33b857467d2f4/steps57.pdf).
* [M] [Every even cut of 24 fermions through 60,000 orbitals](https://github.com/DelicateNorman/pc-90157/blob/b1df7d6904a650d45ccc06601de33b857467d2f4/middle66.pdf).
