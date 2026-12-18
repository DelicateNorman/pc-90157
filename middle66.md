---
title: "All even cuts of twenty-four fermions through 60,000 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

**Theorem.** For integer $m>12$ and $1\le r<12$, let $B_{m,r}$ denote the maximum of the largest eigenvalue of the reduction at $2r$ of an arbitrary complex unit twenty-four-form in $2m$ orbitals. Put
$$
 f_{m,r}=\binom{12}r\binom{m-12+r}r\bigg/\binom mr .
$$
Then
$$
 1\le B_{m,r}/f_{m,r}<1.001201 .
$$
For $m\le30000$ or $r\ne6$, $B_{m,r}=f_{m,r}$ and equality occurs exactly on the pairing powers $P_{12}$ up to phase and unitary change of basis, where
$$
 P_s=\frac{\omega^s}{s!\sqrt{\binom ms}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}.
$$
For the middle cut beyond 60,000 orbitals this paper gives the stated approximation but does not establish exact optimality.

Use ordinary exterior products, orthonormal increasing determinants, and inner product linear in the second entry. On a form $A$ of degree $b$ write $R_h(A)=A[h]A[h]^*$ where $A[h]_{IJ}=\langle e_I e_J,A\rangle$ for $|I|=h$, $|J|=b-h$. Thus the trace in the theorem is $\binom{24}{2r}$ as in [Q]. For all $r\ne6$ use [S]. For $r=6$ the trace is 2704156 and $f=f_{m,6}=924\binom{m-6}6/\binom m6$.

# A repeated factor

Set $j=(6,6,m-12)$, $b_i=2j_i$. Maximize the squared absolute volume coefficient of $A_0A_1A_2$ over complex unit forms of these degrees, with maximum $F$. Signed conjugate complementation is denoted by $*$. For fixed last slot, maximizing over the other two gives the squared top singular value of the split of $*A_2$. Hence $F=B_{m,6}$. Maximizing in the last slot first gives the squared norm of the exterior product of the first two. Common paired powers $P_{j_i}$ attain $f$ by counting. For $13\le m\le27$ we already have the result from [P], since neither exception of the initial 54-orbital theorem is $(6,6,15)$.

For $28\le m\le30000$, keep the last slot of **any** maximizing triple fixed. By symmetry of the bilinear form in the other two slots, we may take $A_0=A_1=X$ and write $A_2=Y$. Indeed, if the diagonal modulus is at most $s$ on unit inputs, then on arbitrary unit inputs $V,W$ the modulus is at most $s(\|V+W\|^2+\|V-W\|^2)/4=s$. Thus classifying the last slot of all such diagonal triples will classify every maximizing state. Phase the triple to positive volume. Then, by norming and applying each orbital occupation as a derivation on volume [M],
$$
 A_sA_t=\sqrt F\,*A_a\quad(s,t,a\ \text{distinct}),\qquad 2R_1(X)+R_1(Y)=I .
$$

On two-forms let $L_i$ be half the sum of the actions of $R_1(A_i)$ on the two orbitals. Use the two-particle theorem [R] and complementation:
$$
 \begin{aligned}
 U_i&=R_2(A_i)\preceq u_i I,\qquad u_i=j_i(m-j_i+1)/m,\\
 D_i&=R_2(*A_i)=I-2L_i+U_i\preceq d_i I,\qquad d_i=(j_i+1)(m-j_i)/m .
 \end{aligned}
$$
Here $L_2=I-2L_0$. Use the two comparisons
$$
 U_0\preceq\alpha_a D_a,\qquad
 \alpha_0=\frac{6(m-5)}{7(m-6)},\qquad
 \alpha_2=\frac{6(m-5)}{12(m-11)} . \tag{1}
$$
Indeed move one pair from slot 1 to slot $a=0,2$, giving half-degrees $(7,5,m-12)$ and $(6,5,m-11)$ respectively, with sharp values $\alpha_a f$ by [S,C]. For a two-form $g$ write $\iota_g$ for the adjoint of multiplication by $g$. With remaining slot $v$, norming gives
$$
 f\|\iota_g X\|^2\le F\|\iota_g X\|^2
 =\|g A_a A_v\|^2\le \alpha_a f\|gA_a\|^2
 =\alpha_a f\|\iota_g(*A_a)\|^2 .
$$
The ratio for $a=2$ includes the factor $m-11$ since the receiving half-degree is $m-12$.

# Rows of the seven identities

Use the proofs of the projection and Gram formulas in [A, Certificate rows], [M, Trace rows] and [C, Rows of the identity]. We give all row choices and normalizations below. Matrices are real symmetric, with congruences taken on the full matrix. All scalar and matrix rows after the first three are nonnegative and positive semidefinite, respectively.

## Traces and projections

Use $N=2m$ and
$$
 T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Use $T_0=1$, identification of positions 0 and 1, symmetry in $s,t$, and self symmetry at orders $i,b_s-i$. The exterior norm expansion gives $F=S_0(0,0)$.

* Use the three vanishing equations
$$
 2T_1(0,0)+T_1(0,2)-12,\quad 2T_1(0,2)+T_1(2,2)-b_2,\quad S_0(0,2)-F .
$$
Append $F-f$.
* For increasing odd $1\le i<12$ append $Q_i(0,0)$. **Then**, over the same indices, append $w_i(0,2),Q_i(0,2)$ alternating. Use the full triangular definitions in [A], including the even indices. These are squared norms since the smaller degree is 12 and the two degrees sum to at most $N$.
* For $h=1,2,3,4$ take the square projection Grams $M_h$ of [A] on positions 0 and 2. Keep just $M_1(0,0)$ at order one, the full matrix at three, and at orders two and four the scalar on the vector $(-g_2/g_0,1)$, with $g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2}$.

## Removal

For each omitted position $a=0,2$, let $s<t$ be the other positions, $p=m-j_a$. Take $h=2$ then 4. Set
$$
 v=\left(\binom{b_s}h,\binom{b_t}h\right)^t,\quad d=\binom{2p}h,\qquad
 G=\begin{pmatrix} S_h(t,s)&x\\x&S_h(s,t)\end{pmatrix},\quad
 x=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t).
$$

Write $P$ for the order-$h$ trace Gram on $A_s,A_t,*A_a$ using the complementary trace expansion of [A]. Use
$$
 B=\frac{G-(F-f)vv^t/d}{f},\qquad
 K_h(a)=\begin{pmatrix}B&v\\v^t&d\end{pmatrix}-P/\lambda ,
$$
with $\lambda=d_a$ for $h=2$, $\lambda=\binom p2\binom{j_a+2}2/\binom m2$ for $h=4$. Indeed set
$$
 Wg=gA_a,\qquad N_sg=*((\iota_g A_s)A_t)/\sqrt F,\qquad
 N_tg=*(A_s(\iota_g A_t))/\sqrt F .
$$
Their real Hilbert–Schmidt Gram in the order $N_s,N_t,W$ has leading block $G/F$ and last column $(v^t,d)^t$. Applying $W^*$ on the left gives the three reductions by norming, with Gram $P$ [A]. Now $\|W\|^2\le\lambda$ by [R,F], and $B-G/F=(F/f-1)(G/F-vv^t/d)\succeq0$ by projection off $W$. Thus $K_h(a)$ is positive semidefinite.

* At order two append the compression to $N_i-c_iW$ coordinates for $i=s,t$, $c_i=\binom{j_i}2/\binom p2$, that is, rows $(1,0,-c_s),(0,1,-c_t)$ of the compressing matrix. For $a=2$ keep only the first diagonal entry of the compressed matrix because the inputs coincide.
* At order four only for $a=0$ append $z^tK_4(a)z$ with
$$
 z=\left(1,-\frac{\binom{j_s}3 j_t}{j_s\binom{j_t}3},
              \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t .
$$

## Third moments

Use $E=(I,U_0,U_2,L_0)$. For any list $V$ of Hermitian operators write
$\mathcal L_V(Z)_{ij}=\operatorname{Re}\operatorname{Tr}(V_i Z V_j)$.
Use the pairwise trace formulas of [A, Shared cubics]. For the three nonidentity entries of $E$ keep one real trace for each unordered triple with repetition. This uses only cyclicity and conjugation. Define
$$
 \begin{aligned}
 C_0&=U_0-\frac{\binom{6}2}{\binom m2}I,
 &C_2&=D_2-\frac{\binom{m-j_2}2}{\binom m2}I,\\
 h_i&=\frac{j_i(m-j_i)}{m-1},
 &J&=C_2-(h_2/h_0)C_0,\quad Z=L_0-(6/m)I.
 \end{aligned}
$$
In particular $C_2$ uses the **complement**. Put $C_*=(C_0,C_2,Z)$ and $J_*=(J,Z)$.

For $a=0,2$ in order take $s<t$ as before and $q=j_a$.

1. Use the joint matrix of [A] at order two, with the $B$ above:
$$
 \begin{pmatrix}B&Y'\\(Y')^t&\mathcal L_E(D_a)\end{pmatrix},
$$
where $Y'$ consists of the rows for $U_s,U_t$ of $\mathcal L_E(I)$. It is the Gram of $N_s,N_t$ followed by the four $W E_i$, enlarged in the first block by $B-G/F$; indeed $W^*N_i=U_i$ for $i=s,t$. Append the **compression** of this matrix to the combinations
$$
 N_i-c_i W-\frac{h_i-c_i h_a}{d_a h_0} W C_0\quad(i=s,t),
 \qquad W J,\quad W Z .
$$
When $a=2$, omit the combination for $i=t$ (a duplicate). All coefficients here are real and these combinations are in the indicated span. Apply the congruence to the entire matrix, including the enlargement.
2. Append $\mathcal L_{J_*}(U_a)$, then $\mathcal L_{C_*}$ of each of
$$
 d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-q)L_a-U_a,\quad (q+1)(I-L_a)-D_a .
$$
3. Append $\mathcal L_{C_*}(\alpha_a D_a-U_0)$.

These are positive semidefinite by [A] and (1). In particular the last two one-body inequalities of item 2 use the removal estimate and its complement, not any adjacent conjectural bound. For a positive operator $P$, taking a real linear combination $V$ of the tests gives $\operatorname{Tr}(V P V)\ge0$.

## Final scalar

Use the following intervals with endpoints included. For $[28,49]$ take $x=43/10$ and for all six remaining intervals take $x=41/10$:
$$
 \begin{gathered}
 [28,49],\quad [49,100],\quad [100,300],\quad [300,1500],\\
 [1500,5000],\quad [5000,15000],\quad [15000,30000].
 \end{gathered}
$$
Append
$$
 (d_2-x)h_2^2+\operatorname{Tr}\big[C_2^2(xI-D_2)\big] . \tag{2}
$$
Since $D_2$ is the reduction at two of $*Y$ of degree 24, this is nonnegative by [C, Lemma] for $m\ge651$. For $28\le m\le650$ apply [S, A finite spectral test] with the ordinary cap $c=d_2=12(m-11)/m$. This test only needs a valid spectral cap and arithmetic checks, not the nonpairing assumption used there to obtain a different cap. Specifically, with $A_{13}=B_{13}=0$ take for $t=12,\ldots,2$
$$
 \beta_t=1-\frac{2(t+1)}{t(m-11+t)},\qquad A_t=1+\beta_t A_{t+1},\quad B_t=\frac{2(12-t)}t+\beta_t B_{t+1}.
$$
Check $1<x<c$, $0<\beta_t<1$ and strict positivity of all coefficients in powers of $s-2$ of
$$
 s[c+(s-1)x-1-A_2]-
 [s(B_2+22)-22]\left[\frac1{4(c-1)}+\frac{s-1}{4(x-1)}\right] .
$$
Here $A_2$ in this polynomial denotes the recurrence value. At the common endpoint $m=49$ the test at $41/10$ also implies (2) for $43/10$ by the excess bound of [S]: raising the threshold lowers the sum of excesses at least as fast as the right side until the sum vanishes.

# Cancellation and equality

**middle66.json.gz** decompresses to seven records $[a,b,Y']$ for the seven intervals in order. Each list $Y'$ contains 116 polynomials in $m$ written as integer coefficient lists in ascending powers. Use multipliers in the row order above. For matrix multipliers read the lower triangle row by row, then reflect. Take trace products, counting off-diagonal terms twice.

Make the following exact checks.

1. The resulting weighted sum vanishes identically in all 33 coordinates: the constant, the six self traces at 0 through order six, twelve mixed traces at $(0,2)$, four self traces at 2 through order four and the ten unordered real cubic traces.
2. Leave the three equation multipliers free. For each remaining multiplier matrix $P$, treating scalars as matrices of size one, let $D$ be its largest entry degree. Every coefficient of
$$
 (1+z)^D P\left(\frac{a+bz}{1+z}\right)
$$
is positive definite, through degree $D$ inclusive. This gives positive definiteness on the entire closed interval, the top coefficient giving the right endpoint.

It follows that $F=f$ and every positive semidefinite row vanishes: all terms after the equations are nonnegative and all their multipliers are positive definite. In particular the first entry of the compressed $K_2(0)$ vanishes. The tested map $N_1-c_1 W$ is nonzero since its real Hilbert–Schmidt inner product with $W$ equals
$$
 \binom{12}2-\frac{\binom62}{\binom p2}\binom{2p}2
 =\frac{6(p-6)}{p-1}>0,\qquad p=m-6 .
$$
At $F=f$ there is no enlargement in $B$. If $\|W\|^2<d_0$, the estimate on applying $W^*$ to this nonzero map would be strict, which is impossible. Thus $*X$ attains the two-particle cap $d_0$ since $W^*W=R_2(*X)$. By [R], $*X$ and hence $X$ are paired. Now $XX=\sqrt F\,*Y$ gives the assertion for the fixed last slot. This proves the state equality classification. Also every maximizing triple is simultaneously paired up to separate phases by the strict gap with one paired slot [M, Repeated inputs].

# The comparison beyond the last interval

For even or odd $N$ let $V_N$ be the maximal squared norm of the exterior product of unit twelve-forms on $N$ orbitals. By the hyperplane argument of [B], for $N>24$,
$$
 (N-24)V_N\le \frac{(N-12)^2}N V_{N-1}.
$$
Indeed on a maximizing pair take a Fourier basis in an eigenbasis of the first one-body reduction, making its diagonal constant. Project both forms onto those avoiding a given orbital. Projection commutes with exterior multiplication, the first projected squared norm is $1-12/N$, and summing the second projected squared norms gives $N-12$. The product projection counts each determinant $N-24$ times.

Take $b=30000$, $m>b$. Multiplying through $2b<N\le2m$ gives
$$
 V_{2m}\le V_{2b}\prod_{i=0}^{11}\frac{2b-i}{2b-12-i}\frac{2m-12-i}{2m-i}.
$$
The even indices give $f_{m,6}/f_{b,6}$ and the other factors give the strict bound
$$
 \frac{B_{m,6}}{f_{m,6}}<\prod_{i=1,3,5,7,9,11}\frac{60000-i}{60000-12-i}
 <\frac{1001201}{1000000}
$$
by integer multiplication. This completes the proof.

# Reproduction

Run the three Python scripts with assertions enabled and the data still compressed. They use Python 3.12 with python-flint 0.9.0 and optionally gmpy2 for replay speed.

* **verifymiddle66.py** uses rational functions and integer polynomials. The least common multiple of row denominators has degree 44, giving cleared entries of degree at most 48. All denominators before clearing are nonzero in the ranges by construction. The seven maximum multiplier degrees are $73,75,68,69,70,70,70$. The checks give 231 zero polynomial coordinates and 17,447 positive definite coefficient matrices.
* **replaymiddle66.py** independently builds the mixed pair in transfer weights using the inverse formulas of [C], polarizes scalar quadratic forms and uses $D_0$ instead of $L_0$ for the cubics. The change from mixed weights to traces adds at most 12 degrees and the change of cubic generators has constant coefficients. Hence the cleared sum has degree at most $48+75+12=135$. The replay checks 136 consecutive points starting at the left endpoint of each interval, with its fixed threshold. These nodes check polynomial identities only and need not lie in the interval. This gives 31,416 coefficient checks. It also obtains the coefficient matrices by Taylor shift followed by binomial conversion, testing them by reverse integer elimination.
* **checkmiddle66.py** uses the paired split spectra at both endpoints and an interior point of each interval, directly tests all possible excess multiplicities by the trace through $m=650$, checks 200 projection steps and the limiting comparison, and tests 385 rejections of altered inputs. The numerical search is not part of the proof.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/six231.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/fourall.pdf).
* [P] [Sharp cases in 54 orbitals](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/cross54.pdf) and [earlier index](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/README.md), including all cuts through 52 orbitals.
* [B] [Twenty-two fermions through 1300 orbitals](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/cut56.pdf).
* [C] [The Yang pairing bound for every even reduction of twenty-two fermions](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/close56.pdf).
* [M] [The middle cut of twenty fermions](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/middle55.pdf).
* [S] [All even cuts except the middle one for 24 fermions](https://github.com/DelicateNorman/pc-90157/blob/47e0091dc24d198e14a9a662fb1a7341e2d254b0/steps57.pdf).
