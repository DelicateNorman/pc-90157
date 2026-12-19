---
title: "Two square-trace certificates for Yang pairing at (6,11,11)"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

In $\mathbb C^{56}$ give the increasing determinants norm one and use ordinary exterior multiplication. Write $[\,\cdot\,]$ for the coefficient of a unit volume element. Put $\omega=\sum_{i=1}^{28}e_{2i-1}e_{2i}$ in an orthonormal basis and $P_k=\omega^k/(k!\sqrt{\binom{28}k})$.

**Theorem.** For arbitrary unit complex forms $Y,A,B$ of degrees $12,22,22$ respectively,
$$
 F=\max |[YAB]|^2=f=\binom{17}6^2\bigg/\binom{28}6=\frac{420784}{1035}.
$$
Equality holds precisely for $P_6,P_{11},P_{11}$ in a common basis up to separate phases.

For a unit $N$-form $Z$, put $R_j(Z)=Z[j]Z[j]^*$ where $Z[j]_{I,J}=\langle e_I e_J,Z\rangle$ at $|I|=j$, $|J|=N-j$, with inner product linear in the second entry. The theorem gives the sharp maximum $f$ for $\lambda_{\max}(R_j(Z))$ in all these cases:
$$
\begin{array}{rr|r}
 N& j&\operatorname{Tr}R_j\\\hline
 34&12,\ 22&548354040\\
 44&22&2104098963720
\end{array}
$$
Indeed norming against the signed conjugate complement $*Z$ in one position is the split variational principle [Q]. The maximizing states are the unit pairing powers up to phase and orbital unitaries. These are additional finite cases beyond [C], not a solution of the general conjecture; compare the asymptotic statement in [F].

The proof combines a signed overlap comparison of [V] with the spectral inequality of [C]. Here the repeated inputs give enough control of the one-body variance to need just two records and no subdivision of the spectrum. We give all parameter changes. Decimals are exact.

# A cap on each repeated input

Suppose some maximizing triple is not simultaneously paired. Keep $Y$ fixed and polarize the symmetric product on the two 22-forms: $4AB=(A+B)^2-(A-B)^2$ and the parallelogram identity give a diagonal maximum $Y,X,X$. If one position is paired then both other positions must be paired in the same basis. Indeed, with one position paired, division by $\sqrt f$ gives a pairing of norm one with unique top lines by the primitive factors below. Since $F\ge f$ by counting the paired trial, this also shows that a paired diagonal maximum would force the original triple paired. In particular $X$ is not paired.

Normalize the phase for $[YX^2]=\sqrt F$ and put $\lambda=\sqrt{F/f}$. Every slot is norming even under independent variations. Write $\rho_V=R_1(V)$; the one-body identity gives $2\rho_X+\rho_Y=I$ [A]. By [A, Paired overlap], fixing a paired power in the bracket and dividing by $\sqrt f$ couples only equal primitive levels of the other two half-degrees $i,j$, with factors
$$
 r_{ij,l}=\sqrt{\binom il\binom jl\bigg/\left(\binom{28-i}l\binom{28-j}l\right)} .
$$
These decrease from one on the common levels. For $(11,11)$ the first two nonconstant factors are $11/17,55/136$. For $(11,6)$ the squared factors are $(11/17)(6/22)$ and $(55/136)(15/231)$.

Let $p$ be the largest squared modulus of the paired coefficient of $X$, so $p<1$. In a maximizing frame make this coefficient $\sqrt p$, preserving the positive volume product. Let $t$ be the fraction of the remaining mass at level one. Stationarity at this single position puts the first level in the negative real eigenspace of the primitive bracket, since the tangent fills the positive one [A,V]. Put
$$
 b=(1-t)\frac{55}{136}-t\frac{11}{17},\qquad
 c=t\frac{11}{17}\frac6{22}+(1-t)\frac{55}{136}\frac{15}{231}.
$$
Write $q=\langle P_6,Y\rangle$, $x=\lambda\operatorname{Re}q$, $R=\lambda^2$. Testing the $Y$ slot with $P_6$ and an $X$ slot with $P_{11}$ gives
$$
 x\le B_0=p+(1-p)b,\qquad
 p|\lambda-q|^2\le c(1-p)(1-|q|^2).
$$
The first test uses the negative sign just noted and the second uses Cauchy with the squared factors on $X$.

Suppose $p\ge P=.304^2$. As in [V], $x^2<R$ and
$c(1-p)\ge p(R-x)^2/(R-x^2)$. For fixed $R\ge1$ the quotient decreases for $x<1$ in the domain. At $x=-1/2$ it is at least three, and $3P>(1-P)(11/17)(6/22)$. Thus $-1/2<x\le B_0<1$. Evaluate at $B_0$ and then decrease $R$ to one, since the derivative in $R$ has the sign of $R+B_0-2B_0^2$. This requires
$$
 p(1-b)(1-c)\le c(1+b).
$$
But the minimum over the real line of the quadratic $P(1-b)(1-c)-c(1+b)$ in $t$ is
$554115239/1793010187500>0$. The replay also checks positivity by quadratic Bernstein coefficients on five closed cells of $[0,1]$.

Consequently $|\langle P_{11},X\rangle|\le.304$ in every frame. The absolute $Y$-slot test then gives $|\langle P_6,Y\rangle|\le P+(1-P)11/17<.680$ everywhere.

# Spectral estimate

Use the order-two caps of [S, (4)] at those amplitudes. With $Z=*X$, write
$$
 D=R_2(Z),\quad d=6.89999037,\quad
 \mu=17/28,\quad p=\frac{272}{28\cdot27},\quad S'=\operatorname{Tr}(D-pI)^2.
$$
Here $p$ has been reassigned. We have $D\preceq dI$ from the creation cap on $X$. Since $0\preceq\rho_X\preceq I/2$ and $\rho_Z=I-\rho_X$,
$$
 \Delta=\operatorname{Tr}(\rho_Z-\mu I)^2
 =\operatorname{Tr}\rho_X^2-2\cdot11^2/28\le33/14 .
$$

For the two largest eigenvalues $y\ge u$ of $D$ counting multiplicities, put $a=5/2$. We claim $y+u\le d+a$. It suffices to exclude $y,u\ge a$ with $T=y+u\ge d+a$. Use [C, (5)–(6)] at particle and hole half-counts 17 and 11, weights both one. The derivation of (5) there compares the two orbital lists to the splits multiplied by $T/17$ and $U/11$ times identity plus the same centered matrix $(E-2I/28)/2$. With $b=1-2\mu=-3/14$ set
$$
 U=T+2b,\qquad W=T/34+3U/22-11/14 .
$$
The two mode matrices are bounded by $(11/48)/(a-1)$ using [D, Theorem 1] with restoring count 12. Their centered sum therefore has squared Hilbert-Schmidt norm bounded by
$$
 M=8\left[\frac{11}{48(a-1)}-\frac1{28}\right]=11/9-2/7 .
$$
The tangent at $2\mu$ to $(z-z^2)/2$ in [C] gives coefficient $W>0$ of the remaining fluctuation. Thus we require
$$
 T^2/17+U^2/11\le T+2\mu b+(T+U)/14+M/8+\sqrt{33M/14}\,W.
$$
At $T=d+a$ both the difference of left minus right and its derivative are strictly positive, checked by squaring with signs. The difference is convex. Independently replace the root by $3/2$, an upper bound. All three coefficients of the resulting difference in powers of $T-d-a$ are strictly positive.

For $S'\le82$ it follows that
$$
 \operatorname{Tr}[(D-pI)^2(D-aI)]\le(d-p)^2(d-a). \tag{1}
$$
Indeed, if $y\le a$ this is immediate. Otherwise put $s=(u-a)_+\le\min(y-a,d-y)$ and $L=(d-p)^2$. In an eigenbasis the trace is at most $(y-a-s)L+82s$, which suffices since $L<82<2L$. For the opposite branch use
$$
 \operatorname{Tr}D^2-561p-82\ge0. \tag{2}
$$
This holds since $\operatorname{Tr}D=561$ and the left side exceeds $S'-82$ by $p[561-\binom{56}2 p]>0$.

# Two terminal records

The certificates use the integer comparison of [A,S,J,C]. We specify all counts and destinations, since it matters that no other open case of [Q] is being assumed. Order the inputs $Y,X,X$ by positions $0,1,2$ and denote their half-degrees by $j=(6,11,11)$. The order-two matrices $R_2(*A_i)$ and then $R_2(A_i)$ have the following respective caps:
$$
 \begin{array}{rrr}
 5.37521665&6.89999037&6.89999037\\
 4.82312329&6.71814266&6.71814266
 \end{array}
$$
Both checks verify these by [S] with overlaps $.680,.304,.304$.

Read **two56.jsonl.gz** as $[100x,100s_0,W,D',J',Y']$, with $(x,s_0)=(0,82),(5/2,0)$ and the caps $W$ as numerator-denominator pairs. Take the rows in this order:

* The five norming equations, $F-f$, the constant one, then $\operatorname{Tr}(R_{22}(A_1)R_{22}(A_2))-1=0$ by identical inputs.
* Mixed weights and projections for the three pairs. Then the two- and three-pair moves $0\to1$, $0\to2$, $1\to2$, in that order, each against positions $0,1,2$. A move of $t$ pairs from $i$ to $b$ has ratio
$$
 \frac{\binom{j_i}t\binom{28-j_i+t}t}{\binom{j_b+t}t\binom{28-j_b}t}.
$$
The two smallest half-degrees after the move sum to $17-t\le16$. Thus [C] gives the bound at every destination.
* The own-square comparison $f_{6,6,16}-\|Y^2\|^2$ with $f_{6,6,16}=\binom{12}6\binom{22}6/\binom{28}6$, also by [C]. Take the even self weights of all three inputs and the mixed projection Grams through order 22. Then the removal matrices at orders two (compressed), four and six per slot. Their higher caps need at most $11+3=14$ in pair units.
* The three cubic groups of [J] with one-pair sandwiches exactly at the three ordered moves listed above; again [C] suffices. Use (2) in the first record and (1) as right minus left in the second. Use $D=R_2(A_2)-I+\Gamma(\rho_Y+\rho_X)$ with summed one-body action in the shared generators, as in [T].

Multiply entries of $Y'$ outside the zero-based index list $J'$ by $D'>0$. The first five multipliers are free and the rest are lower triangles by rows with reflection for trace pairing. Both calculations verify per record 787 multipliers, 204 positive definite blocks, 363 positive pivots and 110 exact cancellations including constants. This is impossible since the constant one has a strictly positive price and every other term is nonnegative. This excludes the assumed nonpaired maximizer. The paired trial, polarization argument and unitary invariance prove the theorem.

# Reproduction

Use Python 3.10+ with assertions enabled, keep the previous modules for imports and leave the certificate compressed.

~~~sh
python3 -B verifytwo56.py
python3 -B replaytwo56.py
python3 -B checktwo56.py
~~~

The proof checks use exact arithmetic in raw and transfer coordinates. Additional controls compare the full paired spectra at all three orientations, all 787 paired rows with trial caps and the cubic comparison, and 21 move quantities per record on determinants. They reject 44 changes including alterations to the overlap and square-trace tests. Numerical optimization was used to find candidate multipliers.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Theorem 8 and the discussion following it.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), including the lemmas cited there:

* [A] [Paired levels, norming and projections](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/cross42.pdf).
* [V] [The repeated-input comparison at (5,11,11)](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/variance54.pdf).
* [S] [Order-two caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/six231.pdf).
* [D] [Sharp single-mode estimate](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/sharp14.pdf).
* [J] [Integer comparison and controls](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/joint90.pdf).
* [C] [Yang pairing through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/full32.pdf).
* [T] [Two modes and the centered trace](https://github.com/DelicateNorman/pc-90157/blob/659c35ad4a4a9db07cd50f33000ee422a99f3e1d/range66.pdf).
