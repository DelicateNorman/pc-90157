# Yang pairing through twenty orbitals and for two four-forms in general

Partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) · [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

Write $(a,b,c)=(k,n-k,m-n)$ for the three half-degrees. The table gives the sharp **squared** norm of the top exterior product in the orthonormal determinant convention. The same value is the sharp largest eigenvalue in the question's binomial trace convention. For trace one divide by the trace of the selected cut. Arbitrary complex competitors are allowed. Equality cases are included.

| Half-degrees (in any order) | Orbitals | Sharp value | Proof |
|---|---|---|---|
| $(2,2,m-4)$ | $2m$, $m\ge5$ | $6(m-2)(m-3)/(m(m-1))$ | [General PDF](extension.pdf) · [source](extension.md); at $m=6$ see [twelve orbitals PDF](proof.pdf) · [source](proof.md) |
| $(2,3,3)$ | 16 | $25/7$ | [Sixteen orbitals PDF](six.pdf) · [source](six.md) |
| $(3,3,3)$ | 18 | $100/21$ | [Balanced PDF](balanced.pdf) · [source](balanced.md) |
| $(2,3,4)$ | 18 | $25/6$ | [Mixed PDF](mixed.pdf) · [source](mixed.md) · [certificate](certificate.py) · [second verification](interpolation.py) |
| $(3,3,4)$ | 20 | $35/6$ | [Twenty orbitals PDF](twenty.pdf) · [source](twenty.md) · [scalar certificate](scalar.py) |
| $(2,4,4)$ | 20 | $5$ | [Two eight-forms PDF](equal8.pdf) · [source](equal8.md) · [checks](sum244.py) |
| $(2,3,5)$ | 20 | $14/3$ | [Mixed twenty PDF](mixed20.pdf) · [source](mixed20.md) · [certificate](boxes235.py) · [second verification](replay235.py) |

Together with [Yang's known two-particle theorem](https://arxiv.org/pdf/1711.07943v3) (Theorem 5.5 and permutation of the slots), this covers **all cuts through twenty orbitals**. Indeed, after sorting, every positive triple of sum at most ten either starts with one, starts with two twos, or is one of the six exceptional triples in the table. The general conjecture remains open here.

## Additional bounds in 22 orbitals

[Comparison paper PDF](compare22.pdf) · [source](compare22.md) · [exact checks](compare22.py). Write $F_{abc}$ for the same squared optimum. The new estimates are **upper bounds, not sharpness claims**:

$
 224/33\le F_{335}<157/20,\quad
 245/33\le F_{344}\le325/33,\quad
 F_{245}\le221/33,\quad F_{236}\le680/121 .
$

Moreover a strict violation for $(3,3,5)$ would force a larger **relative** violation for $(3,4,4)$. In particular a sharp proof for the latter suffices for both. The note uses the [preceding exact results](https://github.com/DelicateNorman/pc-90157/tree/efbcf0e9f71f2dffe5ccfd1e0ad55c4058d89407) as inputs to a dimension recurrence.

## Reading order

Read the papers in table order. The twelve-orbital proof covers the sign exception in the four-form estimate. The sixteen-orbital proof uses the four-form result and supplies the determinant identity used later. The balanced proof uses two bounds on a purity. The mixed proof uses the balanced result, a matrix trace inequality and an exact two-variable polynomial check. For example its cuts retaining four of ten, four of twelve and six of fourteen have traces 210, 495 and 3003 respectively.

The first twenty-orbital paper builds on the balanced proof and the paired-level decomposition. A nearest-overlap exclusion and two simultaneous weighted removal estimates bound a residual sum over all 190 eigenvectors. It treats six of twelve and six of fourteen fermions at traces 924 and 3003. All the preceding papers are retained from the [eighteen-orbital version](https://github.com/DelicateNorman/pc-90157/tree/401c13ea5a8e85de5c7e21ca47eac34f09631554).

The last two papers both use the $(3,3,4)$ theorem in the [preceding version](https://github.com/DelicateNorman/pc-90157/tree/b83539ac60621a0cf5f5fd65fa4b1ace204cb447). In $(2,4,4)$ the same sum over contractions is computed in two different bases. In $(2,3,5)$ the degrees differ, and a bound on the weighted sum of complementary occupations gives the required estimate.

[Work log](log.md) · [Outputs](checks.txt) · [Selected research operations and tool excerpts](trace/actions.jsonl)

## Verification

No official checker. Use CPython 3.12.3 with assertions enabled, working in this directory. For the finite step (10)–(11) in the mixed paper use either of these exact implementations:

    python3 -B certificate.py
    python3 -B interpolation.py

The first uses SymPy 1.14.0 for the initial polynomial basis change, then integer bisection. It checks 237 terminal boxes with at most 18 bisections on a path. The second uses only the Python standard library. It computes the signs afresh with rational interpolation at a different degree, reversing the order of the cuts. It proves 165 boxes and excludes 117 others. Neither accepts on the basis of sample values alone.

For the comparison in 22 orbitals, run the first command for exact rational checks of the dimension factors, four scalar certificates and summation margins. The second is an optional numerical check of the two-stage basis choice in small dimensions (NumPy 2.5.5).

    python3 -B compare22.py
    OPENBLAS_NUM_THREADS=1 python3 -B projection.py

For the twenty-orbital scalar lemma, the article gives a direct low-degree polynomial check and the first command here verifies its coefficients by rational interpolation. The second checks occupation, contraction and determinant identities on exact examples:

    python3 -B scalar.py
    python3 -B twenty.py

For $(2,4,4)$ the polynomial signs in (5) can be checked by the stated short expansions. For $(2,3,5)$ the finite step in (8) has two exact verifications, by subdivision (262 terminal boxes) and interpolation (166 proved and 260 outside the region). Only boxes235.py uses SymPy in this group. The final command checks mixed moments and the rectangular equality matrix.

    python3 -B sum244.py
    python3 -B boxes235.py
    python3 -B replay235.py
    python3 -B check235.py

Additional consistency checks (not substitutes for the proofs):

    python3 -B integer.py
    python3 -B blocks.py
    python3 -B split.py
    python3 -B algebra.py
    python3 -B six.py
    python3 -B balanced.py
    OPENBLAS_NUM_THREADS=1 python3 -B mixed.py

The first two check the twelve-orbital identities and reconstruct the physical reduction. The third uses exact complex arithmetic for the polarized split formula and paired reductions on six sizes. The fourth checks the symbolic gap and the endpoint with SymPy. The fifth and sixth check the six-form estimates and extremal examples. The last reconstructs the mixed transfer and incidence counts, then uses NumPy 2.5.5 to test the matrix bounds on a noncommuting sample with a singular occupation operator.

Earlier pins: [twelve orbitals](https://github.com/DelicateNorman/pc-90157/tree/be149724e1907e8b998eed0d8aa2fff5e2ee00cc) · [two four-forms](https://github.com/DelicateNorman/pc-90157/tree/f71ea66ff5994587cbe6e4849073a4f0ed043b35) · [sixteen orbitals](https://github.com/DelicateNorman/pc-90157/tree/c096154bc9f8488129c6a3498a6ce2220d44076c) · [balanced eighteen](https://github.com/DelicateNorman/pc-90157/tree/1bc1c306053d612b187fc7ffce79eeca3c8f9ddc). Earlier scope statements describe those papers individually.

Text and data CC BY 4.0; code Apache-2.0. Assisted by OpenAI Codex (gpt-6.3-astra xhigh).
