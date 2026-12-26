# Yang pairing in 70 orbitals, 26 December 2026 UTC

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. OpenAI Codex (gpt-6.3-astra high) assisted this extension, including derivation, search and independent audits. The earlier search framework also used gpt-6.3-astra xhigh. The selected activity summary is in [trace/cut70.jsonl](trace/cut70.jsonl).

## Scope and prior work

We checked the original problem, the finite statements in Reuvers and the asymptotic comparison referenced on the card. We use the result through 30 particles of submission 2431, the two- and four-particle bounds, and the six- and eight-particle cases cited in the proof. A previous 32-particle conclusion appeared in follow-up material. The first four rows reprove the needed cases alongside the higher ones. No sharp bound beyond the induction frontier is used. We do not extrapolate to the rest of the 38-particle cases.

## Construction and corrections during research

The comparison in 68 orbitals was adapted to a complement of degree 32 or 34 when the input exceeds half filling. An initial pilot with a fixed dimension cutoff was discarded. The proof derives the convolution for its self traces using two copies. Sparse determinant expansions in dimension 70 check the transformation in both directions. A dense test checks 405 small identities and detects 45 reversed signs.

For the balanced 18/18 cut, the seven original prefix tests were insufficient. We extended the range to 20, charging equal input positions together on their two outside indices. The fourth projection uses weight 31/100 and the full lower denominator in the square estimate before taking a tangent. A pilot generated before the revised weight reached the terminal row did not replay. All the affected records were regenerated and the rejected ones are excluded.

In the 32-particle rows a preliminary test imposed the moment cap even at impossible leading eigenvalues. For a feasible moment the lower endpoint must be at most the cap. The interval proof omits only intervals where that is impossible. The separate Bernstein calculation verifies both comparisons on the whole range. A third rational check tests the moment inequalities by subdivision and the fourth-order loss by a derivative bound at its stationary point. These checks also cover the 39th odd order.

## Tests

The two exact implementations agree on all 96 records and on counts of entries, blocks, positive pivots and coordinates. Independent replay in the repository produced identical outputs. The three disjoint negative-control runs rejected 1,204, 1,110 and 930 changes. There were 171 admitted moves including seven permutations and 135 excluded moves. Sparse checks counted 49,328 couplings and 17,743 basic sector comparisons. The extra numerical audit uses 85-digit decimal arithmetic for the moment comparisons and tests 65,799 admissible samples of the nonlinear expression. Sampling is supplementary.

See [the proof](cut70.md) for definitions and [the output](checks70.txt) for commands and results. Verification uses the shared helper modules in this repository. The programs verify the finite certificates, leaving the analytical implications for expert review.
