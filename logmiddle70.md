# Verification of the 40-fermion middle split

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally. OpenAI Codex (gpt-6.3-astra high) assisted the new work. Earlier infrastructure also involved gpt-6.3-astra xhigh.

The [previous extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/9450) left row 23, half-degrees (10,10,15), open. We checked the current [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/), previous submissions and the earlier proofs. We use [the underlying comparison](cut70.pdf) and [the extension](extend70.pdf) in their original order. Neither a general dimension claim nor a classification in the remaining triples is made.

## Search

Weight changes alone left a negative terminal margin. Varying the hypothetical spectral loss indicated that a substantially stronger loss would be needed. We retained the certified loss of 0.597. Experiments with deleting error terms were diagnostic only. Projecting the two-form functional and then the entire group of remaining columns gives two justified changes to the loss polynomial. A fit with common penalty 0.34 and weights 1,1,5 passed. A first search for the leftmost interval over only the top 0.4 units failed, so we extended the scan, then solved all seven intervals including their endpoints and the five cap tests.

## Verification

Both exact methods passed in a fresh export of the previous commit with the new files added. They agree on 12 records, 10,782 prices, 3,066 blocks, 5,166 positive pivots and 1,572 cancelled coordinates. All six bounds passed by interval subdivision and by quartic Bernstein coefficients. The direct bound with the least slack is above its target by more than 0.012. Independently the critical point check gives slack above 0.014 for all six. The two moment inequalities were checked across the whole interval. The paired normalization and all admitted moves were rechecked. All 370 altered input tests failed as intended.

A separate derivation checked the complex Hilbert–Schmidt inner product with the real basis in the canonical frame. The complex determinant checks in columnmid70.py include a nonreal projection coefficient. They test the identities without assuming the sampled forms maximize the product. The nonlinear and high precision diagnostics are additional tests. The inequalities in the proof and the exact comparisons certify the result.

See [commands and output](checksmiddle70.txt) and the [selected activity summary](trace/middle70.jsonl). The timestamps refer to local file events and are not a complete session transcript.
