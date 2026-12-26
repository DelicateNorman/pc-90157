# Checking the 42-fermion step

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally. OpenAI Codex (gpt-6.3-astra high) assisted with the new work. Earlier infrastructure also involved gpt-6.3-astra xhigh.

We checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and the scope of [the 40-particle result](middle70.pdf). The previous case supplies the last missing induction input. The four new triples are sorted by increasing smaller half-degree and use no bound from a later triple. The unrestricted conjecture remains open here.

## Search

Preliminary work on the first two rows was conditional until the 40-particle induction was complete. We retained a longer sequence of prefix bounds for row 24 and polarization on the last two slots. The direct and replay calculations for row 25 use different permitted lower bounds for the weighted average, as explained in the paper.

For rows 26 and 27 the mixed projection error is smaller by the inequality between twice a product and the sum of squares. We searched the penalty and outer weights jointly. The final row uses a different penalty in the third test. In row 26 an initial endpoint 6.989 failed its first interval test. The pair of upper bound and threshold can change discretely. We moved it to 6.990, rebuilt the missing terminal certificate and reevaluated the lower bound of the following interval there.

## Independent tests

All four groups pass both the original trace and transfer calculations. Each gives 37 records, 33,042 entries, 9,377 blocks, 15,881 positive pivots and 4,827 cancelled coordinates. Each lower bound also passes by isolating the positive critical point of the quartic loss. The separate sparse computation checks 300 admitted and 204 excluded moves and 88,720 couplings over rows 0 through 27. The nonlinear checks are only supplementary. We matched the output after adding the new files to a fresh export of the preceding commit.

The first negative test for the first floor in row 26 raised 30.437 to 30.467. This remained provable. Direct subdivision gives a lower bound above 30.4729, the Bernstein check above 30.4744 and the stationary calculation above 30.47447. The final controls require acceptance at 30.467 and rejection at 30.477 with those same parameters. The paper still uses 30.437. Rejection means that the fixed calculation no longer certifies an input. No optimality of the lower bounds is assumed. In all, 1,172 altered inputs are rejected.

[Output](checksstep70.txt) and [selected steps](trace/step70.jsonl). The latter use local file modification times and are a partial action summary.
