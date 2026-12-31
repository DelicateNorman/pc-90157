# The 72-orbital middle cut

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally. OpenAI Codex assisted the derivation and checks using gpt-6.3-astra high and earlier infrastructure using gpt-6.3-astra xhigh. The dated activity file records selected stages using file modification times in UTC.

## Status and scope

We checked [the problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816), [the problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and GitHub submissions for the problem number in both formats. [The preceding submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9673) explicitly excludes the pair (18,9) in the notation (n,k). The trial value and normalization agree with the [finite conjecture](https://arxiv.org/abs/1711.07943v3), which is distinguished from the [leading asymptotic result](https://arxiv.org/abs/2612.22877v1). We found no prior resolution of this cut in the material checked. That search cannot establish priority.

## Construction

After the eight preceding triples we used polarization to identify the first two factors. Their amplitudes agree in every common frame. Applying the original sum-of-squares tree before reducing the separate amplitude caps avoids a circular hypothesis. The prefix certificates bound the top eigenvalue of the mean and constrain the fourth and sixth powers of its canonical coefficients.

The earlier search produced four useful cap certificates and a trial identity. The latter used stronger numerical assumptions than the cap records justified. In particular a variance cap of 58 and a mixed cap of 259 would need new arguments if used directly. We retained only its exact linear identity. Keeping the individual trace errors on both particles and holes, as well as the diagonal fluctuation, gave a second spectral estimate in the small-purity branch. A third-order primitive correction in the odd self traces and a change of Young parameters then reduced the cost of the common row. The variance of the mean around the cubic center has different useful bounds depending on the sign of the change in threshold.

The final estimate also uses that the three deviations of the mean eigenvector sum to zero, with two equal. We combined the fourth-order, common and cubic contributions at their actual prices. On the bottom interval plain nonnegativity suffices. All later intervals use the square estimate.

## Checks and limitations

Both coordinate systems checked 6,152 elementary prefix comparisons and 116 norming leaves, with 29 empty and 292 priced leaves in the overlap tree. The five identities have 4,776 prices in total, 2,376 positive pivots and 56 cancelled coordinates per identity. The encoded index sets have length 58 because two extra equation positions were included in the denominator convention. Only the exact sum and signs are required.

Direct bracketing of the stationary point on each fourth-order loss gives a least surplus greater than 0.3767 after division by the fourth-order price. Independent triangular inversions, dyadic roots, affine minimization and Bernstein subdivision give a least surplus greater than 0.3817. These margins measure the surplus in the certificate. The paired states attain the eigenvalue bound. Both minima occur on [7.273,7.276] with S at most 1/8. All intervals are closed, so both 6.5 and the purity breakpoint are covered. The shifted threshold is capped at the local upper endpoint in the general statement. The cost estimate always uses the global threshold.

We checked rejection of an invalid tree split, a false matrix cap, changes to data, signs and prices, an incomplete interval cover, a zero surplus and an excessive required value on the closest interval. The scalar controls weaken the hypotheses or tighten the proposed bounds beyond what the given tests certify. Failure of these sufficient tests alone gives no counterexample to the conjecture.

We rechecked the new finite arguments using both methods and relied on the earlier proofs for their stated inputs. This is a computer-assisted partial result. It neither reruns the entire earlier induction nor gives a uniform bound for all particle counts and dimensions.
