# Yang pairing: all even cuts through 32 fermions and results at higher orders

Partial result for [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) · [submission #2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

## Six further triples in 72 orbitals

[Proof](more72/more72.pdf) · [Source](more72/more72.md) · [Reproduction and outputs](more72/README.md) · [Log](more72/log.md)

The additional triples give 33 ordered cuts, including 10/28, 12/26 and 14/24 at 38 particles. They complete all 10- and 12-particle reductions at even particle counts in this dimension. The cuts 16/22 and 18/20 at 38 particles remain outside the result.

## All even cuts through 36 fermions in 72 orbitals

[Proof](central72/central72.pdf) · [Source](central72/central72.md) · [Reproduction and outputs](central72/README.md) · [Log](central72/log.md)

The sharp value at 18/18 is 60928725/25172. Permuting the three slots also gives the sharp values at 18/36 and 36/18 for 54 particles. Together with the previous proof below, this completes all even cuts through 36 fermions in this dimension.

## 72 orbitals through 34 particles and unequal cuts at 36 particles

[Proof](cut72.pdf) · [Source](cut72.md) · [Tables](cutparams72.py) · [Certificates](cut72.json.gz) · [Outputs](checks72.txt) · [Log](logcut72.md) · [Selected activities](trace/cut72.jsonl)

The new comparisons give 3206775/1798 at 16/18 and 4061915/1798 at 16/20. The separate central72 proof above treats 18/18. Keep the archive compressed. With Python 3.10 or later and assertions enabled, run from this directory

~~~sh
python3 -B verifycut72.py
python3 -B replaycut72.py
python3 -B checkcut72.py
~~~

Optional additional checks are stationary72.py and sparse72.py. The replay can use gmpy2.

## All even cuts in 70 orbitals

[Proof](close70.pdf) · [Source](close70.md) · [Final tables](closeparams70.py) · [Certificates](close70.json.gz) · [Output](checksclose70.txt) · [Log](logclose70.md) · [Selected actions](trace/close70.jsonl)

The final two triples give 94853472/22475 at 22/22 and 295429043/67425 at 22/24. This completes the dimension. Run from the repository root with assertions enabled.

~~~sh
python3 -B verifyclose70.py
python3 -B replayclose70.py
python3 -B checkclose70.py
~~~

Additional checks use stationclose70.py, sparseclose70.py and auditclose70.py. Earlier proofs and commands follow in reverse chronological order within this dimension.

## Noncentral even cuts at 44 fermions in 70 orbitals

[Proof](two44.pdf) · [Source](two44.md) · [Rows 28 and 29](params44.py) · [Certificates](two44.json.gz) · [Output](checkstwo44.txt) · [Log](logtwo44.md) · [Selected actions](trace/two44.jsonl)

We prove sharp values at 18/26 and 20/24. The paper above resolves the remaining 22/22 cut. Run from the repository root with assertions enabled.

~~~sh
python3 -B verifytwo44.py
python3 -B replaytwo44.py
python3 -B checktwo44.py
~~~

Additional checks use stationtwo44.py, sparsetwo44.py and audittwo44.py.

## All even cuts through 42 fermions in 70 orbitals

[Proof](step70.pdf) · [Source](step70.md) · [Rows 24 to 27](stepparams70.py) · [Certificates](step70.json.gz) · [Output](checksstep70.txt) · [Log](logstep70.md) · [Selected actions](trace/step70.jsonl)

The last four triples at 42 fermions give 3387624/899 at 20/22 and cover every smaller even split. Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B verifystep70.py
python3 -B replaystep70.py
python3 -B checkstep70.py
~~~

For additional checks run stationstep70.py, sparsestep70.py and auditstep70.py. All prior commands below are unchanged.

## All even cuts through 40 fermions in 70 orbitals

[Proof](middle70.pdf) · [Source](middle70.md) · [Row 23](midparams70.py) · [Certificates](middle70.json.gz) · [Output](checksmiddle70.txt) · [Log](logmiddle70.md) · [Selected actions](trace/middle70.jsonl)

Two projections in the fourth-order estimate give 62106440/18879 at 20/20 and 20/30. This completes the 40-particle step. Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B verifymiddle70.py
python3 -B replaymiddle70.py
python3 -B checkmiddle70.py
~~~

For additional checks run stationmid70.py, columnmid70.py, sparsemid70.py and auditmiddle70.py. All prior commands below are unchanged.

## All even cuts through 38 fermions in 70 orbitals

[Proof](extend70.pdf) · [Source](extend70.md) · [New tables](extra70.py) · [Certificates](extend70.json.gz) · [Output](checksextend70.txt) · [Log](logextend70.md) · [Selected steps](trace/extend70.jsonl)

We finish 18/20 at 38 particles and prove all the remaining nonmiddle cases at 40 particles. The later paper above resolves the 20/20 cut. The argument continues the [preceding induction](cut70.pdf). Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B verifyextend70.py
python3 -B replayextend70.py
python3 -B checkextend70.py
~~~

For additional checks run stationextra70.py, sparseextra70.py and auditextend70.py. The replay can use gmpy2. The commands below for the earlier rows are unchanged.

## All even cuts through 36 fermions in 70 orbitals

[Proof](cut70.pdf) · [Source](cut70.md) · [Tables](cutparams70.py) · [Certificates](cut70.json.gz) · [Verification output](checks70.txt) · [Log](log70.md) · [Selected actions](trace/cut70.jsonl)

The 17 triples include a new verification of the 32-particle prerequisites. They cover all even splits at 34 and 36 particles, four splits up to transposition at 38 particles and the corresponding permutations. For 18/18 the maximum at binomial trace is 40619150/18879. The general finite conjecture is open in this work.

Run from the repository root with Python 3.10 or later and assertions enabled. The first two scripts independently verify the 96 terminal records and 14 fourth-order bounds. The third checks pairing, move coefficients and rejection of altered inputs. For acceleration the replay can use gmpy2. No optimizer or numerical search is needed.

~~~sh
python3 -B verifycut70.py
python3 -B replaycut70.py
python3 -B checkcut70.py
~~~

Additional checks use Python 3 and, for the final command, NumPy.

~~~sh
python3 -B stationary70.py
python3 -B sparse70.py
python3 -B auditcut70.py
python3 -B testholes70.py
~~~

## All even cuts in 68 orbitals

[Twelve-page proof](all68.pdf) · [Source](all68.md) · [Tables](tables68.py) · [Integer certificates](all68.json.gz) · [Raw traces](verifyall68.py) · [Transfer coordinates](replayall68.py)

This gives the exact Yang pairing value for 528 ordered choices in 68 orbitals. Of the 96 sorted triples, the last 24 account for 126 ordered choices. For example, the 16/18 cut of 34 particles has maximum 7811375/5394 at binomial trace. The induction uses only earlier sharp bounds and permutations. This is a partial result for the general conjecture.

Run from the repository root with Python 3.10 or later and assertions enabled. The first two programs independently verify the overlap trees, 2,038 prefix leaves, 23 fourth-order floors and 152 terminal records with 63,299 positive pivots. They call the [interval](verifyfloor68.py) and [Bernstein](replayfloor68.py) routines respectively. The [controls](checkall68.py) also test paired spectra and 5,084 corrupted inputs. To split the controls, pass disjoint lists of row indices covering 0 through 23. The [last program](audit68.py) below is an additional high-precision and numerical check. Its sampling is supplementary.

~~~sh
python3 -B verifyall68.py
python3 -B replayall68.py
python3 -B checkall68.py
python3 -B audit68.py
~~~

The three optional NumPy checks described in the paper exercise the underlying identities. See [output](checks.txt), [work log](log.md) and [selected timestamped actions](trace/actions.jsonl). Older sections below refer to the corresponding stages of this work.

## All even cuts in 66 orbitals

[Eight-page proof](end66.pdf) · [source](end66.md) · [parameters](dataend66.py) · [certificate](end66.json.gz) · [trace check](verifyend66.py) · [transfer check](replayend66.py)

This completes all 91 sorted triples, or all 496 ordered choices, in dimension 66. At binomial trace the maximum is 26395237/13485 for 18/20, 18/28 and 20/28, and 184766659/80910 for 20/20 and 20/26, including both orders. The new fourth-order test uses two different weights to eliminate the third primitive component and match the first when the two input degrees differ. The full conjecture in arbitrary dimension remains open in this work.

Run the previous checks in the sections below for the earlier bounds. Use Python 3.10+ with assertions enabled. The first two commands independently verify the spectral and terminal data of the last two triples. They also run the [interval](verifyfour66.py) and [Bernstein](replayfour66.py) checks of the new scalar inequalities. The third checks paired spectra and 486 changes to the certificates or their required floors. The fourth uses NumPy to test the identities on small exterior powers.

~~~sh
python3 -B verifyend66.py
python3 -B replayend66.py
python3 -B checkend66.py
python3 -B checkmapsend66.py
~~~

The remaining counts in older sections below refer to the corresponding stages of the proof.

## Sharp 18/22, 18/26 and 22/26 cuts in 66 orbitals

[Four-page proof](wmean66.pdf) · [source](wmean66.md) · [parameters](wtables66.py) · [certificate](wmean66.json.gz) · [trace check](verifywmean66.py) · [transfer check](replaywmean66.py) · [altered records](checkwmean66.py) · [complex ensemble tests](checkorbital66.py)

At binomial trace the exact maximum is 5842424/2697 in all six orders. The key lemma bounds a weighted sum of one-body matrices for the modes above 1/3 of an ensemble with mean one-body matrix I/3. Use it on the remaining spectrum after separating the top mode. This resolves row 16 of [the earlier comparison](all66.pdf). With row 19 below we have 89 exact triples out of 91 and 487 of the 496 ordered choices. The remaining triples are (9,10,14) and (10,10,13).

Run the checks in the next section for the previous results. Use Python 3.10+ with assertions enabled for the new checks. The first two independently verify the spectral data, scalar estimates and eleven records. The third checks the six paired spectra, the moves and 374 corruptions. The fourth requires NumPy and tests the weighted calculation with complex coefficients.

~~~sh
python3 -B verifywmean66.py
python3 -B replaywmean66.py
python3 -B checkwmean66.py
python3 -B checkorbital66.py
~~~

## Sharp 20/22, 20/24 and 22/24 cuts in 66 orbitals

[Four-page proof](sharp66.pdf) · [source](sharp66.md) · [parameters](sharptables66.py) · [certificate](sharp66.json.gz) · [direct check](verifysharp66.py) · [replay](replaysharp66.py) · [controls](checksharp66.py)

The maximum at trace equal to the binomial coefficient is exactly 66457573/26970 in all six orders. This resolves row 19 of [the preceding bound](all66.pdf) and raises coverage to 88 out of 91 triples and 481 out of 496 ordered choices. The three remaining triples are (9,10,14), (9,11,13) and (10,10,13).

Use Python 3.10+ with assertions enabled. The first two commands recheck the previous bounds used here. The next two check the spectral input, all four stages, the new estimate separating the largest eigenmode, and all 21 exact records. The last command checks the six paired spectra and the transfer factors, then tests 714 changes to the certificates.

~~~sh
python3 -B verifyall66.py
python3 -B replayall66.py
python3 -B verifysharp66.py
python3 -B replaysharp66.py
python3 -B checksharp66.py
~~~

## Yang pairing in 66 orbitals with four remaining triples

[Proof and table of splits](all66.pdf) · [source](all66.md) · [parameters](tables66.py) · [certificate](all66.json.gz) · [trace check](verifyall66.py) · [transfer replay](replayall66.py)

The paired value is sharp for 87 of the 91 triples, including every even cut through 36 particles and from 50 particles in this dimension. This covers 475 of the 496 ordered choices of particle and retained particle numbers. The remaining four triples have strict upper bounds within 1.5%, 0.5%, 3% and 0.35% of the paired value in rows 13, 16, 17 and 19 respectively.

Use Python 3.10+ with assertions enabled. Keep the certificate compressed and earlier modules in place. The first two commands include the scalar checks. The next two run those separately. The next two check dependencies, spectra, error detection and the changes of normalization. The last two need NumPy and test the projection and common primitive identity. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall66.py
python3 -B replayall66.py
python3 -B verifyaffine66.py
python3 -B replayaffine66.py
python3 -B checkall66.py
python3 -B checkscale66.py
python3 -B checkcross64.py
python3 -B checkcommon60.py
~~~

## Every even reduction in 64 orbitals

[Eleven-page proof](all64.pdf) · [source](all64.md) · [tables](tables64.py) · [certificate](all64.json.gz) · [trace check](verifyall64.py) · [transfer replay](replayall64.py)

The 17 new rows give the sharp value for 46 unordered splits. Together with earlier results they cover all 85 triples of positive half-degrees summing to 32. The proof projects out a scalar term before applying Cauchy. Three rows use the resulting bound repeatedly with tighter moment estimates.

Use Python 3.10+ with assertions enabled. Keep the certificate compressed and earlier modules in place. The first two commands include the scalar checks. The next two run them separately. The last three check scope, spectra, error detection and the new and earlier identities on small complex examples. The final two commands need NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall64.py
python3 -B replayall64.py
python3 -B verifyaffine64.py
python3 -B replayaffine64.py
python3 -B checkall64.py
python3 -B checkcross64.py
python3 -B checkcommon60.py
~~~

## Every even reduction in 62 orbitals

[Nine-page proof](all62.pdf) · [source](all62.md) · [tables](data62.py) · [certificate](all62.json.gz) · [trace check](verifyall62.py) · [transfer replay](replayall62.py)

The ten new rows cover 25 unordered splits including 18/18, 20/20 and 22/22. The proof keeps an affine estimate in two spectral moments and uses a smaller contraction bound for the last row. Together with earlier results this gives the sharp value for all 80 unordered triples of positive half-degrees summing to 31.

Use Python 3.10+ with assertions enabled. Keep the certificate compressed and earlier modules in place. The first two commands include the scalar checks. The next two run those separately. The last two check scope, spectra, error detection and the common identity in small examples. The last command needs NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall62.py
python3 -B replayall62.py
python3 -B verifycost62.py
python3 -B replaycost62.py
python3 -B checkall62.py
python3 -B checkcommon60.py
~~~

## Every even cut of 34 fermions in 62 orbitals

[Seven-page proof](full62.pdf) · [source](full62.md) · [certificate](full62.json.gz) · [trace check](verifyfull62.py) · [transfer replay](replayfull62.py)

At binomial trace the sharp maxima for 10/24, 12/22, 14/20 and 16/18 are 1142128/2697, 1757120/2697, 3865664/4495 and 2657644/2697 respectively. The theorem also includes their complementary formulations. The last two cases use a common primitive test with a centered one-body difference for unevenly spaced degrees.

Use Python 3.10+ with assertions enabled. Keep the certificate compressed and leave the earlier modules in place. The first two commands include the scalar checks. The next two run them separately. The last two check scope, spectra, error detection and the common identity in small examples. The last command needs NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyfull62.py
python3 -B replayfull62.py
python3 -B verifymean62.py
python3 -B replaymean62.py
python3 -B checkfull62.py
python3 -B checkcommon60.py
~~~

## Sharp values for all even cuts in 60 orbitals

[Seven-page proof](all60.pdf) · [source](all60.md) · [certificate](all60.json.gz) · [trace check](verifyall60.py) · [transfer replay](replayall60.py)

The common maximum for 18/20, 18/22 and 20/22 at binomial trace is 10850216/10005. The only maximizing states in these cases are normalized pairing powers up to phase and orbital unitaries. This settles the last of the 75 sorted triples in 60 orbitals. The proof uses one primitive test for three lifted errors, together with the previously proved 16/22 and 22/22 result.

Use Python 3.10+ with assertions enabled. Leave the certificate compressed and keep the earlier modules in place. The first two commands include the scalar checks. The next two run them separately. The last two check scope, spectra, error detection and the common identity. The final command needs NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall60.py
python3 -B replayall60.py
python3 -B verifymean60.py
python3 -B replaymean60.py
python3 -B checkall60.py
python3 -B checkcommon60.py
~~~

## Earlier 0.8 percent bound in 60 orbitals

[Proof](cuts38.pdf) · [source](cuts38.md) · [certificate](cuts38.json.gz) · [constants](coeffs38.txt) · [case order](prices38.py) · [trace check](verifycuts38.py) · [transfer replay](replaycuts38.py)

In this earlier calculation, 74 of the 75 sorted triples have sharp pairing values, including 16/22 and 22/22 at 16275324/16675. The three equivalent splits 18/20, 18/22 and 20/22 have common maximum at least 10850216/10005 and strictly below 455709072/416875. The latter is 126/125 times the former. All values use binomial trace.

Leave the compressed data and earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands include the scalar checks. The next two run them separately. The last two check the proof order, spectra, transfer coefficients and rejection of altered inputs. gmpy2 is optional for speed.

~~~sh
python3 -B verifycuts38.py
python3 -B replaycuts38.py
python3 -B verifyproducts38.py
python3 -B replayproducts38.py
python3 -B checkplan38.py
python3 -B checkcuts38.py
~~~

## Every even reduction of 36 fermions in 60 orbitals

[Eight-page proof](cuts36.pdf) · [source](cuts36.md) · [certificate](cuts36.json.gz) · [constants](coeffs36.txt) · [case order](prices36.py) · [trace check](verifycuts36.py) · [transfer replay](replaycuts36.py)

At binomial trace the sharp maxima for 12/24, 14/22, 16/20 and 18/18 are 420784/725, 571064/725, 3140852/3335 and 1998724/2001 respectively. The proof also gives six complementary formulations. It uses separate spectral weights for two products involving the third reduction.

Keep the certificate compressed and the earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands include the scalar estimates. Commands three and four check them separately. The fifth checks the proof order, scope and coefficients. The last three check certificate errors, spectra and complex examples. NumPy is needed for the last two commands. Installing gmpy2 speeds up the arithmetic.

~~~sh
python3 -B verifycuts36.py
python3 -B replaycuts36.py
python3 -B verifyproducts36.py
python3 -B replayproducts36.py
python3 -B checkplan36.py
python3 -B checkcuts36.py
python3 -B checksplit.py
python3 -B checkodd58.py
~~~

## Every even reduction of 34 fermions in 60 orbitals

[Eight-page proof](full60.pdf) · [source](full60.md) · [certificate](full60.json.gz) · [parameters](data60.py) · [trace check](verifyfull60.py) · [transfer replay](replayfull60.py)

At binomial trace the sharp maxima for 10/24, 12/22, 14/20 and 16/18 are 32368/87, 1229984/2175, 966416/1305 and 1691228/2001 respectively. The theorem includes the complementary splits listed in the proof. The last case conditions the mean two-body spectrum on the one-body purity of the 26-form.

Keep the certificate compressed and the earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands include the scalar estimates. Commands three and four check them separately. The remaining controls test the cases, error detection and the mixed maps from the earlier 58-orbital proof. NumPy is needed for the last command. The transfer replay can use gmpy2 for speed.

~~~sh
python3 -B verifyfull60.py
python3 -B replayfull60.py
python3 -B verifyrates60.py
python3 -B replayrates60.py
python3 -B checkscope60.py
python3 -B checkfull60.py
python3 -B checkodd58.py
~~~

## All even reductions in 58 orbitals

[Seven-page proof](all58.pdf) · [source](all58.md) · [certificate](all58.json.gz) · [parameters](data58.py) · [trace check](verifyall58.py) · [transfer replay](replayall58.py)

At binomial trace, the maximum for retaining $2k$ of $2n$ fermions is $\binom{n}{k}\binom{29-n+k}{k}/\binom{29}{k}$ for $1\le k<n<29$. Four new triples complete the dimension. The proof also classifies maximizers in those cases. The general finite problem remains open here.

Keep the compressed certificate and earlier modules in place. Use Python 3.10+ with assertions enabled. The first two commands check the proof including the scalar estimates, which can also be run separately. The remaining commands run coverage and error controls and the earlier mixed-map examples. NumPy is needed for the last command. The transfer replay can use gmpy2 for speed.

~~~sh
python3 -B verifyall58.py
python3 -B replayall58.py
python3 -B verifyrates58.py
python3 -B replayrates58.py
python3 -B checkscope58.py
python3 -B checkall58.py
python3 -B checkodd58.py
~~~

## Every even cut of 34 fermions in 58 orbitals

[Nine-page proof](full58.pdf) · [source](full58.md) · [certificate](full58.json.gz) · [direct check](verifyfull58.py) · [transfer replay](replayfull58.py)

This adds the 10/24, 12/22, 14/20 and 16/18 splits and their complementary formulations. At 16/18 the maximum at binomial trace is 1427660/2001. The last case uses two unequal-degree lifts and purity bounds for 17- and 19-forms.

Keep all earlier modules for imports and the certificate compressed. Run from the repository root with Python 3.10+ and assertions enabled. The first two commands check the proof, including the [scalar comparison](verifylift58.py) and the [independent polynomial calculation](replaylift58.py) respectively. The final commands test [paired spectra and mutations](checkfull58.py) and [exterior identities](checkodd58.py). Only the last command requires NumPy. The optional gmpy2 package speeds up the replay. See [outputs](checks.txt) and [log](log.md).

~~~sh
python3 -B verifyfull58.py
python3 -B replayfull58.py
python3 -B verifylift58.py
python3 -B replaylift58.py
python3 -B checkfull58.py
python3 -B checkodd58.py
~~~

## Every even cut in 56 orbitals

[Eight-page proof](all56.pdf) · [source](all56.md) · [certificate](all56.json.gz) · [direct proof check](verifyall56.py) · [independent replay](replayall56.py)

For arbitrary unit complex states of 2n fermions, 1 < n < 28, the paired trial is sharp for every even cut. The new cases have maximum 1570426/2415 at binomial trace, for 36 retaining 18 and for 38 retaining 18 or 20. This completes the fixed dimension using [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and their predecessors.

Keep the earlier modules for imports and leave the certificate compressed. Run from the repository root using Python 3.10+ with assertions enabled. The first two commands verify the records and call the [scalar checks](verifydisk56.py) and [Bernstein checks](replaydisk56.py) respectively. The last two run [negative and paired controls](checkall56.py) and [exterior examples](checkmaps56.py). Only the last needs NumPy. The optional gmpy2 package speeds up the replay. See [outputs](checks.txt) and [log](log.md).

~~~sh
python3 -B verifyall56.py
python3 -B replayall56.py
python3 -B verifydisk56.py
python3 -B replaydisk56.py
python3 -B checkall56.py
python3 -B checkmaps56.py
~~~

## The 16/20 and 20/20 splits in 56 orbitals

[Proof](twenty56.pdf) · [source](twenty56.md) · [certificate](twenty56.json.gz) · [direct check](verifytwenty56.py) · [transfer replay](replaytwenty56.py) · [controls](checktwenty56.py)

The exact maximum at binomial trace is 495924/805 for 36 particles retaining 16 or 20, and for 40 retaining 20. This uses the result of [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488) below. The half-degrees (9,9,10) remain open here.

Keep the preceding modules and leave the certificate compressed. Use Python 3.10+ with assertions enabled from the repository root. The first two commands verify the proof. The last runs controls. The optional gmpy2 package speeds up the replay.

~~~sh
python3 -B verifytwenty56.py
python3 -B replaytwenty56.py
python3 -B checktwenty56.py
~~~

## Every even split of 34 fermions in 56 orbitals

[Proof](sharp56.pdf) · [source](sharp56.md) · [certificate](sharp56.json.gz) · [direct check](verifysharp56.py) · [transfer replay](replaysharp56.py) · [controls](checksharp56.py) · [outside tests](checkdisk56.py)

This closes the gap in [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488). At binomial trace the exact maximum for 16/18 is 285532/483. The same value holds for 16/22 at 38 particles and 18/22 at 40 in 56 orbitals. The proof combines the three outside four-form equations using a single derivative of the paired amplitudes.

Use Python 3.10+ with assertions enabled from the repository root. Keep earlier modules for imports and leave the certificate compressed. The first two commands verify the proof independently. The last two are controls. The optional gmpy2 package speeds up the replay. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifysharp56.py
python3 -B replaysharp56.py
python3 -B checksharp56.py
python3 -B checkdisk56.py
~~~

## Within half a percent for all even splits of 34 fermions in 56 orbitals

[Proof](half56.pdf) · [source](half56.md) · [certificate](half56.json.gz) · [direct check](verifyhalf56.py) · [transfer replay](replayhalf56.py) · [controls](checkhalf56.py) · [primitive tests](checkstring56.py)

This strengthens the bounds of [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488). For the 16/18 split, the maximum at binomial trace lies in [285532/483, 4782661/8050). The interval also holds for 16/22 at 38 particles and 18/22 at 40. The exact value in these cases remains open here.

Keep earlier modules in place and leave the certificate compressed. Run Python 3.10+ from the repository root with assertions enabled. The first two commands verify the proof in different coordinates. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifyhalf56.py
python3 -B replayhalf56.py
python3 -B checkhalf56.py
python3 -B checkstring56.py
~~~

## Within 0.75 percent for all even splits of 34 fermions in 56 orbitals

[Proof](cov56.pdf) · [source](cov56.md) · [certificate](cov56.json.gz) · [raw calculation](verifycov56.py) · [transfer calculation](replaycov56.py) · [controls](checkcov56.py) · [outside products](checkoutside56.py)

This strengthens [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488). The sharp maximum for 16/18 is in the interval [285532/483, 28767349/48300), with the binomial trace. The same bound holds for 16/22 at 38 and 18/22 at 40 in 56 orbitals. Whether the lower endpoint is sharp for 16/18 remains open. A covariance estimate in four outside orbitals restricts the contribution of two different positions on the active paired lines.

Keep the certificate compressed and the preceding modules in place. Run Python 3.10+ from the repository root with assertions enabled. The first two commands verify the proof. The last uses NumPy. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifycov56.py
python3 -B replaycov56.py
python3 -B checkcov56.py
python3 -B checkoutside56.py
~~~

## Within one percent for all even cuts of 34 fermions in 56 orbitals

[Proof](percent56.pdf) · [source](percent56.md) · [certificate](percent56.json.gz) · [raw traces](verifypercent56.py) · [transfer replay](replaypercent56.py) · [controls](checkpercent56.py)

The remaining split 16/18 has maximum at least 285532/483 and strictly below 7209683/12075. The same interval applies to 16/22 at 38 particles and 18/22 at 40 in 56 orbitals, with the binomial trace. Every other even split of 34 in 56 has the exact paired value by the earlier papers, including [the three unequal splits](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477). The exact maximum for 16/18 is still open here.

Run from the repository root with Python 3.10+ and assertions enabled. Leave the certificate compressed and keep earlier modules in place. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifypercent56.py
python3 -B replaypercent56.py
python3 -B checkpercent56.py
~~~

## Three unequal splits in 56 orbitals

[Proof](mean56.pdf) · [source](mean56.md) · [certificate](mean56.json.gz) · [raw traces](verifymean56.py) · [transfer replay](replaymean56.py) · [controls](checkmean56.py) · [orbital tests](checkorbitmean56.py)

For 34 particles split 14/20, 36 split 14/22 and 42 split 20/22, the sharp maximum at binomial trace is 60112/115. Equality requires normalized pairing powers up to phase and orbital unitaries. This builds on [the preceding 56-orbital comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467). The proof uses a mean over three particle numbers. It does not settle 16/18.

Run from the repository root with Python 3.10+ and assertions enabled. Leave the certificate compressed and keep the earlier modules. The first two commands independently verify the proof. The last command requires NumPy. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifymean56.py
python3 -B replaymean56.py
python3 -B checkmean56.py
python3 -B checkorbitmean56.py
~~~

## Two additional cases in 56 orbitals

[Four-page proof](two56.pdf) · [source](two56.md) · [two certificates](two56.jsonl.gz) · [raw comparison](verifytwo56.py) · [transfer replay](replaytwo56.py) · [controls](checktwo56.py)

The half-degrees (6,11,11) yield both 12/22 at 34 particles and 22/22 at 44 particles. In 56 orbitals the sharp maximum in each case is 420784/1035 at traces 548354040 and 2104098963720 respectively. Equality requires normalized pairing powers up to phase and orbital unitaries. The common repeated input gives a paired overlap below .304 and a variance bound of 33/14. The proof uses the through-32 result for the transfers.

Run Python 3.10+ with assertions enabled and keep the earlier modules in place. The archive stays compressed. See [outputs](checks.txt) and [log](log.md).

~~~sh
python3 -B verifytwo56.py
python3 -B replaytwo56.py
python3 -B checktwo56.py
~~~

## Yang pairing through 32 fermions

[Proof](full32.pdf) · [source](full32.md) · [20 terminal records](full32.jsonl.gz) · [five sector trees](sectorsfull32.jsonl.gz) · [direct verification](verifyfull32.py) · [independent replay](replayfull32.py)

The new results are the last five 16/16 cases in even dimensions 56 through 64, with unrestricted complex competitors and equality only for normalized pairing powers up to phase and orbital unitaries. Together with [smaller dimensions](thirtytwo.pdf), [larger dimensions](range66.pdf), [unequal cuts](joint68.pdf) and [up to 30 particles](complete30.pdf), this gives the exact even conjecture for 2n particles, 2r retained, 2m orbitals, 1 ≤ r < n < m and n ≤ 16. The general conjecture is open.

A third mode of the two-body reduction limits the contribution of the remaining spectrum. The direct check uses boxes; the independent calculation uses a quadratic in the weighted sum of eigenvalues. See [parameters](full32params.py), [paired tests](sinefull32.py), [Newton and matrix replay](replaysinefull32.py), [controls](checkfull32.py), [spectral and orbital examples](checkmodesfull32.py), [outputs](checks.txt) and [work log](log.md). Keep the earlier modules in place and leave both archives compressed. Run Python 3.10+ with assertions enabled; gmpy2 is optional. The final command uses NumPy.

~~~sh
python3 -B verifyfull32.py
python3 -B replayfull32.py
python3 -B checkfull32.py
python3 -B checkmodesfull32.py
~~~

## Earlier result: all even splits of 32 fermions from 66 orbitals

[Proof](range66.pdf) · [source](range66.md) · [57 terminal records](range66.jsonl.gz) · [ten sector trees](sectorsrange66.jsonl.gz) · [direct verification](verifyrange66.py) · [independent replay](replayrange66.py)

The new cases are the seven middle splits in even dimensions 66 through 78, at trace 601080390. Equality holds precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. At that stage the remaining 32-particle cases were 16/16 in 56, 58, 60, 62 and 64 orbitals. The general conjecture remains open.

**Correction for lower square-trace rows.** See [page 8](range66.pdf#page=8) and the [exact adjustment check](checktrace66.py). For the lower cutoff only, the records in dual64, joint68, harmonic70, tilted88, active86, middle84, middle82 and middle80 use Tr(D²) − 496p in place of Tr((D − pI)²), where p = 240/[m(m−1)]. This adds the positive constant 16p(m−16)/(m−1) to the centered quantity. The row is therefore still nonnegative on the stated branch. The spectral upper bounds and branch selection use the centered quantity throughout. The proof gives the exact conversion between the two multiplier conventions.

The common argument uses one sorting position per dimension, unrestricted outside means and slope 7/5 for the second mode. See the [two-column check](sinerange66.py) and [replay](replaysinerange66.py), [mixed test](mixedrange66.py), [coefficients](rangeparams66.py) and [Newton calculation](replaymixedrange66.py), [sector comparison](sectorsrange66.py) and [positive-vector check](replaysectorsrange66.py), [pooled profiles](prefixrange66.py) and [closed cells](replayprefixrange66.py). Controls: [terminal](checkrange66.py), [sectors](checksectorsrange66.py), [exterior algebra](checkprimitiverange66.py) and [mixed phases](checkmixedrange66.py).

Keep earlier programs for imports and leave the data compressed. Use Python 3.10+ with assertions enabled. gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifyrange66.py
python3 -B replayrange66.py
python3 -B checkrange66.py
python3 -B checksectorsrange66.py
python3 -B checkprimitiverange66.py
python3 -B checkmixedrange66.py
python3 -B checktrace66.py
~~~

## Earlier result: all even splits of 32 fermions from 80 orbitals

[Proof](middle80.pdf) · [source](middle80.md) · [43 terminal records](middle80.jsonl.gz) · [four sector trees](sectors80.jsonl.gz) · [direct verification](verifymiddle80.py) · [independent replay](replaymiddle80.py)

The new case is 16/16 in 80 orbitals. At trace 601080390 the exact maximum is 21036600/11951, with equality precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. At that stage the remaining cases were 16/16 in even dimensions 56–78. The general conjecture remains open.

The new signed comparison uses a self-adjoint operator on the second primitive level. It gives an overlap cap of 231/1079 for a hypothetical nonpaired maximizer. The two spectral checks treat the singular endpoint by leading minors and separately by a change of scale. See the [two-column test](sine80.py) and [replay](replaysine80.py), [mixed test](mixed80.py), [coefficients](phasecoeff80.py) and [independent calculation](replaymixed80.py), [sector trees](sectors80.py) and [positive-vector check](replaysectors80.py), [pooled profiles](prefix80.py) and [closed-cell profiles](replayprefix80.py). Controls: [terminal](checkmiddle80.py), [sectors](checksectors80.py), [direct exterior algebra](checkprimitive80.py) and [mixed phases and products](checkmixed80.py).

Keep the earlier programs for imports and leave the data compressed. Use Python 3.10+ with assertions enabled. gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifymiddle80.py
python3 -B replaymiddle80.py
python3 -B checkmiddle80.py
python3 -B checksectors80.py
python3 -B checkprimitive80.py
python3 -B checkmixed80.py
~~~

## Earlier result: all even splits of 32 fermions from 82 orbitals

[Proof](middle82.pdf) · [source](middle82.md) · [39 terminal records](middle82.jsonl.gz) · [four sector trees](sectors82.jsonl.gz) · [direct verification](verifymiddle82.py) · [independent replay](replaymiddle82.py)

The new case is 16/16 in 82 orbitals. At trace 601080390 the exact maximum is 916354296/489991, with equality precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. At that stage the remaining cases were 16/16 in even dimensions 56–80. The general conjecture remains open.

The proof combines two opposite phases at different frequencies. The active estimates keep the relative phase in the four-particle sector by a disk derivative inequality and opposite shifts of two contributions. See the [two-column test](sine82.py) and [replay](replaysine82.py), [mixed test](mixed82.py), [coefficients](phasecoeff82.py) and [independent calculation](replaymixed82.py), [sector trees](sectors82.py) and [positive-vector check](replaysectors82.py), [pooled profiles](prefix82.py) and [closed-cell profiles](replayprefix82.py). Controls: [terminal](checkmiddle82.py), [sectors](checksectors82.py), [direct exterior algebra](checkprimitive82.py) and [mixed phases and products](checkmixed82.py).

Keep the earlier programs for imports and leave the data compressed. Use Python 3.10+ with assertions enabled. gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifymiddle82.py
python3 -B replaymiddle82.py
python3 -B checkmiddle82.py
python3 -B checksectors82.py
python3 -B checkprimitive82.py
python3 -B checkmixed82.py
~~~

## Earlier result: all even splits of 32 fermions from 84 orbitals

[Proof](middle84.pdf) · [source](middle84.md) · [56 terminal records](middle84.jsonl.gz) · [five sector trees](sectors84.jsonl.gz) · [direct verification](verifymiddle84.py) · [independent replay](replaymiddle84.py)

The additional case is the 16/16 split in 84 orbitals. At trace 601080390 the sharp eigenvalue bound is 399436488/201761, with equality precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. At that point the remaining cases were 16/16 in even dimensions 56–82. The general conjecture is open.

The argument tests a tangent at a frame maximizing the paired coefficient of the last input, bounds the square of a projected outside two-form and shares the occupation budget across two groups of orbitals. Compare [the tangent calculation](sine84.py) and [its replay](replaysine84.py), [grouped sector estimates](sectors84.py) and [positive-vector verification](replaysectors84.py), [pooled profiles](prefix84.py) and [closed-cell profiles](replayprefix84.py). The independent controls cover [terminal comparisons](checkmiddle84.py), [sector records](checksectors84.py) and [direct determinant calculations](checkprimitive84.py).

Keep previous programs for imports and leave the data compressed. Use Python 3.10+ with assertions enabled. gmpy2 is optional but recommended for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifymiddle84.py
python3 -B replaymiddle84.py
python3 -B checkmiddle84.py
python3 -B checksectors84.py
python3 -B checkprimitive84.py
~~~

## Earlier result: all even splits of 32 fermions from 86 orbitals

[Proof](active86.pdf) · [source](active86.md) · [46 terminal records](active86.jsonl.gz) · [5 sector trees](sectors86.jsonl.gz) · [direct verification](verifyactive86.py) · [independent replay](replayactive86.py)

The new case is the 16/16 split in 86 orbitals. The sharp value is 2588940200/1239389 at trace 601080390, with equality precisely for normalized sixteenth pairing powers up to phase and orbital unitaries. At that point the remaining cases were 16/16 in even dimensions 56–84. The general problem is open.

The argument tests the norming equations on active paired subspaces and retains an orbital matrix in the simultaneous particle and hole comparison. The proof scripts use [marked moments](sine86.py) and [Newton expansion](replaysine86.py), [sector inequalities](sectors86.py) and [direct raising](replaysectors86.py), [pooled slopes](prefix86.py) and [closed-cell secants](replayprefix86.py). There are separate [terminal](checkactive86.py), [sector](checksectors86.py) and [orbital](checkorbit86.py) controls.

Leave both data files compressed and keep previous programs for imports. Use Python 3.10+ with assertions enabled. gmpy2 is optional for speed; the supplemental numerical orbital test uses NumPy. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifyactive86.py
python3 -B replayactive86.py
python3 -B checkactive86.py
python3 -B checksectors86.py
python3 -B checkorbit86.py
~~~

## Earlier result: all even splits of 32 fermions from 88 orbitals

[Proof](tilted88.pdf) · [source](tilted88.md) · [41 integer records](tilted88.jsonl.gz) · [252 supporting planes](planes88.jsonl.gz) · [direct verification](verifytilted88.py) · [transfer replay](replaytilted88.py) · [controls](checktilted88.py)

The new case is 16/16 in 88 orbitals. The sharp value is 2723430600/1239389 with trace 601080390; equality characterizes normalized sixteenth pairing powers up to phase and change of orbital basis. At that point the remaining cases were 16/16 in even dimensions 56–86. The general conjecture remains open.

The proof conditions on the occupation of the first 38 canonical pairs to control both the leading eigenvalue and a shift in the trace comparison. It uses [marked moments](sine88.py) and a [Newton expansion](replaysine88.py) for the phase bound, and [divided powers and vertex enumeration](prefix88.py) and [reciprocal coordinates and clipping](replayprefix88.py) for the simultaneous partial sums.

Keep the earlier scripts here for imports and leave both data files compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifytilted88.py
python3 -B replaytilted88.py
python3 -B checktilted88.py
~~~

## Earlier result: every unequal even split of 32 fermions

[Proof](joint68.pdf) · [source](joint68.md) · [27 integer records](joint68.jsonl.gz) · [168 supporting planes](planes68.jsonl.gz) · [direct verification](verifyjoint68.py) · [transfer replay](replayjoint68.py) · [controls](checkjoint68.py)

The 14/18 split in 66 and 68 orbitals completes the unequal even splits of 32 particles in every admissible even dimension. The two sharp values are 2499640/2697 and 15622750/15283 in the binomial trace convention. At that point the remaining cases were 16/16 in even dimensions 56–88. The general conjecture remains open.

The proof keeps the mean and fluctuation of the one-body terms in the joint particle and hole inequality. The two [marked](slice68.py) and [Newton](replayslice68.py) calculations check the overlap estimates. The partial sums use [divided powers and vertex enumeration](prefix68.py) and [reciprocal coordinates and clipping](replayprefix68.py).

Keep the earlier scripts here for imports and leave both data files compressed. Use Python 3.10+ with assertions enabled. gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifyjoint68.py
python3 -B replayjoint68.py
python3 -B checkjoint68.py
~~~

## Earlier result: the 14/18 split at half filling (64 orbitals)

[Proof](dual64.pdf) · [source](dual64.md) · [seven certificates](dual64.jsonl.gz) · [direct verification](verifydual64.py) · [transfer replay](replaydual64.py) · [controls](checkdual64.py) · [complex identities](checkjoint64.py)

The sharp value at 64 orbitals is 4494545/5394 for the binomial trace, including the characterization of equality. At that point the 14/18 split was covered in even dimensions 34–64 and from 70 onward. The remaining gaps at 32 particles were 14/18 at 66 and 68 and 16/16 in even dimensions 56–88. The general conjecture remains open.

A joint bound on two-body eigenvalues uses orbital contractions on both the state and its Hodge dual. We apply it with two weights to bound the second eigenvalue in terms of the first. The half-filled slice also has a sign symmetry used in the [marked moments](phase64.py) and [Newton calculation](replayphase64.py).

Keep the earlier scripts here for imports and leave the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifydual64.py
python3 -B replaydual64.py
python3 -B checkdual64.py
~~~

## Earlier result: the 14/18 split at 70 orbitals

[Proof](harmonic70.pdf) · [source](harmonic70.md) · [315 supporting planes](planes70.jsonl.gz) · [109 terminal records](harmonic70.jsonl.gz) · [raw verification](verifyharmonic70.py) · [transfer replay](replayharmonic70.py) · [controls](checkharmonic70.py)

The sharp bound at this split, with all equality cases, then held in even dimensions 34–62 and from 70 onward. The remaining gaps at that step were 14/18 at 64, 66 and 68 orbitals and 16/16 at even dimensions 56–88. The general conjecture remains open.

The proof uses opposite phases and a second harmonic on four outside orbitals. Joint bounds on three partial sums control the loss from a one-body shift. A cutoff depending on the square trace narrows the last spectral comparison. See the two [phase](harmonicphase70.py) [calculations](replayharmonicphase70.py) and the partial-sum checks by [vertex enumeration](prefix70.py) and [half-space clipping](replayprefix70.py).

Keep the earlier scripts here for imports and leave the two data files compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for speed. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifyharmonic70.py
python3 -B replayharmonic70.py
python3 -B checkharmonic70.py
~~~

## Earlier result: the 14/18 split at 72 orbitals

[Proof](tilt72.pdf) · [source](tilt72.md) · [16 certificates](tilt72.jsonl.gz) · [raw traces](verifytilt72.py) · [transfer replay](replaytilt72.py) · [controls](checktilt72.py) · [marked expansion](tiltpoly72.py) · [Newton expansion](replaytiltpoly72.py)

The sharp bound at this split, with all equality cases, then held in even dimensions 34–62 and from 72 onward. At that step the gaps at 32 particles were 14/18 in 64–70 and 16/16 in 56–88 (even). The general conjecture remains open.

The proof controls real and imaginary first levels together by testing one paired phase. A derivative bound on a cubic in six outside orbitals strengthens the restriction on a leading mode. The two calculations use different moment expansions, interval subdivisions, coordinates and elimination orders.

Keep earlier programs in this directory and the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for the replay. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifytilt72.py
python3 -B replaytilt72.py
python3 -B checktilt72.py
~~~

## Earlier result: the 14/18 split at 60 and 62 orbitals

[Proof](nine62.pdf) · [source](nine62.md) · [14 certificates](nine62.jsonl.gz) · [raw traces](verifynine62.py) · [transfer replay](replaynine62.py) · [controls](checknine62.py) · [marked expansion](nearphase62.py) · [Newton expansion](replaynearphase62.py)

The sharp bound at this split, with all equality cases, then held in even dimensions 34–62 and from 74 onward. At that step the gaps at 32 particles were 14/18 in 64–72 and 16/16 in 56–88 (even). The general conjecture remains open.

The two new dimensions use a common degree-nine polynomial on the range of the subset sums. Different costs on the same projection levels give two uniform leading-mode bounds. Across both calculations only three nonzero prices on the outside projections are needed.

Keep earlier programs in this directory and the data compressed. Use Python 3.10+ with assertions enabled; gmpy2 is optional for the replay. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifynine62.py
python3 -B replaynine62.py
python3 -B checknine62.py
~~~

## Earlier result: the 14/18 split from 74 orbitals

[Six-orbital phase inequality and proof](six74.pdf) · [source](six74.md) · [11 certificates](six74.jsonl.gz) · [raw verification](verifysix74.py) · [transfer replay](replaysix74.py) · [comparison controls](checksix74.py) · [phase controls](checkouter74.py)

This adds the 14/18 split at 74 orbitals including equality for unrestricted complex competitors. The covered even dimensions at this split are now 34–58 and from 74 onward. At that step the remaining cases at 32 particles were 14/18 at 60–72 and 16/16 at 56–88 (even). The general conjecture is open.

The new inequality uses the sum and difference of two complementary forms in six orbitals. Bounding the first two canonical coefficients of each gives a joint estimate without assuming a common canonical frame. It replaces the nested matrices in the preceding argument at this dimension.

Keep all preceding scripts here for imports, with the data compressed. Python 3.10+ with assertions; gmpy2 is optional and only the last test needs NumPy. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifysix74.py
python3 -B replaysix74.py
python3 -B checksix74.py
python3 -B checkouter74.py
~~~

## Earlier result: sharp bound for a single pair mode; 14/18 in four more dimensions

[Proof](sharp14.pdf) · [source](sharp14.md) · [30 certificates](sharp14.jsonl.gz) · [raw traces](verifysharp14.py) · [transfer replay](replaysharp14.py) · [controls](checksharp14.py) · [exact mode tests](checkpairmode.py) · [mixed examples](checkmixedmode.py)

For a normalized two-body eigenmode at eigenvalue y > 1, the largest squared canonical coefficient times (y − 1) is at most (q − 1)/(4q), with q = m − ceil(P/2) + 1 for P particles in 2m orbitals, 4 ≤ P ≤ 2m − 2. This holds for pure and mixed states. For each fixed q both parities have equality examples. The proof of this bound is analytic.

At 32 particles this adds the sharp 14/18 split in **56, 58, 76 and 78 orbitals**, including all equality cases, with unrestricted complex competitors. The covered even dimensions for 14/18 are now 34–58 and 76 onward. At that step the unresolved cases at 32 particles were 14/18 in 60–74 and 16/16 in 56–88 (even dimensions). The general conjecture remains open.

The [single](shortprices.json) and [nested](shortnest.json) prices enter the [partial-sum bounds](profile14.py) and their [independent replay](replayprofile14.py). Compare the [explicit nested matrices](shortnest.py) with the direct lowering in the replay; see also the [overlap](sign14.py) and [spectral](excess14.py) checks and the [second overlap](replaysign14.py) and [spectral](replayexcess14.py) computations.

Keep the earlier programs here for imports and leave the data compressed. Python 3.10+ with assertions enabled; gmpy2 is optional. Only the last diagnostic needs NumPy. See [outputs](checks.txt) and [work log](log.md).

~~~sh
python3 -B verifysharp14.py
python3 -B replaysharp14.py
python3 -B checksharp14.py
python3 -B checkpairmode.py
python3 -B checkmixedmode.py
~~~

## Earlier result: every even cut from 90 orbitals at 32 particles

[Proof](joint90.pdf) · [source](joint90.md) · [27 certificates](joint90.jsonl.gz) · [raw traces](verifyjoint90.py) · [transfer replay](replayjoint90.py) · [controls](checkjoint90.py) · [exterior examples](checkjointforms32.py)

The new case is the 16/16 split in 90 orbitals for unrestricted complex states, including equality. With the earlier results, all even cuts at 32 particles are covered in even dimensions 34–54 and from 90 onward. Smaller cuts through 12 are covered in every allowed even dimension; 14/18 is also covered from 80 onward. At that step the gaps were 14/18 at 56–78 and 16/16 at 56–88 (even dimensions). The general conjecture remains open.

The [diagonal prices](jactivity.json) and [joint prices](jointprices.json) control partial sums of the same pair mode. Compare [knot interpolation](jointprofile32.py) with [two-dimensional subdivision](replayjointprofile32.py), and the [covariance and shift checks](jointexcess32.py) with their [independent replay](replayjointexcess32.py).

Keep the earlier programs in this directory and the certificates compressed. Use Python 3.10+ with assertions enabled. The transfer comparison optionally uses gmpy2.

~~~sh
python3 -B verifyjoint90.py
python3 -B replayjoint90.py
python3 -B checkjoint90.py
python3 -B checkjointforms32.py
~~~

## Earlier result: the 14/18 split from 80 orbitals

[Proof](covar32.pdf) · [source](covar32.md) · [seven certificates](covar32.jsonl.gz) · [raw traces](verifycovar32.py) · [transfer replay](replaycovar32.py) · [controls](checkcovar32.py) · [complex covariance examples](checkcovarforms32.py)

The new case is **80 orbitals**, including all equality cases for unrestricted complex states. The first removal step retains a variance, which also controls the covariance with a one-body observable. The two exact checks use [intervals in its square root](covarbound32.py) and [intervals in the variance](replaycovarbound32.py). The certificates use the previous unequal-cut rows, with the spectral cutoff now recorded in hundredths.

At that step the gaps at 32 particles were 14/18 at 56–78 and 16/16 at 56–90 (even dimensions). This is a partial result on the general question. Keep all earlier files alongside the new ones. Python 3.10+, assertions enabled; gmpy2 optional for the transfer replay, NumPy for the last diagnostic only.

~~~sh
python3 -B verifycovar32.py
python3 -B replaycovar32.py
python3 -B checkcovar32.py
python3 -B checkcovarforms32.py
~~~

## Earlier result: all dimensions at 10/22 and 12/20; 14/18 from 82 orbitals

[Proof](unequal32.pdf) · [source](unequal32.md) · [52 certificates](unequal32.jsonl.gz) · [raw traces](verifyunequal32.py) · [transfer replay](replayunequal32.py) · [controls](checkunequal32.py)

For arbitrary complex states of 32 fermions, the sharp Yang maximum and all equality cases now hold in **every permitted even dimension** if the smaller cut has 2, 4, 6, 8, 10 or 12 particles. They also hold at 14/18 in even dimensions 34–54 and from 82 onward, and at 16/16 in even dimensions 34–54 and from 92 onward. At that step the remaining gaps were 14/18 at 56–80 and 16/16 at 56–90 (even dimensions). This is a partial result on the general conjecture.

The two short slots have [different prices](shortsign32.py), also verified by [closed intervals](replayshortsign32.py). The 20 additional profile estimates use [line intersections](shortbound32.py) and [two-component mixtures](replayshortbound32.py). For 14/18 we compare [marked moments](shortpower32.py) and [Newton expansion](replayshortpower32.py) with [direct projections](checkshortpower32.py) on five slices. The [order check](checkshortorder32.py) verifies that the retained comparisons only use earlier bounds or exchange the two short positions.

Use Python 3.10+ with assertions enabled, keeping all earlier scripts and the data compressed. The transfer calculation can optionally use gmpy2.

~~~sh
python3 -B verifyunequal32.py
python3 -B replayunequal32.py
python3 -B checkunequal32.py
python3 -B checkshortpower32.py
python3 -B checkshortorder32.py
~~~

## Earlier unequal-cut thresholds of 66 and 84 orbitals

[Proof](asym32.pdf) · [source](asym32.md) · [data](asym32.jsonl.gz) · [integer verification](verifyasym32.py) · [independent replay](replayasym32.py) · [controls](checkasym32.py)

For arbitrary complex 32-fermion states, the sharp maximum and all equality cases hold for the **10/22 split in even dimensions 34–54 and from 66 onward**, and for the **12/20 split in even dimensions 34–54 and from 84 onward**. The additional 17 cases use only moves to smaller cuts or smaller particle numbers. Neither 14/18 nor 16/16 is needed. These additional cases do not change the all-cut threshold.

Run in this directory with assertions enabled in Python 3.10+ and the data compressed. The transfer replay optionally uses gmpy2.

~~~sh
python3 -B verifyasym32.py
python3 -B replayasym32.py
python3 -B checkasym32.py
~~~

## 32 fermions from 92 orbitals onward

[Proof](kernel32.pdf) · [source](kernel32.md) · [data](kernel32.jsonl.gz) · [integer verification](verifykernel32.py) · [independent replay](replaykernel32.py) · [controls](checkkernel32.py)

The sharp bound holds at every even cut in **every even dimension from 92 onward**, and from 34 to 54 even, with all equality cases. At 32 particles, half-dimensions $28\le m\le45$ remain for the all-cut assertion. This is a partial result on the general question.

At 92 orbitals a degree-11 polynomial in a subset sum gives a weighted estimate on primitive levels. Both the [power-sum proof](powerkernel32.py) and the [Newton recursion](replaypowerkernel32.py) check 135,751 signed indices. The [projection controls](checkpowerkernel32.py) compare these expansions against direct grouped counts. The overlaps use [cubic signs](kernelsign32.py) and [interval checks](replaykernelsign32.py). The [12 weighted rows](price46.json) work at both 14/18 and 16/16. The [first calculation](kernelbound32.py) and [independent calculation](replaykernelbound32.py) verify 994 auxiliary blocks and 1,332 mode counts. The final 16 certificates have 3,623 positive definite blocks and 1,832 zero coordinates in both systems. [Additional controls](checkkernelwords32.py) include mixed terms and phase omissions.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifykernel32.py
python3 -B replaykernel32.py
python3 -B checkkernel32.py
python3 -B checkkernelwords32.py
python3 -B checkpowerkernel32.py
~~~

## Earlier threshold of 94 orbitals

[Proof](curve32.pdf) · [source](curve32.md) · [data](curve32.jsonl.gz) · [integer verification](verifycurve32.py) · [independent replay](replaycurve32.py) · [controls](checkcurve32.py)

The sharp bound holds at every even cut in **every even dimension from 94 onward**, and from 34 to 54 even, with all equality cases. The new proof above extends this range.

At 94 orbitals the second derivative in a frame maximizing the last overlap gives a sharper constraint on the first primitive component. Opposite phases in any frame give a second constraint. See the [polynomial checks](curvesign32.py) and [independent checks](replaycurvesign32.py). The [10 phase rows](price47.json) work for both the 14/18 and 16/16 cuts. The [first calculation](curvebound32.py) and [independent calculation](replaycurvebound32.py) verify 932 auxiliary blocks and 1,100 mode counts. Both exact replays give 3,163 positive definite blocks and 1,600 zero coordinates in the final 14 certificates. The [additional controls](checkcurvewords32.py) include removal of the nonconstant phases.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifycurve32.py
python3 -B replaycurve32.py
python3 -B checkcurve32.py
python3 -B checkcurvewords32.py
~~~

## Earlier threshold of 96 orbitals

[Proof](phase32.pdf) · [source](phase32.md) · [data](phase32.jsonl.gz) · [integer verification](verifyphase32.py) · [independent replay](replayphase32.py) · [controls](checkphase32.py)

The sharp bound holds at every even cut in **every even dimension from 96 onward**, and from 34 to 54 even, with all equality cases. The new proof above extends this range.

This extends [the two-weight argument](blend32.pdf) to 96 orbitals. Apply a common phase to the outside pairs and center the cubic trace test at a one-body matrix. A recursion on 31 and 32 particles checks 1,247 mode counts. Both [the first calculation](phasebound32.py) and [the independent calculation](replayphasebound32.py) use the [15 rows of phase prices](price48.json) and verify 1,353 auxiliary matrices. The final 15 certificates have 3,393 positive definite blocks and 1,716 zero coordinates. The [additional controls](checkphasewords32.py) include odd and even particle counts.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifyphase32.py
python3 -B replayphase32.py
python3 -B checkphase32.py
python3 -B checkphasewords32.py
~~~

## Earlier threshold of 98 orbitals

[Proof](blend32.pdf) · [source](blend32.md) · [data](blend32.jsonl.gz) · [integer verification](verifyblend32.py) · [independent replay](replayblend32.py) · [controls](checkblend32.py)

The sharp bound holds at every even cut in **every even dimension from 98 onward**, and from 34 to 54 even, with all equality cases. The new proof above extends this range.

This extends [the projection argument](outer32.pdf) to 98 orbitals. A two-form with two distinct weights bounds each partial sum by a function of the total. For the [19 weights and prices](price49.json), [the first calculation](blendbound32.py) verifies all line crossings, even those between different indices. The [second calculation](replayblendbound32.py) uses a Gram construction and closed intervals. The two methods both verify 1,602 auxiliary matrices, and the final 15 certificates have 3,386 positive definite blocks and 1,718 zero coordinates.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifyblend32.py
python3 -B replayblend32.py
python3 -B checkblend32.py
~~~

## Earlier threshold of 100 orbitals

[Proof](outer32.pdf) · [source](outer32.md) · [data](outer32.jsonl.gz) · [integer verification](verifyouter32.py) · [independent replay](replayouter32.py) · [controls](checkouter32.py)

The sharp bound holds at every even cut in **every even dimension from 100 onward**, and from 34 to 54 even, with all equality cases. The new proof above extends this range.

This extends [the partial-sum argument](major32.pdf) to 100 orbitals. A two-form outside the active pairs can be put in paired coordinates while keeping the active basis fixed. Sign averaging improves the resulting bound. The [full enumeration](outerbound32.py) and [independent calculation](replayouterbound32.py) verify the needed bounds for the six purity cases. Two matrix calculations give 2,245 positive definite blocks and 1,140 zero coordinates.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifyouter32.py
python3 -B replayouter32.py
python3 -B checkouter32.py
~~~

## Earlier threshold of 102 orbitals

[Proof](major32.pdf) · [source](major32.md) · [data](major32.jsonl.gz) · [integer verification](verifymajor32.py) · [independent replay](replaymajor32.py) · [controls](checkmajor32.py)

The sharp bound holds at every even cut in **every even dimension from 102 onward**, and from 34 to 54 even, with all equality cases. The new proof above extends this range.

This proof adds 102 orbitals. It uses the [paired overlap estimate](frame32.pdf) and two bounds on sums of the leading coefficients of an eigenvector. The middle cut splits into four intervals of one-body purity. The [tangent calculation](majorbound32.py) and [concavity check](replaymajorbound32.py) use different methods of producing an upper profile. The matrix checks give 1,787 positive definite blocks and 908 zero coordinates.

Keep the earlier scripts for imports and the data compressed. Run with assertions enabled in Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifymajor32.py
python3 -B replaymajor32.py
python3 -B checkmajor32.py
~~~

## Earlier threshold of 104 orbitals

[Proof](frame32.pdf) · [source](frame32.md) · [data](frame32.jsonl.gz) · [integer verification](verifyframe32.py) · [independent replay](replayframe32.py) · [controls](checkframe32.py) · [symbolic identities](symbolicframe32.py)

For 32 fermions we prove all even cuts in **every even dimension from 104 onward** and also 34 through 54, with all equality cases. The new contribution adds 104 and 106 to the [previous result](same32.pdf). The new proof above extends this range.

For a nonpaired maximizing triple with two identical inputs and half-degrees $k,k,m-2k$, $k\ge2$ and $m\ge6k$, maximizing the two paired overlaps in separate bases gives upper bounds $1-2k/m$ and $1-4k/m$. At 104 orbitals we also use the orbital residual estimates in two spectral intervals. Two exact checks verify 12 records containing 2,656 positive definite blocks and 1,352 vanishing coordinates.

Use Python 3.10+ with assertions enabled, the earlier files in this directory, and SymPy for the final check. Keep the data compressed.

~~~sh
python3 -B verifyframe32.py
python3 -B replayframe32.py
python3 -B checkframe32.py
python3 -B symbolicframe32.py
~~~

## Earlier threshold of 108 orbitals

[Proof](same32.pdf) · [source](same32.md) · [data](same32.jsonl.gz) · [integer verification](verifysame32.py) · [transfer replay](replaysame32.py) · [controls](checksame32.py)

At 32 particles we prove every even cut in **every even dimension from 108 onward** and also 34 through 54, with equality only for pairing powers up to phase and unitary change of orbitals. This adds 108 and 110 to the [previous range](orbital32.pdf). The proof above extends this range.

At the middle cut use polarization to keep the original state fixed while taking equal inputs. The additional equality is the vanishing of a sum of odd transfer weights. Two coordinate systems check ten integer certificates with 2,200 positive definite blocks and 1,120 zero coordinates.

Run with assertions enabled in this directory, with the earlier verifier files and the data compressed. Python 3.10+; gmpy2 is optional.

~~~sh
python3 -B verifysame32.py
python3 -B replaysame32.py
python3 -B checksame32.py
~~~

## Earlier threshold of 112 orbitals

[Proof](orbital32.pdf) · [source](orbital32.md) · [data](orbital32.json.gz) · [integer verification](verifyorbital32.py) · [independent replay](replayorbital32.py) · [controls](checkorbital32.py) · [complex recurrence and boundary tests](checkorbitalforms32.py)

At **32 fermions** the sharp Yang bound and its equality classification now hold for every even cut in **all even dimensions from 112 onward**, and also 34 through 54. The new proof covers $70\le m\le100$, adding even dimensions 140 through 198. It joins [the finite range](thirtytwo.pdf) to [the previous threshold](reserve32.pdf). The proof above extends this range.

Orbital removals give a projected recursion for arbitrary complex forms. The overlap bound for a nonpaired maximizer restricts the sum of canonical weights. This provides a second lower bound on occupation at each step, reducing the error. Two exact calculations of [the spectral bounds](orbitalbound32.py) use [different tests for the occupations](replayorbitalbound32.py). The two matrix replays verify 341 certificates with 42,935 positive definite blocks and 34,689 zero coordinates.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifyorbital32.py
python3 -B replayorbital32.py
python3 -B checkorbital32.py
python3 -B checkorbitalforms32.py
~~~

## Earlier threshold of 200 orbitals

[Proof](reserve32.pdf) · [source](reserve32.md) · [data](reserve32.json.gz) · [integer verification](verifyreserve32.py) · [independent replay](replayreserve32.py) · [controls](checkreserve32.py) · [complex recurrence and boundary tests](checkreserveforms32.py)

For 32 fermions the sharp bound holds at every even cut in **every even dimension from 200 on**, for arbitrary complex unit states. The only maximizers are normalized pairing powers up to orbital unitaries and phase. This adds 30 even dimensions. The proof covers $100\le m\le130$, meeting [the previous interval](chord32.pdf) at the right endpoint. The new proof above extends this range.

We project off the output of the top pair mode after each removal. Combining the resulting recursion with a two-mode estimate on the part with single occupations yields the spectral gaps needed in the 16/16 cut. The [first check](reservebound32.py) tests 23,808 determinant bounds, the [independent calculation](replayreservebound32.py) uses 1,714,176 parameter boxes. Both verify 403 certificates with 51,119 positive definite blocks and 41,137 zero coordinates.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifyreserve32.py
python3 -B replayreserve32.py
python3 -B checkreserve32.py
python3 -B checkreserveforms32.py
~~~

## Earlier threshold of 260 orbitals

[Proof](chord32.pdf) · [source](chord32.md) · [data through B](chord32a.json.gz) · [data C–G](chord32b.json.gz) · [integer verification](verifychord32.py) · [independent replay](replaychord32.py) · [controls](checkchord32.py) · [complex and endpoint tests](checkchordforms32.py)

We prove every even cut at 32 particles in **every even dimension from 260 onward**, for arbitrary complex unit states. Equality characterizes the normalized pairing powers up to phase and orbital unitaries. This adds 65 even dimensions. The new proof covers $130\le m\le195$, overlapping [the preceding result](mode32.pdf). The new proof above extends this range.

We use a gap in the two-body spectrum to add a two-by-two matrix inequality on six of seven intervals at the middle cut. The [first norm test](chordbound32.py) uses 52,800 intervals. An [independent calculation](replaychordbound32.py) with a weaker occupation estimate uses 84,480. Both exact replays verify the 726 integer records, including 91,410 positive definite blocks and 73,854 zero coordinates.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifychord32.py
python3 -B replaychord32.py
python3 -B checkchord32.py
python3 -B checkchordforms32.py
~~~

## Earlier threshold of 390 orbitals

[Proof](mode32.pdf) · [source](mode32.md) · [data](mode32.json.gz) · [integer check](verifymode32.py) · [independent replay](replaymode32.py) · [controls](checkmode32.py) · [boundary and exterior checks](checkmodeforms32.py)

All even cuts of 32 fermions satisfy the sharp bound in **every even dimension from 390 on**, with equality precisely on the normalized pairing powers up to orbital unitaries and phase. This adds 25 even dimensions. We check $195\le m\le220$, overlapping [the preceding result](point32.pdf) at the right endpoint. The new proof above extends this range.

On this interval, whenever the top two-body eigenvalue is within $31/1000$ of the Yang bound, the **second** is below $8/5$. The estimate uses a canonical pair basis for the first mode and bounds the four blocks of the removal map on its orthogonal complement. [Uniform constants](secondmode32.py) and a [separate dyadic calculation](replaysecondmode32.py) verify the norm bound. The 156 certificates have 18,824 positive definite blocks and 15,574 zero coordinates, checked in raw traces and transfer weights.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifymode32.py
python3 -B replaymode32.py
python3 -B checkmode32.py
python3 -B checkmodeforms32.py
~~~

## Earlier threshold of 440 orbitals

[Proof](point32.pdf) · [source](point32.md) · [data 4–6](point32a.json.gz) · [data 7 and 8](point32b.json.gz) · [integer check](verifypoint32.py) · [independent replay](replaypoint32.py) · [controls](checkpoints32.py) · [boundary states](checkpointstates32.py)

For 32 fermions the sharp bound holds at every even cut in **every even dimension from 440 on**. The only maximizers are the normalized pairing powers up to orbital unitaries and phase. The proof covers arbitrary complex unit states. We add 130 even dimensions, checking $220\le m\le350$ with the upper endpoint in common with [the preceding proof](split32.pdf). The new proof above extends this range.

Only the middle cut needs a split, at centered one-body purity 1/25. The [conditional estimate](pointmoment32.py) and [independent calculation](replaypointmoment32.py) give the excess bound at cutoff two for the low case, including the boundary. At this cut we also improve the caps on both short inputs and their complements. We give 786 separate integer certificates. The checks in raw traces and in transfer coordinates both cover all 94,844 positive definite blocks and 78,469 zero coordinates. No fitting or optimization is needed to verify them.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifypoint32.py
python3 -B replaypoint32.py
python3 -B checkpoints32.py
python3 -B checkpointstates32.py
~~~

## Earlier threshold of 700 orbitals

[Proof](split32.pdf) · [source](split32.md) · [data 4–6](split32a.json.gz) · [data 7 and 8](split32b.json.gz) · [symbolic check](verifysplit32.py) · [independent replay](replaysplit32.py) · [controls](checksplit32.py) · [boundary states](checksplitstates.py)

For 32 fermions, every even cut satisfies the sharp Yang bound in **every even dimension from 700 on**, with the normalized pairing powers as the only maximizers up to phase and orbital unitaries. The result applies to arbitrary complex unit states. The new proof covers $350\le m\le800$, overlapping [the preceding result](bridge32.pdf) at the right endpoint. The new proof above extends this range.

For the central cut we separate the cases above and below a threshold of 1/100 in centered one-body purity, including the boundary in the low case. At low purity a [conditional excess estimate](splitmoment32.py) brings the spectral cutoff down to 8/5. A [second calculation](replaysplitmoment32.py) uses centered projections and products of earlier bounds. The six systems use 1,586 polynomials. Both checks cover 182,497 coefficient matrices, with 599 identities checked symbolically and 270,149 coordinates checked independently in all 451 dimensions.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifysplit32.py
python3 -B replaysplit32.py
python3 -B checksplit32.py
python3 -B checksplitstates.py
~~~

## Earlier threshold of 1,600 orbitals

[Proof](bridge32.pdf) · [source](bridge32.md) · [data 4–6](bridge32a.json.gz) · [data 7–8](bridge32b.json.gz) · [polynomial check](verifybridge32.py) · [transfer replay](replaybridge32.py) · [controls](checkbridge32.py) · [sector tests](checkbridgebounds.py)

For 32 fermions the sharp Yang bound and all equality cases hold at every even cut in **every even dimension from 1,600 on**. The proof applies to complex unit states with no pairing assumption. It covers $800\le m\le1600$, overlapping the [preceding result](window32.pdf) at the right endpoint and adding 800 dimensions. The new proof above extends this range.

The [moment calculation](bridgemoment32.py) retains finite norm bounds for single removals and subtracts the leading contribution from the initial mass budget, lowering the purity correction to 265. The [independent calculation](replaybridgemoment32.py) tests a quadratic at its minimum over each interval. The polynomial argument checks 495 symbolic identities in the raw traces and 149,195 coefficient matrices for positive definiteness. It also reconstructs 200,475 transfer coordinates at 405 points per cut.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifybridge32.py
python3 -B replaybridge32.py
python3 -B checkbridge32.py
python3 -B checkbridgebounds.py
~~~

## Earlier threshold of 3,200 orbitals

[Proof](window32.pdf) · [source](window32.md) · [data 4–6](window32a.json.gz) · [data 7–8](window32b.json.gz) · [polynomial check](verifywindow32.py) · [transfer replay](replaywindow32.py) · [controls](checkwindow32.py) · [finite step test](checkfinite32.py)

For 32 fermions the sharp Yang bound and all equality cases hold at every even cut in **every even dimension from 3,200 on**. The proof applies to complex unit states with no pairing assumption. It covers $1600\le m\le3600$, overlapping the [preceding result](front32.pdf) at the right endpoint and adding 2,000 dimensions. The latest proof above extends this range.

The [weighted moment calculation](windowmoment32.py) retains the finite pair count on degrees 31 and 32 and centers the one-body matrix in the first step. The [second calculation](replaywindowmoment32.py) uses Young's inequality on a different subdivision. The polynomial calculation checks 495 identities symbolically, 149,590 coefficient matrices and an additional 200,475 coordinates in transfer variables. Both the finite proof and the independent check apply at the earlier failed sample $m=2262$.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifywindow32.py
python3 -B replaywindow32.py
python3 -B checkwindow32.py
python3 -B checkfinite32.py
~~~

## Earlier threshold of 7,200 orbitals

[Proof](front32.pdf) · [source](front32.md) · [data](front32.json.gz) · [polynomial check](verifyfront32.py) · [transfer replay](replayfront32.py) · [controls](checkfront32.py) · [occupation check](checkmodes32.py)

For 32 fermions in **every even dimension from 7,200 on**, the sharp Yang bound holds for all complex unit states at every even cut. Equality holds precisely for the normalized pairing powers up to a phase and a unitary change of orbitals. The new range adds 36,400 half-dimensions $3600\le m<40000$ to [the previous proof](thirtytwo.pdf). The latest proof above extends this range.

The [moment calculation](frontmoment32.py) separates the leading eigenmode and uses an occupation bound on that specific mode. The [second calculation](replaymoment32.py) uses a finer purity grid. The polynomial argument checks 495 identities symbolically and 145,674 coefficient matrices for positive definiteness, with 220,275 additional transfer coordinates checked independently.

Run in this directory with assertions enabled, Python 3.10+, python-flint and preferably gmpy2. Keep the earlier files for imports and the data compressed.

~~~sh
python3 -B verifyfront32.py
python3 -B replayfront32.py
python3 -B checkfront32.py
python3 -B checkmodes32.py
~~~

## Previous 32-fermion proof

[Proof](thirtytwo.pdf) · [source](thirtytwo.md) · [finite data](cuts32.jsonl.gz) · [polynomial data](tail32.json.gz) · [weighted estimate](p16spec.py) · [independent estimate](repweight.py)

For $n=16$ the same sharp formula and all equality cases below hold at every even cut in **112 through 138 orbitals**, and for **at least 80000 orbitals** (even dimensions). The earlier result through 54 orbitals also applies. The upper range is extended above.

The new weighted removal estimate uses the old excess bound at 5 and gives a cubic inequality at 2.7 with a one-body purity correction. The unbounded interval uses 1,308 integer polynomials; signs are verified by translation, including mixed degrees via $m=t^2$. Both ranges compare the five cuts at fixed dimension and leave the ordinary self cap out of the middle cut.

Use Python 3.10 or later, assertions on, python-flint, and preferably gmpy2. Keep the imported programs beside the scripts. Run from the repository root with both data files compressed.

~~~sh
python3 -B verifycut32.py
python3 -B replaycut32.py
python3 -B checkcut32.py
python3 -B verifytail32.py
python3 -B replaytail32.py
python3 -B checktail32.py
python3 -B weightedcheck32.py
~~~

Expect 70 records with 7,840 cancellations in each finite calculation. In the unbounded case expect 495 symbolic cancellations, 130,857 coefficient matrices and an independent 220,275 transfer checks. See [checks.txt](checks.txt) and [log.md](log.md).

## Every even cut through 30 fermions in every allowed even dimension

[Last five dimensions](complete30.pdf) · [source](complete30.md) · [data](complete30.jsonl.gz) · [raw check](verifycomplete30.py) · [transfer check](replaycomplete30.py) · [controls](checkcomplete30.py)

For arbitrary pure states of $2n$ fermions in $2m$ orbitals, $1\le r<n<m$ and $n\le15$, the maximum largest eigenvalue of the $2r$-particle reduction at trace $\binom{2n}{2r}$ is exactly

$$
 \binom nr\binom{m-n+r}r\bigg/\binom mr .
$$

Equality holds precisely for normalized pairing powers up to phase and unitary change of orbitals. The general conjecture for unbounded particle number is open.

The new proof covers 30 fermions in 74, 76, 78, 80 and 82 orbitals. It gives a table of earlier results on page 1. For the other dimensions at 30 see [joint30](joint30.pdf) and its predecessors below. For fewer particles see [complete28](complete28.pdf) and the earlier parts of this index.

Use Python 3.10 or later with assertions enabled. Keep the earlier programs in this directory for imports and the proof data compressed. Optional gmpy2 speeds up the transfer calculation.

~~~sh
python3 -B verifycomplete30.py
python3 -B replaycomplete30.py
python3 -B checkcomplete30.py
~~~

The proof combines a weighted overlap estimate with complementary outside sectors and two comparisons between neighboring cuts. Both exact calculations give 3,600 cancellations and 12,492 sign checks across 33 records. The first tests endpoints of affine bounds; the second enumerates every active primitive degree. The controls include 762 rejected corruptions.

## Previous result: 72, 84 and 86 orbitals

[Proof](joint30.pdf) · [source](joint30.md) · [data](joint30.jsonl.gz) · [raw check](verifyjoint30.py) · [transfer check](replayjoint30.py) · [controls](checkjoint30.py)

The proof controls a leading pair direction using the mean occupation of the two orbitals at each position. The same centered diagonal then enters all partial sums. Two exact calculations give 3,832 cancellations and 13,339 sign tests. The controls include 2,052 occupation and pairing tests and 724 rejections.

## Previous result: 70, 88, 90, 92 and 94 orbitals

[Proof](prefix30.pdf) · [source](prefix30.md) · [data](prefix30.jsonl.gz) · [raw check](verifyprefix30.py) · [transfer check](replayprefix30.py) · [controls](checkprefix30.py)

The proof uses partial sums of ordered pair weights down to one pair, with an occupation bound on each of the omitted spaces. Two calculations give 3,710 cancellations and 12,883 sign checks. The first enumerates outside particle counts, and the second works from active particle counts and primitive degrees.

## Previous result: 66 and 68 orbitals

[Proof](purity30.pdf) · [source](purity30.md) · [data](purity30.jsonl.gz) · [raw check](verifypurity30.py) · [transfer check](replaypurity30.py) · [controls](checkpurity30.py)

The proof splits the 14/16 cut into closed intervals of the centered one-body purity. A lower endpoint supplies a trace inequality, and an upper endpoint bounds the expected number of particles in the omitted orbitals. Both exact checks give 1,308 cancellations and 4,550 sign checks. Of 192 rejected corruptions, 72 remove an interval or leave a gap.

## Previous result: 62 and 64 orbitals

[Proof](inner30.pdf) · [source](inner30.md) · [data](inner30.jsonl.gz) · [raw check](verifyinner30.py) · [transfer check](replayinner30.py) · [controls](checkinner30.py)

The 392 nontrivial leaves bound a joint overlap when the last input exceeds half the dimension. The first test compares high levels with level two using a positive three-by-three matrix. The independent replay tests each level directly. Both calculations give 648 cancellations and 2,260 sign checks. The controls include 106 rejected corruptions.

## Previous intervals for 30 fermions

[Proof](edges30.pdf) · [source](edges30.md) · [data](edges30.jsonl.gz) · [raw check](verifyedges30.py) · [transfer check](replayedges30.py) · [controls](checkedges30.py)

Let $1\le r<15<m$. For arbitrary complex unit states of 30 fermions in $2m$ orbitals, at trace $\binom{30}{2r}$ the maximum largest eigenvalue is exactly

$$
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr
$$

for every $m\le30$ or $m\ge48$. Equality requires a normalized pairing power up to phase and unitary change of orbitals. This part covers the seven half-dimensions 28, 29, 30, 48, 49, 50 and 51. For the first three the proof uses a bound on the mean two-particle spectrum at a nonpaired maximum. For the other dimensions in this statement use [thirty](thirty.pdf) and [tail30](tail30.pdf).

Keep the data compressed. Run in this directory with Python 3.10 or later, optionally with gmpy2.

~~~sh
python3 -B verifyedges30.py
python3 -B replayedges30.py
python3 -B checkedges30.py
~~~

The two coordinates give 20,298 multipliers, 9,304 sign checks and 2,675 cancellations. The first calculation checks 2,641 terminal boxes; the second uses 2,441. Controls include 256 rejections.

## Earlier result for 30 fermions from 104 orbitals onward

[Proof](tail30.pdf) · [source](tail30.md) · [integer polynomials](tail30.json.gz) · [symbolic verification](verifytail30.py) · [transfer replay](replaytail30.py) · [controls](checktail30.py)

For arbitrary complex unit states of 30 fermions in $2m$ orbitals and $1\le r<15$, the maximum top eigenvalue at trace $\binom{30}{2r}$ is

$$
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr
$$

for every $m\ge52$ and also $16\le m\le27$. Only normalized pairing powers attain it up to unitary change of orbitals and phase. Use [thirty](thirty.pdf) and [window30](window30.pdf) through $m=500$. The new proof works on $m\ge500$ with no upper cutoff. Instead of proving the four cuts in order, it chooses a largest ratio to pairing at each dimension. This allows comparisons in both directions between the two short slots.

The arbitrary particle-number problem remains open. Run with Python 3.10+, python-flint and preferably gmpy2, keeping the data compressed and the previous window30 programs for imports:

~~~sh
python3 -B verifytail30.py
python3 -B replaytail30.py
python3 -B checktail30.py
~~~

Expect 1,016 polynomial multipliers, 381 formal cancellations and 97,537 positive coefficient matrices, including five blocks with mixed degree parity per cut. There are 169,545 separate coordinate checks at 445 test points per cut and 152 deliberate corruptions.

## Earlier interval for 30 fermions: all even cuts in 104 to 1000 orbitals

[Proof](window30.pdf) · [source](window30.md) · [integer polynomials](window30.json.gz) · [symbolic verification](verifywindow30.py) · [transfer replay](replaywindow30.py) · [controls](checkwindow30.py)

Take an arbitrary complex unit state of 30 fermions in $2m$ orbitals, $1\le r<15$. For $52\le m\le500$, at trace $\binom{30}{2r}$ the maximum top eigenvalue is exactly

$$
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$

The only maximizing states are normalized pairing powers up to phase and unitary change of basis. Use the [previous proof](thirty.pdf) through $m=120$. The four polynomial identities cover $m=121,\ldots,500$ and use the 28-fermion theorem below.

Run from the repository root with Python 3.10 or later, python-flint and preferably gmpy2. Keep the data compressed.

~~~sh
python3 -B verifywindow30.py
python3 -B replaywindow30.py
python3 -B checkwindow30.py
~~~

Expect 998 polynomial multipliers, 381 identically zero coordinates, 106,881 positive coefficient matrices, 144,780 exact transfer checks over 380 half-dimensions, and 136 rejected corruptions. See the paper for the ordering and the comparison between successive cuts.

## All even cuts of 28 fermions in every allowed even dimension

[Proof](complete28.pdf) · [source](complete28.md) · [integer polynomials](complete28.json.gz) · [symbolic verification](verifycomplete28.py) · [transfer replay](replaycomplete28.py) · [controls](checkcomplete28.py)

For $1\le r<14<m$ the maximum top eigenvalue at trace $\binom{28}{2r}$ over arbitrary complex unit 28-forms in $2m$ orbitals is

$$
 \binom{14}r\binom{m-14+r}r\bigg/\binom mr .
$$

The only maximizing states are the normalized pairing powers up to phase and unitary change of basis. This replaces the 2% estimate. Use the [eight-particle proof](eight28.pdf) through 710 orbitals for 8/20 and the [630-orbital proof](range630.pdf) for the remaining finite ranges. The four new proofs proceed in order 8/20, 10/18, 12/16 and 14/14. They use the [26-particle theorem](ray67.pdf) below. At the middle cut we give a separate third-moment estimate including excess one-body purity. The problem for arbitrary particle numbers remains open.

Keep the data compressed and run these from the repository root with Python 3.10 or later, python-flint and preferably gmpy2:

~~~sh
python3 -B verifycomplete28.py
python3 -B replaycomplete28.py
python3 -B checkcomplete28.py
~~~

Expect 784 polynomials, 310 identically zero coordinates, 51,259 positive coefficient matrices and 83,700 independent checks in transfer weights. The 138 rejection tests include the correction for switching between two expressions for the purity. See the proof for the exact lower endpoints.

## All even cuts of 26 fermions in every allowed even dimension

[Proof](ray67.pdf) · [source](ray67.md) · [integer polynomials](ray67.json.gz) · [symbolic verification](verifyray67.py) · [transfer replay](replayray67.py) · [controls](checkray67.py)

Let $1\le r<13<m$. For arbitrary complex unit states of 26 fermions in $2m$ orbitals, the exact maximum of the top eigenvalue at trace $\binom{26}{2r}$ is

$$
 \binom{13}r\binom{m-13+r}r\bigg/\binom mr .
$$

Only normalized pairing powers attain it, up to phase and unitary change of basis. The new result closes the split into 12 and 14 for $m\ge1500$ and supersedes the global 0.05% estimate. Use [walk26](walk26.pdf) through $m=1500$ and [ten26](ten26.pdf) at every other even split. The full conjecture in arbitrary particle number remains open.

The verification uses 236 polynomial multipliers in 93 scalar or matrix blocks after the five equations. The symbolic program checks all 91 cancellations, 43 strict scalar tests and 13,003 positive coefficient matrices. The second program replays the identity in transfer coordinates at 300 points and checks all signs by reverse elimination. The third includes paired controls, 110-digit comparisons and 60 deliberate corruptions. Run these commands in the repository root with python-flint installed, keeping the data compressed. Optional gmpy2 accelerates the replay.

~~~sh
python3 -B verifyray67.py
python3 -B replayray67.py
python3 -B checkray67.py
~~~

## Earlier result for 26 fermions: exact through 3000 orbitals, uniform error below 0.05%

[Proof](walk26.pdf) · [source](walk26.md) · [certificates](walk26.jsonl.gz) · [raw check](verifywalk26.py) · [transfer check](replaywalk26.py) · [controls](checkwalk26.py) · [dimension bounds](projectwalk26.py)

For arbitrary complex unit states of 26 fermions in $2m$ orbitals, $m>13$, at any even cut $2r$, $1\le r\le12$, the maximum top eigenvalue at trace $\binom{26}{2r}$ lies between

$$
 f_{m,r}=\binom{13}r\binom{m-13+r}r\bigg/\binom mr
 \quad\text{and}\quad (2001/2000)f_{m,r}
$$

with strict upper inequality. For $m\le1500$ it is exactly $f_{m,r}$, attained only by pairing powers up to unitary change of basis and phase. The new polynomial argument above gives sharpness and rigidity also beyond this range.

The new matrices project orders 8 through 12 on the two short slots. The 1000 consecutive records and 34 auxiliary records are checked twice. Between auxiliary points use inclusion from one direction and deletion from the other. Run these in the repository root with Python 3.10 or later, assertions on, keeping the data compressed. Optional gmpy2 speeds the exact arithmetic. The checkers do not run a numerical optimizer.

~~~sh
python3 -B verifywalk26.py
python3 -B replaywalk26.py
python3 -B checkwalk26.py
python3 -B projectwalk26.py
~~~

## Every cut order: exact at threshold two

[Five-page proof](stencil.pdf) · [source](stencil.md) · [matrix verification](verifystencil.cpp) · [independent path verification](replaystencil.cpp) · [exact controls](auditstencil.py)

Take $k=m-n$, $l=n-r$ and $c_r=\max_{1\le j\le 2r}j^2(2r+1-j)$. The maximum largest eigenvalue on retaining $2r$ of $2n$ fermions on $2m$ orbitals, at trace $\binom{2n}{2r}$, is $\binom nr\binom{m-n+r}r/\binom mr$ if

$$
l>r,\qquad c_r\left(\frac{1}{2k}+\frac{1}{2(l-r)}\right)\le2.
$$

This holds for arbitrary complex unit inputs. For the value one can use any permutation of $(r,k,l)$. In both orders of $k,l$ the criterion also gives the full paired equality classification. In particular $k,l\ge c_r/2+r$ suffice. The proof uses integer enclosures and removes the former restriction $r\ge700000$ for threshold two. The stronger asymptotic criterion below still applies. The unrestricted conjecture remains open.

## An exact range approaching the convolution threshold at growing cut order

[Four-page proof](convolution.pdf) · [source](convolution.md) · [rational and path checks](checkconvolution.py) · [independent matrix calculation](replayconvolution.py) · [examples](ballconvolution.py)

At the cut retaining $2r$ of $2n$ fermions on $2m$ orbitals, let $k=m-n$, $l=n-r$, $c_r=\max_{1\le j\le2r}j^2(2r+1-j)$ and $e=c_r(1/(2k)+1/(2(l-r)))$ with $l>r$. The exact pairing value in the next section holds whenever

* $r\ge700000$ and $e\le2$, or
* $r\ge25000000$ and $e\le\pi^2/4-250/\sqrt r$.

Thus every fixed threshold below $\pi^2/4$ works for sufficiently large $r$. In both ranges the two orientations give the equality classification as below. The proof compares the two families of transfer coefficients to a convolution on the integer line. The limiting constant is a bound for the method; the unrestricted finite conjecture remains open.

## Arbitrary cut order: an exact bound from the midpoint identity

[Three-page proof](midpoint.pdf) · [source](midpoint.md) · [rational checks](checkmidpoint.py) · [independent string calculation](stringmidpoint.py)

Take $2n$ fermions in $2m$ orbitals, retain $2r$ particles, and set $k=m-n$, $l=n-r$, $c_r=\max_{1\le h\le2r} h^2(2r+1-h)$. For $l>r$ we obtain the exact maximum $\binom nr\binom{m-n+r}r/\binom mr$ at trace $\binom{2n}{2r}$ whenever

$$
c_r\left(\frac{1}{2k}+\frac{1}{2(l-r)}\right)\le 1.
$$

The value condition may use any permutation of $(r,k,l)$. If it holds in both orders of $k,l$, only normalized pairing powers maximize, up to phases and unitary basis change. In particular $k,l\ge c_r+r$ suffice for both results. The previous [Theorem 2](ridge.pdf) used $1/6$ on the right. The proof is analytic. The unrestricted problem remains open.

## Earlier result for 30 fermions: exact in 104 to 240 orbitals and a uniform bound

[Four-page proof](thirty.pdf) · [source](thirty.md) · [data](thirty.jsonl.gz) · [trace verifier](verifythirty.py) · [independent replay](replaythirty.py) · [controls](checkthirty.py) · [dimension comparison](projectthirty.py)

Take $m>15$, $1\le r\le14$ and arbitrary complex unit 30-fermion states in $2m$ orbitals. At trace $\binom{30}{2r}$ the maximum largest eigenvalue divided by the pairing value $\binom{15}r\binom{m-15+r}r/\binom mr$ is strictly below $103/100$. This ratio is **one for $16\le m\le27$ and $52\le m\le120$**, with only normalized pairing powers maximizing up to phase and unitary change of basis.

The first interval follows from the earlier small dimensions. The second is new. The four cuts with $r=4,5,6,7$ are compared together at each dimension. The proof also gives a strict ratio below $101/100$ at 29 auxiliary dimensions. It does not settle exact optimality in all dimensions.

## Earlier joint bound for 28 fermions within two per cent of pairing

[Three-page proof](jointbound28.pdf) · [source](jointbound28.md) · [data](jointbound28.jsonl.gz) · [trace verifier](verifyjointbound28.py) · [independent replay](replayjointbound28.py) · [controls](checkjointbound28.py) · [dimension comparison](projectjointbound28.py)

For every $m>14$ and $1\le r\le13$, the largest eigenvalue at trace $\binom{28}{2r}$ for a complex unit 28-fermion state on $2m$ orbitals is strictly below $51/50$ times the pairing value $\binom{14}r\binom{m-14+r}r/\binom mr$. This improves the uniform factor $47/40$ below. The maximum equals the pairing value for $m\le315$; the new comparison does not settle exact optimality in general beyond 630 orbitals.

The proof selects the largest ratio at the four cuts $r=4,5,6,7$ together. At fourteen half-dimensions it proves the stronger factor $201/200$. The 26-particle auxiliary estimates below allow comparisons between cuts. Orbital deletion then bounds all the gaps and the infinite tail.

## Earlier result for 26 fermions through 1000 orbitals

[Three-page proof](extend26.pdf) · [source](extend26.md) · [data](extend26.jsonl.gz) · [trace verifier](verifyextend26.py) · [independent replay](replayextend26.py) · [controls](checkextend26.py) · [dimension comparison](projectextend26.py)

For complex unit 26-fermion states on $2m$ orbitals, $13<m\le500$, at every even cut $2r$, $1\le r\le12$, the maximum at trace $\binom{26}{2r}$ is $\binom{13}r\binom{m-13+r}r/\binom mr$. Only the normalized pairing powers attain it up to phase and unitary change of basis. For **every** $m>13$ the ratio is strictly below $101/100$.

Only the 12/14 split needs the new calculation. It extends the sharp 630-orbital theorem below with 185 consecutive dimensions. Ten further certificates, each with excess below 0.2%, control the whole remaining range by projection. This does not prove exact optimality at 12/14 above 1000 orbitals.

## Every even cut of 26 and 28 fermions through 630 orbitals

[Four-page proof](range630.pdf) · [source](range630.md)

For $n=13,14$, $n<m\le315$ and $1\le r<n$, the largest possible eigenvalue at trace $\binom{2n}{2r}$ of the $2r$-particle reduction on arbitrary complex unit $2n$-fermion states in $2m$ orbitals is $\binom nr\binom{m-n+r}r/\binom mr$. The only maximizers are the normalized pairing powers up to phase and unitary change of basis. For 28 fermions in **any** allowed even dimension every even cut has ratio to this expression strictly below $47/40$, now improved to $51/50$ above. Exact optimality for larger dimensions remains open in general.

* First extend twelve out of 26: [data](range26.jsonl.gz) · [trace verifier](verifyrange26.py) · [transfer replay](replayrange26.py).
* Next extend twelve and then fourteen out of 28: [12/16 data](range28-6.jsonl.gz) · [14/14 data](range28-7.jsonl.gz) · [trace verifier](verifyrange28.py) · [transfer replay](replayrange28.py).
* [Checks on moves, pairing, high precision and corruptions](checkrange.py) · [dimension comparison](projectrange.py).

This extends the earlier 352-orbital results below. The complement projections of the 28-particle argument also work at degree 26. There is no use of the 14/14 cut in establishing 12/16.

## Every even cut of 28 fermions through 352 orbitals

[Five-page proof](all28.pdf) · [source](all28.md)

For $15\le m\le176$, on arbitrary complex unit 28-fermion states in $2m$ orbitals, the maximum at every cut $2r$, $1\le r\le13$, with trace $\binom{28}{2r}$ is $\binom{14}r\binom{m-14+r}r/\binom mr$. Only the normalized pairing powers attain it up to phase and unitary change of basis. This proves the two remaining splits in this range, first twelve and sixteen, then fourteen and fourteen. The general conjecture remains open.

* Twelve and sixteen: [data](twelve28.jsonl.gz) · [trace verifier](verifytwelve28.py) · [transfer replay](replaytwelve28.py) · [controls](checktwelve28.py).
* Fourteen and fourteen: [data](diag28.jsonl.gz) · [trace verifier](verifydiag28.py) · [transfer replay](replaydiag28.py) · [controls](checkdiag28.py).

The first calculation keeps all mixed projections. The second uses a repeated input, an exact zero from the derivative of its exterior cube and projections through order 28 on the complementary form.

## Ten out of 28 fermions through 630 orbitals

[Four-page proof](ten28.pdf) · [source](ten28.md) · [certificates](ten28.jsonl.gz) · [trace verifier](verifyten28.py) · [transfer replay](replayten28.py) · [controls](checkten28.py)

For arbitrary complex unit 28-fermion states in $2m$ orbitals, $14<m\le315$, the maximum at the ten-particle cut with trace 13123110 is $2002\binom{m-9}5/\binom m5$. The only maximizers are the normalized pairing powers up to phase and unitary change of basis. For larger $m$ the maximum is strictly below $21/20$ times the same expression. Exact optimality above 630 orbitals remains open here.

The proof tests moving several pairs at once. It uses the preceding eight-particle comparison at three auxiliary dimensions. Its sharp result at ten is used in the 630-orbital theorem above.

## Eight out of 28 fermions through 710 orbitals

[Five-page proof](eight28.pdf) · [source](eight28.md) · [certificates](band410.jsonl.gz) · [trace verifier](verifyband410.py) · [transfer replay](replayband410.py) · [controls](checkband410.py) · [scalar identities](pivot410.py) · [independent determinants](replaypivot410.py)

For arbitrary complex unit 28-fermion states on $2m$ orbitals with $14<m\le355$, at trace 3108105 the maximum at the eight-particle cut is $1001\binom{m-10}4/\binom m4$. The only maximizers are the normalized pairing powers up to phase and unitary change of basis. For larger $m$ the maximum is strictly below $207/199$ times the same expression. Exact optimality above 710 orbitals is not settled here. The cut retaining twenty particles is the transpose.

The proof uses 161 integer certificates, 144 points with a single mixed trace list and a change of one projection in the unbounded range. Theorem 2 gives 175 more triples with the exact value, without a uniqueness claim for those triples.

## Every even cut of 26 fermions through 352 orbitals

[Four-page proof](cuts67.pdf) · [source](cuts67.md) · [certificates](cuts67.jsonl.gz) · [trace verifier](verifycuts67.py) · [transfer replay](replaycuts67.py) · [controls](checkcuts67.py)

For arbitrary complex unit 26-fermion states on $2m$ orbitals with $13<m\le176$, all even cuts have the conjectured sharp value, with only normalized pairing powers attaining it up to phase and unitary change of basis. The new case is the split into twelve and fourteen. For this split, at trace $9657700$, the maximum divided by $1716\binom{m-7}6/\binom m6$ is strictly below $16/15$ in **every** allowed even dimension. The later result above extends equality through 1000 orbitals and improves the uniform comparison to 101/100.

The proof uses exact positive combinations at 149 consecutive dimensions and four auxiliary ones. Projecting out one orbital at a time, including intermediate odd dimensions, gives the uniform comparison. It uses the ten-particle theorem below, both for one of the moves and for a removal bound in 56 orbitals.

## Ten out of 26 fermions in every even dimension

[Five-page proof](ten26.pdf) · [source](ten26.md) · [finite data](steps58.jsonl.gz) · [finite verifier](verifysteps58.py) · [replay](replaysteps58.py) · [controls](checksteps58.py) · [polynomials](tail58.json.gz) · [symbolic verifier](verifytail58.py) · [polynomial replay](replaytail58.py) · [further checks](checktail58.py)

For arbitrary complex unit 26-fermion states on $2m$ orbitals, $m>13$, at any cut $2r$ with $1\le r\le12$, $r\notin\{6,7\}$, the sharp maximum at trace $\binom{26}{2r}$ is $\binom{13}r\binom{m-13+r}r/\binom mr$. Only the normalized pairing powers attain this, up to phase and unitary change of basis. The new case is the split into ten and sixteen; the split into twelve and fourteen is not settled here.

The proof uses 372 finite certificates, then one polynomial identity from 800 orbitals on. For the unbounded interval the new spectral estimate contracts both an individual mode and the entire high-eigenvalue subspace. This avoids any dependence on the twelve-particle cut.

## Every even cut of 24 fermions in every even dimension

[Four-page proof](exact66.pdf) · [source](exact66.md) · [polynomials](exact66.json.gz) · [symbolic verifier](verifyexact66.py) · [transfer replay](replayexact66.py) · [controls](checkexact66.py)

For arbitrary complex unit 24-fermion states in $2m$ orbitals ($m>12$), at any cut $2r$ with $1\le r<12$, the maximum at trace $\binom{24}{2r}$ is $\binom{12}r\binom{m-12+r}r/\binom mr$. The maximizers are exactly the normalized pairing powers up to phase and unitary change of basis.

This completes the middle cut at and above 60,000 orbitals. The proof controls a two-particle third moment by allowing an error proportional to the excess one-body purity. For small purity the proof bounds the crossed terms of repeated pair removal using odd-degree inputs. It makes no assumption on the occupations. The new scalar inequality yields one polynomial identity for the remaining unbounded interval.

## Every even cut of 24 fermions through 60,000 orbitals

[Five-page proof](middle66.pdf) · [source](middle66.md) · [integer polynomials](middle66.json.gz) · [symbolic verifier](verifymiddle66.py) · [transfer replay](replaymiddle66.py) · [controls](checkmiddle66.py)

For arbitrary complex 24-fermion states in $2m$ orbitals ($m>12$), at an even cut $2r$ ($1\le r\le11$), the sharp maximum at trace $\binom{24}{2r}$ is $\binom{12}r\binom{m-12+r}r/\binom mr$ for $m\le30000$ or $r\ne6$. All maximizers in those ranges are normalized pairing powers up to phase and change of orthonormal basis.

Beyond 60,000 orbitals the middle cut still has maximum strictly less than 1.001201 times the paired value. The new result above supersedes this approximate bound. Seven polynomial identities in the dimension parameter give the new finite result. The estimate above the last interval uses projection to successive hyperplanes.

## All even cuts except the middle one for 24 fermions

[Four-page proof](steps57.pdf) · [source](steps57.md) · [integer data](steps57.jsonl.gz) · [trace verifier](verifysteps57.py) · [transfer replay](replaysteps57.py) · [controls](checksteps57.py)

For 24 fermions in $2m$ orbitals, $m>12$, at every even cut $2r$ with $1\le r\le11$, $r\ne6$, the maximum at trace $\binom{24}{2r}$ is $\binom{12}r\binom{m-12+r}r/\binom mr$. All maximizers are the normalized pairing powers up to phase and unitary change of basis. The new finite calculation for the cuts at ten and fourteen uses a spectral threshold adapted to the two-particle cap of a putative nonpaired maximizer. It fills the gap between the results through 54 orbitals and the proof below for at least 1,302 orbitals.

## Every even cut of 22 fermions in every even dimension

[Seven-page proof](close56.pdf) · [source](close56.md) · [integer polynomials](close56.json.gz) · [symbolic verifier](verifyclose56.py) · [transfer replay](replayclose56.py) · [controls](checkclose56.py)

For arbitrary complex 22-fermion pure states in $2m$ orbitals, $m>11$, retaining $2r$ particles with $1\le r\le10$, the sharp maximum at trace $\binom{22}{2r}$ is $\binom{11}r\binom{m-11+r}r/\binom mr$. Only pairing powers attain it, up to phase and unitary change of basis. At $m\ge651$ the same result holds for the ten-particle cut of 24 fermions (replace 11 by 12 and 22 by 24).

The proof uses the preceding finite result through $m=650$. For larger $m$, the sum of the excesses above $41/10$ in the two-particle spectrum of a 22- or 24-fermion state cannot exceed the excess of a single paired eigenvalue. This yields a third-moment constraint for two coupled comparisons. The proof makes no assumption on one-body occupations.

## All even cuts of 22 fermions through 1,300 orbitals and a uniform bound

[Five-page proof](cut56.pdf) · [source](cut56.md) · [integer certificates](cut56.jsonl.gz) · [rational verifier](verifycut56.py) · [transfer replay](replaycut56.py) · [controls](checkcut56.py)

For 22 fermions in $2m$ orbitals ($m>11$), retaining $2r$ particles with $1\le r\le10$, the maximum at trace $\binom{22}{2r}$ is at least the pairing value $\binom{11}r\binom{m-11+r}r/\binom mr$ and strictly less than 1.0061 times that value. For $m\le650$ or $r\notin\{5,6\}$ the maximum equals the pairing value, with only paired maximizers up to a change of basis and phase.

The new result above supersedes this comparison at cuts 10 and 12 above 1,300 orbitals. The comparison there uses three different thresholds for three triples, bounding the largest ratio to the respective thresholds. Nine groups of bounds and projection through successive hyperplanes suffice.

## Eight-particle cuts of 22, 24 and 26 fermions, all even dimensions

[Six-page proof](band789.pdf) · [source](band789.md) · [certificates](band789.jsonl.gz) · [trace verifier](verifyband789.py) · [transfer replay](replayband789.py) · [controls](checkband789.py) · [rigidity inequalities](uniform789.py) · [independent rigidity checks](checkuniform789.py)

For $n=11,12,13$ and every integer $m>n$, retaining eight particles out of $2n$ in $2m$ orbitals, the sharp top eigenvalue at trace $\binom{2n}8$ is $\binom n4\binom{m-n+4}4/\binom m4$. All maximizers are pairing powers up to a change of basis and phase. This also holds for the transposed cuts. Equivalently we have paired equality at $(4,k,l)$ for all $k\le9$ and all $l\ge1$, including permutations, together with the earlier cases.

The new proof uses 747 finite certificates and a rigidity argument from just one mixed trace list on the two unbounded intervals. One-body uniformity is a consequence of equality, not a hypothesis. The new 22-particle result above uses this eight-particle theorem.

## Every even cut of twenty fermions, all even dimensions

[Five-page proof](strip67.pdf) · [source](strip67.md) · [integer polynomials](strip67.json.gz) · [symbolic verifier](verifystrip67.py) · [transfer replay](replaystrip67.py) · [controls](checkstrip67.py) · [outer polynomials](wide8.json)

For twenty fermions in $2m$ orbitals ($m>10$), retaining $2r$ particles with $1\le r<10$, the sharp maximum of the largest eigenvalue at trace $\binom{20}{2r}$ is $\binom{10}r\binom{m-10+r}r/\binom mr$. Equality holds exactly for normalized pairing powers up to phase and change of orthonormal basis. This removes the last gap for twenty particles, the cuts at 8 and 12 in more than 1,500 orbitals.

We prove this by comparing $(4,6,m-10)$ with $(4,7,m-11)$ for $m\ge350$, using the larger of their ratios to the paired trial. A separate specialization settles the needed neighbor $(4,8,m-12)$. The additional ranges for $(4,k,l)$, up to permutation, are $k=7,l\ge339$ with equality classified, and $k=8,l\ge338$ or $k=9,l\ge100$ for the value. The unrestricted conjecture for arbitrary particle counts remains open.

## Earlier finite proof and comparison for twenty fermions

[Four-page proof](twenty46.pdf) · [source](twenty46.md) · [integer certificates](twenty46.jsonl.gz) · [rational verifier](verifytwenty46.py) · [transfer replay](replaytwenty46.py) · [controls](checktwenty46.py)

For twenty fermions in $2m$ orbitals ($m>10$), the largest eigenvalue for every even cut is maximized by Yang pairing through **1,500 orbitals**. All maximizers are paired up to phase and change of basis. In every higher even dimension the same holds except possibly for the equivalent cuts at 8 and 12 particles. There the maximum at trace 125,970 is at least the pairing value $210\binom{m-6}4/\binom m4$ and **strictly less than 1.0084 times** that value. The exact theorem above supersedes this last comparison.

The new argument for $(4,6,m-10)$ uses the middle cut below in an operator comparison. Nine additional certificates and a projection from $N$ to $N-1$ orbitals give the uniform estimate, including an explicit check of the transition between every two successive tested dimensions.

## Middle cut of twenty fermions, all even dimensions

[Five-page proof](middle55.pdf) · [source](middle55.md) · [polynomial data](tail55.json) · [finite data](mids55.jsonl.gz) · [rational verifier](verify55.py) · [transfer replay](replay55.py) · [controls](check55.py)

For $m>10$, the maximum of the largest eigenvalue of the ten-particle reduction of a twenty-fermion pure state in $2m$ orbitals, at trace 184,756, is $252\binom{m-5}5/\binom m5$. All complex inputs are allowed. The only maximizing states are normalized pairing powers up to phase and a unitary change of basis. This also gives every permutation of the half-degrees $(5,5,m-10)$.

The proof uses polarization at a fixed third input, a 20-row scalar identity on the unbounded interval and integer certificates with shared cubic traces on the intermediate interval. This result is used in the proof for the other cuts above.

## Equality at six and eight particles and a larger range at every cut order

[Proof](ridge.pdf) · [source](ridge.md) · [six end cases](ridge6.jsonl) · [integer check](verifyridge.py) · [symbolic replay](replayridge.py) · [operator and boundary checks](checkridge.py)

At a cut of $2r$ particles out of $2n$ in $2m$ orbitals put $k=m-n$, $l=n-r$. With trace $\binom{2n}{2r}$ the paired value is $\binom nr\binom{m-n+r}r/\binom mr$. **Only paired powers up to phase and change of orthonormal basis attain it** throughout the following ranges, where it is the sharp maximum:

* Six particles: every $3<n<m$.
* Eight particles: $4<n<m$ with $m\le50$, $\min(k,l)\le5$, $k=l$, or any of the [23 quadrants](central8.md) in either order.
* Any order: let $c_r=\max_{1\le h\le2r} h^2(2r+1-h)$. Require $l>r$ and $c_r(1/(2k)+1/(2(l-r)))\le1/6$ **in both orders** of $k,l$. In particular $k,l\ge6c_r+r$ suffice. The sharp **value** needs this test in only one order.

The proof recovers two-particle equality from mixed traces. A complementary contraction propagates equality to adjacent half-degrees. A separate continuation argument increases the sufficient threshold from $1/64$ to $1/6$. These statements supersede the indicated value-only or smaller ranges in the earlier papers below. The general conjecture remains open here.

## Eight particles: through 100 orbitals, including equality

[Proof](band8.pdf) · [source](band8.md) · [certificates](band8.jsonl.gz) · [raw rational check](verifyband8.py) · [transfer replay](replayband8.py) · [controls](checkband8.py)

For $4<n<m\le50$, the exact eight-particle maximum at trace $\binom{2n}8$ is $\binom n4\binom{m-n+4}4/\binom m4$, with equality precisely at paired powers up to phase and an orthonormal change of basis. Both assertions also hold for $n-4=m-n\le36$. This adds 270 unequal pairs and gives the equality argument for the finite central segment. At each dimension, compare at a largest ratio within the set of cuts with minimum half-degree at most four. The strictly positive constant in the contradiction excludes nonpaired equality too.

The subsequent equality argument above covers the full central line and all the quadrants below.

## Eight particles: the central line and 23 quadrants

[Proof](central8.pdf) · [source](central8.md) · [rational functions](wide8.json) · [symbolic calculation](verifywide8.py) · [transfer replay](replaywide8.py) · [finite data](central8.jsonl) · [rational check](verifycentral8.py) · [purity replay](replaycentral8.py) · [controls](checkcentral8.py).

For $4<n<m$ take $k,l$ to be $n-4,m-n$ in either order. The sharp largest eigenvalue at trace $\binom{2n}8$ equals $\binom{k+4}4\binom{l+4}4/\binom m4$ whenever $k=l$, and whenever $k\ge u,l\ge v$ for a column of (2) of the proof. The latter includes $k,l\ge37$. All complex inputs are allowed. This does not settle every eight-particle case.

An identity with eight scalar terms gives the quadrants. The central line uses earlier results through $k=11$, a separate argument for $12\le k\le36$, and the last quadrant for $k\ge37$. The finite argument uses polarization and the six-particle theorem and spectral bound below. For the additional equality argument on the finite segment see the first section.

## Six-particle reductions in every even dimension

[Proof](spectrum.pdf) · [source](spectrum.md) · [certificates](spectrum.jsonl.gz) · [rational verification](verifyspectrum.py) · [independent replay](replayspectrum.py) · [controls](checkspectrum.py).

For every $3<n<m$, the maximum over **all** complex unit states of the largest eigenvalue of the six-particle reduction at trace $\binom{2n}6$ is
$$
 \frac{\binom n3\binom{m-n+3}3}{\binom m3}.
$$
Together with earlier results this settles the exact value when $\min(t,n-t,m-n)\le3$ for a cut at $2t$ of $2n$ particles. See the later rigidity paper above for the six-particle equality classification. The full even-cut question remains open.

The proof first uses the [six-particle quadrants](wide.pdf) and the [231-case comparison](six231.pdf) and their cited earlier cases. It then treats **all 64** remaining pairs by an estimate on the total excess of two-particle eigenvalues over a threshold. Two scalar inequalities use the existing cubic coordinates. The intermediate weighted result below is not required.

## Earlier weighted comparison (superseded for the six-particle bound)

[Weighted proof](six64.pdf) · [source](six64.md) · [data](six64.jsonl.gz) · [rational verification](verify64.py) · [independent replay](replay64.py) · [controls](check64.py).

For every $3<n<m$, the maximum for a six-particle reduction at trace $\binom{2n}6$ is **strictly below 1.0055 times** the Yang value. It equals the Yang value outside 45 possible exceptions (the positive entries of the table). In particular it is exact through 56 orbitals and from 78 orbitals onward at all populations, and for $4\le n\le13$ in every even dimension. This uses the preceding 231-case argument and weighted comparisons on all its 64 gaps. Of those, 19 are exact and 45 have strict upper estimates. No violations or general uniqueness are claimed.

## Preceding reduction to 64 pairs

[Proof](six231.pdf) · [source](six231.md) · [integer certificates](six231.jsonl.gz) · [rational verification](verify231.py) · [transfer replay](replay231.py) · [controls](check231.py).

For arbitrary complex inputs, the sharp six-particle value is $\binom n3\binom{m-n+3}3/\binom m3$ at trace $\binom{2n}6$, except possibly for the 64 unordered pairs in the first table of the proof. This includes every admissible particle count in at least 80 orbitals, also through 56 orbitals, and every even dimension for the six-particle cuts of twenty and twenty-two fermions. We settle 231 of the 295 pairs left by the preceding argument. At that stage the remaining pairs all had $29\le m\le39$. This is a bound with paired attainment; uniqueness in this range is not claimed.

## Arbitrary even order with enough remaining particles and holes

[Proof](wide.pdf) · [source](wide.md) · [six-particle fractions](wide.json) · [symbolic calculation](verifywide.py) · [replay](replaywide.py) · [direct controls](checkwide.py).

For any positive half-degrees $(r,k,l)$ of sum $m$, let $c_r=\max_{1\le h\le 2r} h^2(2r+1-h)$. If $l>r$ and $c_r(1/(2k)+1/(2(l-r)))\le 1/64$, the sharp bound is $\binom{r+k}r\binom{r+l}r/\binom mr$. This is an exact theorem at finite dimension, valid at arbitrary cut order. The proof uses positive multipliers on odd transfer projections and a continuation argument. It requires no coefficient table or computation.

For six particles the separate two-variable certificate gives twelve explicit quadrants. Before the new finite comparison, combining these with previous cases covered every six-particle cut from 340 orbitals onward and left at most 295 unordered pairs $(k,l)$ in that problem. These two theorems prove the sharp value and attainment by pairing, without a uniqueness assertion. The unrestricted conjecture remains open here.

## Earlier results with equality classifications

Write $(a,b,c)=(k,n-k,m-n)$ for the three half-degrees. The table gives the sharp **squared** norm of the top exterior product in the orthonormal determinant convention. The same value is the sharp largest eigenvalue in the question's binomial trace convention. For trace one divide by the trace of the selected cut. Arbitrary complex competitors are allowed. Equality cases are included.

| Half-degrees (in any order) | Orbitals | Sharp value | Proof |
|---|---|---|---|
| All $i,j,k>0$, $i+j+k=27$ | 54 | $\binom{i+j}{i}\binom{i+k}{i}/\binom{27}{i}$ | [Reciprocal trace](cross54.pdf) · [source](cross54.md) · [data](cross54.json) · [Variance](variance54.pdf) · [source](variance54.md) · [data](variance54.json) · [Tangent tests](tangent54.pdf) |
| All $i,j,k>0$, $i+j+k=m\in\{25,26\}$ | 50, 52 | $\binom{i+j}{i}\binom{i+k}{i}/\binom{m}{i}$ | [Mean spectrum criterion](cross52.pdf) · [source](cross52.md) · [50 data](cross50.json) · [52 data](cross52.json) |
| All $i,j,k>0$, $i+j+k=24$ | 48 | $\binom{i+j}{i}\binom{i+k}{i}/\binom{24}{i}$ | [Averaging unequal degrees](cross48.pdf) · [source](cross48.md) · [data](cross48.json) |
| All $i,j,k>0$, $i+j+k=m\in\{22,23\}$ | 44, 46 | $\binom{i+j}{i}\binom{i+k}{i}/\binom{m}{i}$ | [Vanishing projection and cubic bound](cross46.pdf) · [source](cross46.md) · [data](cross46.json) |
| All $i,j,k>0$, $15\le i+j+k=m\le21$ | 30–42 | $\binom{i+j}{i}\binom{i+k}{i}/\binom{m}{i}$ | [Rectangular projections](cross42.pdf) · [source](cross42.md) · [data](cross42.json) |
| $(2,k,l)$ for all $k,l\ge1$ | $2m=2(k+l+2)$ | $\binom{k+2}2\binom{l+2}2/\binom m2$ | [Proof](fourall.pdf) · [source](fourall.md) · [polynomials](fourall.json) |
| $(4,5,m-9)$ | $2m$, $m\ge10$ | $126\binom{m-5}4/\binom m4$ | [Proof](eighteen.pdf) · [source](eighteen.md) |
| $(3,6,m-9)$ | $2m$, $m\ge10$ | $84(m-6)(m-7)(m-8)/(m(m-1)(m-2))$ | [Proof](sixby12.pdf) · [source](sixby12.md) |
| $(r,k,m-r-k)$ for $(r,k)=(3,4),(3,5),(4,4)$ | $2m$, $m>r+k$ | $\binom{r+k}r\binom{m-k}r/\binom mr$ | [Proof](sixteen.pdf) · [source](sixteen.md) · [data](sixteen.json) |
| $(3,3,m-6)$ | $2m$, $m\ge7$ | $20(m-3)(m-4)(m-5)/(m(m-1)(m-2))$ | [Proof](sixall.pdf) · [source](sixall.md) |
| $(2,3,m-5)$ | $2m$, $m\ge6$ | $10(m-3)(m-4)/(m(m-1))$ | [General PDF](four6.pdf) · [source](four6.md) · [certificate](four6.json) |
| $(2,2,m-4)$ | $2m$, $m\ge5$ | $6(m-2)(m-3)/(m(m-1))$ | [General PDF](extension.pdf) · [source](extension.md); at $m=6$ see [twelve orbitals PDF](proof.pdf) · [source](proof.md) |
| $(2,3,3)$ | 16 | $25/7$ | [Sixteen orbitals PDF](six.pdf) · [source](six.md) |
| $(3,3,3)$ | 18 | $100/21$ | [Balanced PDF](balanced.pdf) · [source](balanced.md) |
| $(2,3,4)$ | 18 | $25/6$ | [Mixed PDF](mixed.pdf) · [source](mixed.md) · [certificate](certificate.py) · [second verification](interpolation.py) |
| $(3,3,4)$ | 20 | $35/6$ | [Twenty orbitals PDF](twenty.pdf) · [source](twenty.md) · [scalar certificate](scalar.py) |
| $(2,4,4)$ | 20 | $5$ | [Two eight-forms PDF](equal8.pdf) · [source](equal8.md) · [checks](sum244.py) |
| $(2,3,5)$ | 20 | $14/3$ | [Mixed twenty PDF](mixed20.pdf) · [source](mixed20.md) · [certificate](boxes235.py) · [second verification](replay235.py) |
| $(3,3,5)$ | 22 | $224/33$ | [Comparison](compare22.pdf) and [sharp result](sharp22.pdf) |
| $(3,4,4)$ | 22 | $245/33$ | [Sharp result](sharp22.pdf) · [source](sharp22.md) · [scalar certificate](scalar22.py) |
| $(2,4,5)$ | 22 | $63/11$ | [Sharp result](sharp22.pdf) · [certificate](boxes22.py) · [second verification](replay22.py) |
| $(2,3,6)$ | 22 | $56/11$ | [Sharp result](sharp22.pdf) · [certificate](boxes22.py) · [second verification](replay22.py) |
| $(4,4,4)$ | 24 | $980/99$ | [Balanced 24 PDF](balanced24.pdf) · [source](balanced24.md) · [checks](balanced24.py) |
| $(3,4,5)$ | 24 | $98/11$ | [Sharp 24 PDF](sharp24.pdf) · [source](sharp24.md) · [certificate](sharp24.txt) |
| $(3,3,6)$ | 24 | $84/11$ | [Sharp 24](sharp24.pdf) and [comparison](reduction24.pdf) |
| $(2,3,7)$ | 24 | $60/11$ | [Sharp 24](sharp24.pdf) and [mixed comparisons](mixedcuts24.pdf) |
| $(2,4,6)$ | 24 | $70/11$ | [Sharp 24](sharp24.pdf) and [mixed comparisons](mixedcuts24.pdf) |
| $(2,5,5)$ | 24 | $147/22$ | [Sharp 24](sharp24.pdf) and [ten-form comparison](ten24.pdf) |
| $(2,3,8)$ | 26 | $75/13$ | [Sharp 26 PDF](sharp26.pdf) · [source](sharp26.md) |
| $(2,4,7)$ | 26 | $90/13$ | [Sharp 26](sharp26.pdf) |
| $(2,5,6)$ | 26 | $98/13$ | [Sharp 26](sharp26.pdf) |
| $(3,3,7)$ | 26 | $1200/143$ | [Sharp 26](sharp26.pdf) |
| $(3,4,6)$ | 26 | $1470/143$ | [Sharp 26](sharp26.pdf) |
| $(3,5,5)$ | 26 | $1568/143$ | [Sharp 26](sharp26.pdf) |
| $(4,4,5)$ | 26 | $1764/143$ | [Sharp 26](sharp26.pdf) |
| $(2,3,9)$ | 28 | $550/91$ | [Seven sharp cases](upper28.pdf) · [source](upper28.md) |
| $(2,4,8)$ | 28 | $675/91$ | [Seven sharp cases](upper28.pdf) |
| $(2,5,7)$ | 28 | $108/13$ | [Seven sharp cases](upper28.pdf) |
| $(2,6,6)$ | 28 | $112/13$ | [Seven sharp cases](upper28.pdf) |
| $(3,3,8)$ | 28 | $825/91$ | [Seven sharp cases](upper28.pdf) |
| $(3,4,7)$ | 28 | $150/13$ | [Seven sharp cases](upper28.pdf) |
| $(3,5,6)$ | 28 | $168/13$ | [Joint cubic traces](joint28.pdf) · [source](joint28.md) · [certificate](joint28.json) |
| $(4,4,6)$ | 28 | $2100/143$ | [Seven sharp cases](upper28.pdf) |
| $(4,5,5)$ | 28 | $2268/143$ | [One-orbital descent](descent.pdf) |
| $(2,3,10)$ | 30 | $44/7$ | [Weighted comparison](weight30.pdf) |
| $(2,4,9)$ | 30 | $55/7$ | [Weighted comparison](weight30.pdf) |
| $(2,5,8)$ | 30 | $9$ | [Weighted comparison](weight30.pdf) |
| $(2,6,7)$ | 30 | $48/5$ | [Weighted comparison](weight30.pdf) |
| $(3,3,9)$ | 30 | $880/91$ | [Weighted comparison](weight30.pdf) |
| $(3,4,8)$ | 30 | $165/13$ | [Weighted comparison](weight30.pdf) |
| $(3,5,7)$ | 30 | $192/13$ | [Rectangular projections](cross42.pdf) |
| $(3,6,6)$ | 30 | $1008/65$ | [Weighted comparison](weight30.pdf) |
| $(4,4,7)$ | 30 | $220/13$ | [Weighted comparison](weight30.pdf) |
| $(4,5,6)$ | 30 | $252/13$ | [Rectangular projections](cross42.pdf) |
| $(5,5,5)$ | 30 | $3024/143$ | [Balanced results](balanced36.pdf) · [source](balanced36.md) |
| $(5,6,6)$ | 34 | $7623/221$ | [One-orbital descent](descent.pdf) |
| $(6,6,6)$ | 36 | $10164/221$ | [Balanced results](balanced36.pdf) |
| $(6,7,7)$ | 40 | $122694/1615$ | [One-orbital descent](descent.pdf) |
| $(7,7,7)$ | 42 | $163592/1615$ | [Two leading eigenvalues](balanced48.pdf) · [source](balanced48.md) |
| $(7,7,8)$ | 44 | $83655/646$ | [Vanishing projection](cross46.pdf) |
| $(6,7,10)$ | 46 | $59488/437$ | [Cubic bound](cross46.pdf) |
| $(7,7,9)$ | 46 | $1189760/7429$ | [Cubic bound](cross46.pdf) |
| $(7,8,8)$ | 46 | $1254825/7429$ | [One-orbital descent](descent.pdf) |
| $(6,7,11)$ | 48 | $68952/437$ | [Mean creation bound](cross48.pdf) |
| $(6,8,10)$ | 48 | $78078/437$ | [Mean creation bound](cross48.pdf) |
| $(6,9,9)$ | 48 | $325325/1748$ | [Mean creation bound](cross48.pdf) |
| $(7,7,10)$ | 48 | $252824/1311$ | [Mean creation bound](cross48.pdf) |
| $(7,8,9)$ | 48 | $92950/437$ | [Mean creation bound](cross48.pdf) |
| $(8,8,8)$ | 48 | $1673100/7429$ | [Two leading eigenvalues](balanced48.pdf) |
| $(7,7,11)$ | 50 | $2482272/10925$ | [Repeated position](cross52.pdf) |
| $(7,8,10)$ | 50 | $568854/2185$ | [Mean spectrum](cross52.pdf) |
| $(8,8,9)$ | 50 | $126412/437$ | [Mean spectrum](cross52.pdf) |
| $(6,10,10)$ | 52 | $32032/115$ | [Order 18 projection](cross52.pdf) |
| $(7,9,10)$ | 52 | $38896/115$ | [Mean spectrum](cross52.pdf) |
| $(8,8,10)$ | 52 | $787644/2185$ | [Mean spectrum](cross52.pdf) |
| $(8,9,9)$ | 52 | $165308/437$ | [One-orbital descent](descent.pdf) |
| $(2,12,13)$ | 54 | $245/9$ | [Weighted comparison](cross54.pdf) |
| $(5,11,11)$ | 54 | $81536/345$ | [Variance](variance54.pdf) |
| $(6,10,11)$ | 54 | $346528/1035$ | [Reciprocal trace](cross54.pdf) |
| $(7,10,10)$ | 54 | $1322464/3105$ | [Reciprocal trace](cross54.pdf) |
| $(8,8,11)$ | 54 | $50388/115$ | [Reciprocal trace](cross54.pdf) |
| $(8,9,10)$ | 54 | $165308/345$ | [Tangent tests](tangent54.pdf) |
| $(9,9,9)$ | 54 | $661232/1311$ | [Balanced 54](balanced54.pdf) · [source](balanced54.md) |
| $(9,10,10)$ | 58 | $59676188/70035$ | [One-orbital descent](descent.pdf) |
| $(10,10,10)$ | 60 | $238704752/210105$ | [Balanced 60](balanced60.pdf) · [source](balanced60.md) |
| $(10,11,11)$ | 64 | $199372719/103385$ | [One-orbital descent](descent.pdf) |
| $(11,11,11)$ | 66 | $265830292/103385$ | [Balanced 66](balanced66.pdf) · [source](balanced66.md) |
| $(11,12,12)$ | 70 | $295429043/67425$ | [One-orbital descent](descent.pdf) |
| $(12,12,12)$ | 72 | $1181716172/202275$ | [Balanced 72](balanced72.pdf) · [source](balanced72.md) · [data](balanced72.json) |

Together with [Yang's two-particle theorem](https://arxiv.org/pdf/1711.07943v3) (Theorem 5.5 and permutation of the slots), this covers **every even cut through 54 orbitals**. All maximizers in these cases are simultaneous pairing powers up to a common unitary and separate phases. The general dimension question remains open here.

## Four-particle reductions in every even dimension

[Proof](fourall.pdf) · [source](fourall.md) · [integer polynomials](fourall.json). For $3\le n<m$ and $2n$ fermions in $2m$ orbitals, the largest eigenvalue at trace $\binom{2n}4$ has sharp upper bound
$$
\binom n2\binom{m-n+2}2/\binom m2 .
$$
The maximizing states are precisely the paired powers up to unitary and phase. The proof applies to arbitrary complex inputs and gives every permutation of the three half-degrees with a two. It subtracts a multiple of the two-particle removal map before applying the two-particle bound. This yields a certificate with just two matrices of size two and no cubic moments. A single polynomial identity covers the two free parameters after symmetry and the two-particle endpoint. This includes the earlier two four-form and four-six results, whose separate arguments are retained.

## Every even cut of eighteen fermions

[Proof](eighteen.pdf) · [source](eighteen.md) · [polynomials](tail45.json) · [finite certificates](fin45.jsonl) · [verification](verify45.py) · [transfer replay](replay45.py) · [controls](check45.py).

For a unit eight-form times a unit ten-form in $2m$ orbitals, $m\ge10$, the sharp squared norm is $126\binom{m-5}4/\binom m4$. It is attained only by simultaneous pairing powers up to phases. This gives the eight-particle cut of eighteen at trace 43,758. With the earlier results below, all even cuts through eighteen particles are sharp in every even dimension. The unrestricted question remains open here.

The proof uses the three previously established six-particle bounds and a complementary occupation estimate at intermediate dimensions, then a polynomial identity with two extra projections at large dimension. Smaller dimensions use the references indexed above.

## Six-particle cut of eighteen fermions

[Proof](sixby12.pdf) · [source](sixby12.md) · [polynomials](tail36.json) · [finite tables](fin36.json) · [verification](verify36.py) · [transfer replay](replay36.py) · [controls](check36.py).

For a six-form times a twelve-form the sharp squared product for $m\ge10$ is $84(m-6)(m-7)(m-8)/(m(m-1)(m-2))$, with simultaneous pairing necessary for equality. Thus the six-particle reduction of eighteen particles at trace 18,564 is sharp; the eight-particle cut is settled in the new proof above. Two small certificates use the pair spectrum exclusion under nonpairing, while the identity starting at 60 orbitals works directly at a maximum.

## Every even cut of fourteen and sixteen fermions

[Proof](sixteen.pdf) · [source](sixteen.md) · [integer coefficients](sixteen.json) · [symbolic verification](verify16.py) · [transfer replay](replay16.py) · [complex examples](check16.py).

The new infinite families are $(3,4,l),(3,5,l),(4,4,l)$ in any order, $l\ge1$. The new calculation covers all $m\ge28$ directly; the proof indexes the smaller cases above. At the trace in the question, all even cuts of up to sixteen particles are now sharp in arbitrary even dimension. The unrestricted problem remains open here.

For each family the proof combines two orders of the same removal-map inequality, using the four-particle result to bound the higher one. A signed polynomial identity forces equality with the paired trial; Yang's two-particle theorem and a block count give all equality cases.

## All even cuts of twelve fermions

[Two six-forms](sixall.pdf) · [source](sixall.md) · [symbolic check](verifysixall.py) · [reconstruction](replaysixall.py) · [direct tests](checksixall.py). For two arbitrary complex unit six-forms the maximum squared product in $2m$ orbitals, $m\ge7$, is $20(m-3)(m-4)(m-5)/(m(m-1)(m-2))$. This is the sharp six-particle reduction of twelve particles at trace 924. Equality requires paired powers in a common basis. A ten-term identity using the complementary six-form position removes the uniform one-body hypothesis in the earlier [diagonal theorem](uniform6.pdf). Together with the two- and four-particle results this covers every even cut of twelve fermions.

## Every cut of ten fermions in any even number of orbitals

[Proof](four6.pdf) · [source](four6.md) · [polynomial certificate](four6.json). For arbitrary unit complex forms of degrees four and six on $2m$ orbitals with $m\ge6$, the sharp squared norm of their exterior product is $10(m-3)(m-4)/(m(m-1))$. The maximizers are the paired powers in a common orthonormal basis, up to phases. This gives the sharp four-particle reduction at trace 210, and the permutations of $(2,3,m-5)$. Together with the two-particle theorem and transposition, it covers all even cuts of ten fermions. The proof uses the known two-particle result at the endpoint and a polynomial identity for every $m\ge7$. It does not require the separate dimension-by-dimension comparisons.

## All even cuts in 54 orbitals

[Simultaneous tangent bound](tangent54.pdf) · [source](tangent54.md) · [dyadic tree](tangent54.json) · [sign certificate](last54.json). The last case $(8,9,10)$ is sharp at $165308/345$ with only paired equality. At a hypothetical nonpaired maximum we bound the sum of squared paired overlaps by $2/5$, using the common tangent constraint and all three complex slot equations. Estimates on five subsets of the paired basis then give the spectral bound needed for the last comparison. This supersedes the earlier weighted ratio bound of $101/100$.

[Variance argument](variance54.pdf) · [source](variance54.md) · [new certificate](variance54.json). At $(5,11,11)$, the sharp value is $81536/345$ with only paired equality. A signed overlap estimate on the repeated input and the variance of conditional means strengthen the mean spectrum test. No transfer in this list needs $(8,9,10)$, so this argument precedes the tangent tests.

[Earlier weighted proof](cross54.pdf) · [source](cross54.md) · [required certificates](cross54.json). Of 61 sorted positive triples, 15 follow from the two-particle, two four-form and [balanced](balanced54.pdf) results. The weighted comparison proves 44 further sharp values with paired equality and bounds the two remaining ratios. Its bound $R<1003/1000$ at $(5,11,11)$ is superseded above. Summing the slot maps in a direct sum gives a reciprocal trace estimate for the [mean creation operator](cross52.pdf). The proof also uses the [rectangular projections](cross42.pdf) and the [zero row](cross46.pdf).

## Every cut in 50 and 52 orbitals

[Proof](cross52.pdf) · [source](cross52.md) · [50-orbital certificates](cross50.json) · [52-orbital certificates](cross52.json). The proof gives a sufficient test for the mean spectrum in variable dimension. It applies the test in fifteen cases, using a stronger overlap bound for the repeated 14-form in $(7,7,11)$. The remaining inputs include the [rectangular comparison](cross42.pdf), the [vanishing row](cross46.pdf), [mean spectrum method](cross48.pdf) and [descent](descent.pdf) at $k=9$ for $(8,9,9)$.

## Every cut in 48 orbitals

[Proof](cross48.pdf) · [source](cross48.md) · [required certificates](cross48.json). This uses the [rectangular projection system](cross42.pdf), the [vanishing projection](cross46.pdf) and the [earlier balanced case](balanced48.pdf). At a maximizing triple the average one-body matrix is $I/3$ even for unequal degrees. We bound the leading eigenvalue and total excess above $5/2$ for the average pair creation operator. This supplies the two new rows in the five cases listed in the table. The argument does not assume uniform occupation for any individual input.

## Every cut in 44 and 46 orbitals

[Proof](cross46.pdf) · [source](cross46.md) · [required certificates](cross46.json). Read the [rectangular projection argument](cross42.pdf) first for the row definitions. For two equal smaller degrees, differentiating an exterior cube makes one of the rectangular projections vanish. For $(7,7,9)$ and $(6,7,10)$ a cubic spectral inequality bounds the contribution from the largest eigenvalues of pair creation, without assuming uniform orbital occupations. The [descent theorem](descent.pdf) supplies $(7,8,8)$ from the balanced result in 48 orbitals.

## Every cut from 30 through 42 orbitals

[Proof](cross42.pdf) · [source](cross42.md) · [required certificates](cross42.json). The seven dimensions are treated separately. Besides the two-particle, two four-form and balanced inputs, there are 123 sorted triples. We project a rectangular product of two unequal split matrices, which relates adjacent overlaps from the other end of the split. A separate count of empty pairs improves the creation bound in four cases. In particular $F_{357}=192/13$ and $F_{456}=252/13$ in 30 orbitals, including equality.

## Earlier comparison in 30 orbitals

[Proof](weight30.pdf) · [source](weight30.md) · [integer certificates](weight30.json). This established eight sharp cases and two upper bounds, reducing the full inequality to $(4,5,6)$. Both upper bounds have now been replaced by the exact values above.

## All cuts in 28 orbitals

[Joint cubic traces](joint28.pdf) · [source](joint28.md) · [required integer certificate](joint28.json). This settles the last case, $(3,5,6)$, at $168/13$ with paired equality. The corresponding traces are $8008$, $18564$ and $646646$. Three slots share 35 cubic moments, using real parts of ordered traces without a commutativity assumption. A positive combination of inequalities cancels all 35 and rules out a nonpaired maximum.

For the logical dependencies, the [earlier reduction](reduction28.pdf) places the largest ratio at $(3,5,6)$ or $(4,5,5)$, the [descent result](descent.pdf) gives ratio one in the latter, and the [overlap estimates](upper28.pdf) give creation bounds under nonpairing. This proof does not need the earlier numerical upper ratio for $(3,5,6)$.

## One-orbital descent and the eighth sharp case in 28 orbitals

[Proof](descent.pdf) · [source](descent.md) · [checks](checkdescent.py). For every $k$ the maximum squared product norm of two unit $2k$-forms in $6k-1$ orbitals is exactly three quarters of the maximum in $6k$. A sharp balanced bound therefore descends to $6k-2$ orbitals. This settles $(k-1,k,k)$ through $k=12$ including equality. In particular $(4,5,5)$ is sharp at $2268/143$.

## Balanced cuts through 72 orbitals

[Proof](balanced72.pdf) · [source](balanced72.md) · [required certificate data](balanced72.json). For 24 of 48 fermions in 72 orbitals at trace $32247603683100$, the sharp top eigenvalue is $1181716172/202275$. The maximizing states are precisely the normalized 24th powers of the equal pairing form up to unitary transformations and phase. Tests on subsets of a paired basis and joint projections at the square and cube of a leading direction exclude a nonpaired maximum.

## Balanced cuts through 66 orbitals

[Proof](balanced66.pdf) · [source](balanced66.md). For 22 of 44 fermions in 66 orbitals at trace $2104098963720$, the sharp top eigenvalue is $265830292/103385$, attained only by normalized 22nd powers of the equal pairing form up to a unitary and phase. A mixed trace estimate for forms of degrees 22 and 23 bounds the cost of contracting twice. Together with the fourth projection this excludes a nonpaired maximum on twelve closed intervals.

## Balanced cuts through 60 orbitals

[Proof](balanced60.pdf) · [source](balanced60.md). For twenty of forty fermions in 60 orbitals, the sharp top eigenvalue at trace $137846528820$ is $238704752/210105$. The only maximizing states are the normalized twentieth powers of the equal pairing form up to a unitary and phase. The proof tests the square of a leading two-particle eigenvector against a fourth-order projection and uses the third-order estimate from the preceding paper. It treats arbitrary complex competitors in this balanced case.

## Balanced cuts through 54 orbitals

[Proof](balanced54.pdf) · [source](balanced54.md). For eighteen particles out of thirty-six in 54 orbitals, the largest possible eigenvalue at trace $9075135300$ is $661232/1311$. Equality requires the paired state up to a common unitary and phase. To prove this, use subspaces of two, three and four directions to control the spectrum of a hypothetical nonpaired maximum. The new step couples the errors in the two-particle and three-particle contraction estimates. Four rational identities then exclude the remaining range. This is a balanced result only.

## Balanced cuts through 48 orbitals

[Proof](balanced48.pdf) · [source](balanced48.md). The new cases are fourteen of twenty-eight particles in 42 orbitals and sixteen of thirty-two in 48 orbitals. The previous coefficient test fails at $k=7$. The new argument bounds the sum of the leading two eigenvalues of the two-particle reduction of a hypothetical nonpaired diagonal maximizer. It averages repeated removals over a complex two-dimensional span and uses the resulting bound in two endpoint tests for each dimension. These theorems are for the balanced triples, including the equality cases.

## Balanced cuts through 36 orbitals

[Three-page proof](balanced36.pdf) · [source](balanced36.md). For half-degrees $(k,k,k)$, the new cases are ten retained particles out of twenty in 30 orbitals, and twelve out of twenty-four in 36 orbitals. The proof gives one argument for $2\le k\le6$, including equality. A quadratic touches the spectral expression at both eigenvalues of the paired trial. The difference of two estimates on its sum reduces to positive multiples of squared norms at odd orders. Only a five-row rational table is needed. These proofs do not use any 28-orbital comparison.

## Earlier bounds in 28 orbitals

[Proof](upper28.pdf) · [source](upper28.md) · [integer certificates](upper28.json). This gives seven sharp values and bounds the two other ratios. Both bounds are superseded: $(4,5,5)$ by descent and $(3,5,6)$ by joint cubic traces.

The proof first bounds the largest ratio by the earlier reduction, then uses only estimates from completed stages in later transfers.

## Earlier reduction to two inequalities in 28 orbitals

[Proof](reduction28.pdf) · [source](reduction28.md) · [integer certificates](reduction28.json). Divide each maximum by the corresponding paired trial value. The largest ratio over all positive triples of sum fourteen equals the larger of the ratios for $(3,5,6)$ and $(4,5,5)$. If the largest ratio exceeds one, only these two triples can attain it. Thus proving the squared maxima are at most $168/13$ and $2268/143$ respectively would settle all 28-orbital inequalities. Both are now proved above.

The proof tests seven candidate triples. For $(3,4,7)$ it can use three separate eigenbases on the same six blocks of weights. Only one of the bases enters the eigenvalue-count split.

## How the 26-orbital proof works

Consider a triple with the largest ratio of maximum to paired trial. Using that ratio in the contraction matrices permits testing seven triples together. For four of them, a further spectral test uses the eigenbasis of the mean of two reductions. A stronger nearest-pair exclusion at $(3,5,5)$ and separate eigenvalue counts in three other cases lead to ten [integer certificates](sharp26.json). The exact argument and equality cases are in the [proof](sharp26.pdf).

## How the 24-orbital proof works

The [reduction](reduction24.pdf) and [mixed comparisons](mixedcuts24.pdf) show that the largest relative excess over the paired trial could only occur at $(3,4,5)$. The new [proof](sharp24.pdf) rules out a nonpaired maximizer even at the trial value.

A simultaneous overlap estimate gives three bounds on two-form creation. Apply them to Gram matrices of contractions of the individual factors and their product. Together with the reductions, this yields twelve positive semidefinite matrices. An integer certificate would then give a nonnegative quantity, yet its constant term and all 38 coefficients on nonnegative weights are strictly negative. This also gives equality cases in the four comparison problems.

## Earlier reduction to one inequality

[Comparison proof](reduction24.pdf) · [source](reduction24.md) · [exact certificate](verifyreduction.py) · [determinant tests](checkreduction.py). The earlier bounds were:

| Half-degrees | Paired trial | Bound in that paper | [Previous bound](https://github.com/DelicateNorman/pc-90157/tree/ebe97fda20f2dcfc37e4c77b7c15ccb93f8bfefb) |
|---|---|---|---|
| $(3,3,6)$ | $84/11$ | $<63/8$ | $<8.3$ |
| $(2,3,7)$ | $60/11$ | $<5.5345$ | $<5.675$ |
| $(2,4,6)$ | $70/11$ | $<6.72$ | $<6.817$ |

## Earlier result for uniform occupations of six-forms

[Constrained theorem](uniform6.pdf) · [source](uniform6.md) · [checks](uniform6.py). In $2m$ orbitals for $m\ge12$, if a unit six-form $X$ has one-body matrix $(3/m)I$, then

$$
\|X^2\|^2\le\frac{20(m-3)(m-4)(m-5)}{m(m-1)(m-2)}.
$$

Only paired powers give equality. This concerns the diagonal product with a uniform one-body matrix; it does not assume uniformity for unrestricted optimizers.

## Earlier phase test and bounds in 24 orbitals

[Proof](phases.pdf) · [source](phases.md) · [exact arithmetic](verifyphases.py) · [independent examples](checkphases.py). For a unit eight-form, a cubic modulus at least $193/200$ of the paired maximum forces squared overlap greater than $47/50$ with some paired fourth power. The proof varies the phases of the twelve pairs. An estimate on a bilinear form in 22 orbitals gives a stronger bound through dimension 23.

| Half-degrees | Paired trial | Upper bound in the phase paper | [Preceding version](https://github.com/DelicateNorman/pc-90157/tree/a93f827796d53f920ff53637f0bab7b42788b69b) |
|---|---|---|---|
| $(3,4,5)$ | $98/11$ | $\le31028417/3036000$ | $\le980441/93150$ |
| $(3,3,6)$ | $84/11$ | $<8.3$ | $<8.45$ |
| $(2,5,5)$ | $147/22$ | $<7.27$ | $<7.4$ |
| $(2,3,7)$ | $60/11$ | $<5.675$ | $<5.7241$ |
| $(2,4,6)$ | $70/11$ | $<6.817$ | $<6.9186$ |

These are bounds on the **squared** maxima, not sharp values.

## Occupations of four-forms and eight-fermion states

[Quantitative theorem](occupation.pdf) · [source](occupation.md) · [symbolic checks](occupation.py) · [complex determinant examples](checkocc.py). For $m\ge12$ let $F_m=6(m-2)(m-3)/(m(m-1))$ and $\kappa=(3m-14)/(2(m-1))$. With one-body matrices at particle-number trace, every complex unit four-form satisfies

$$
F_m-\|X^2\|^2\ge\kappa\|\rho_X-(2/m)I\|_{\rm HS}^2.
$$

Equality holds precisely at paired powers. A determinant forces the best coefficient to be at most $3(m-3)/(2(m-1))$, so the limiting coefficient $3/2$ is optimal. The note also treats two distinct inputs. If the four-particle reduction of a unit eight-fermion state has largest eigenvalue $\lambda$ at trace $70$, the sum of squared deviations of its one-body occupations from $4/m$ is at most $(4/\kappa+4/\lambda)(F_m-\lambda)$. This last estimate concerns occupations, not state distance.

## Earlier reduction to two cuts

[Comparisons and improved bounds](mixedcuts24.pdf) · [source](mixedcuts24.md) · [subdivision](bands24.py) · [independent replay](replay24.py) · [determinant checks](checkmixed24.py). Write $E_{abc}$ for the maximum squared volume divided by the paired trial, minus one. With the [ten-form comparison](ten24.pdf), the two new inequalities yield

$$
E_{237}\le\frac{105}{223}E_{336},\qquad
E_{246}\le\frac{90E_{336}+105E_{345}}{322},\qquad
E_{255}\le\frac{20}{33}E_{345}.
$$

Any largest positive relative violation in 24 orbitals must occur at $(3,3,6)$ or $(3,4,5)$. Sharp values for those two would imply sharpness with paired equality in the three cases on the left. The nonlinear forms of the new comparisons and the [previous stability bounds](https://github.com/DelicateNorman/pc-90157/tree/7ea9fc8f6f6b8f717838f7893859bd5ae58ed61b) give

| Half-degrees | Paired trial | Bound in that paper | Projection bound |
|---|---|---|---|
| $(2,3,7)$ | $60/11$ | $<5.7241$ | $\le 19380/3289$ |
| $(2,4,6)$ | $70/11$ | $<6.9186$ | $\le 19950/2783$ |

## Earlier stability and bounds in 24 orbitals

[Stability proof](stability24.pdf) · [source](stability24.md) · [exact arithmetic](verify345.py) · [projection checks](check345.py). Let $c$ be the modulus of the cubic on a unit eight-form divided by the paired maximum, and $P$ its squared overlap with the nearest paired fourth power. If $c\ge39/40$, then $P>24/25$ and $1-P\le(20/13)(1-c)$.

| Half-degrees | Paired trial | Bound in that paper | Previous bound |
|---|---|---|---|
| $(3,4,5)$ | $98/11$ | $\le 980441/93150$ | $\le8330/759$ |
| $(2,5,5)$ | $147/22$ | $<37/5$ | $<7.5931$ |
| $(3,3,6)$ | $84/11$ | $<169/20$ | $<103/12$ |

The three upper bounds use stability, a bilinear estimate in 22 orbitals and an average in 23 orbitals. The latter two also use the comparison and contraction methods of the [preceding version](https://github.com/DelicateNorman/pc-90157/tree/0ca40583a5038e70958732d1e9d54398d4bd14df).

## How the 22-orbital cases fit together

[New paper PDF](sharp22.pdf) · [source](sharp22.md). Divide each maximum by its paired trial value. The [previous paper](compare22.pdf) ([source](compare22.md), [checks](compare22.py), [pin](https://github.com/DelicateNorman/pc-90157/tree/f456c0af0bbc6805dd5ff22d18dd0575b62912a8)) implies the ratio for $(3,3,5)$ never exceeds that for $(3,4,4)$. It also provides two preliminary dimension bounds used in the new argument.

Compare the ratios for $(3,4,4)$ and $(2,4,5)$. In either order we prove the larger ratio is one. Both arguments then apply, including the equality statements. The comparison paper gives $(3,3,5)$, which in turn supplies the transfer needed for $(2,3,6)$. These steps and all four equality classifications are unconditional.

## The balanced cut in 24 orbitals

[Three eight-forms](balanced24.pdf) uses the balanced reduction and the moment identities from the [22-orbital version](https://github.com/DelicateNorman/pc-90157/tree/9945ebe1e380984680071d9d77803fde9769011d). At a nonpaired maximum the two-particle eigenvalues would be below $21/8$, allowing a single tangent inequality. This covers eight of sixteen particles at trace $12870$.

## Earlier bound for two six-forms in 24 orbitals

[One-orbital projection PDF](upper24.pdf) · [source](upper24.md) · [rational certificate](verify336.py). The maximum squared volume for $(3,3,6)$ lies in $[84/11,103/12)$. This improves on the dimension bound $24276/2783$ available from the [preceding version](https://github.com/DelicateNorman/pc-90157/tree/d4b98eb6ba60b36cafee8bd5e1474fb8c47ac698). It applies to six of twelve or six of eighteen particles in 24 orbitals. The upper endpoint is **not** the conjectured sharp value. The projection estimate (2) keeps one orbital fixed. Equation (3) gives an occupation constraint for two-particle eigenvectors of any unit even form.

## Earlier comparison for two ten-forms in 24 orbitals

[Comparison PDF](ten24.pdf) · [source](ten24.md) · [rational certificate](verify255.py) · [determinant examples](check255.py). For $R=F_{255}/(147/22)$ and $Q=F_{345}/(98/11)$ the comparison is

$$
Q\ge R(21R-1)/(8R+12).
$$

Equality requires $R=Q=1$, and in that case all maximizing $(2,5,5)$ triples are paired. The sharp result for $(3,4,5)$ now settles $(2,5,5)$ too. The earlier comparison by itself gave $147/22\le F_{255}<7.5931$. The previous projection bound was $12103/1518$. The earlier comparison alone did not establish sharpness. The proof combines a projection on two copies of a ten-form with contractions of its reductions. See also the [preceding pin](https://github.com/DelicateNorman/pc-90157/tree/c1294a08174526abd5658ea7388e0aceb3b7fcac).

## Reading order

Read the papers in table order. The twelve-orbital proof covers the sign exception in the four-form estimate. The sixteen-orbital proof uses the four-form result and supplies the determinant identity used later. The balanced proof uses two bounds on a purity. The mixed proof uses the balanced result, a matrix trace inequality and an exact two-variable polynomial check. For example its cuts retaining four of ten, four of twelve and six of fourteen have traces 210, 495 and 3003 respectively.

The first twenty-orbital paper builds on the balanced proof and the paired-level decomposition. A nearest-overlap exclusion and two simultaneous weighted removal estimates bound a residual sum over all 190 eigenvectors. It treats six of twelve and six of fourteen fermions at traces 924 and 3003. All the preceding papers are retained from the [eighteen-orbital version](https://github.com/DelicateNorman/pc-90157/tree/401c13ea5a8e85de5c7e21ca47eac34f09631554).

The last two twenty-orbital papers both use the $(3,3,4)$ theorem in the [preceding version](https://github.com/DelicateNorman/pc-90157/tree/b83539ac60621a0cf5f5fd65fa4b1ace204cb447). In $(2,4,4)$ the same sum over contractions is computed in two different bases. In $(2,3,5)$ the degrees differ, and a bound on the weighted sum of complementary occupations gives the required estimate.

[Work log](log.md) · [Outputs](checks.txt) · [Selected research operations and tool excerpts](trace/actions.jsonl)

## Verification

No official checker. Use CPython 3.12.3 with assertions enabled, working in this directory.

For the **threshold-two theorem in every order**:

```sh
g++ -std=c++20 -O3 verifystencil.cpp -o verifystencil
./verifystencil
g++ -std=c++20 -O3 replaystencil.cpp -o replaystencil
./replaystencil
python3 -B auditstencil.py
```

Use GNU g++ (tested with 13.3.0) with signed 128-bit integer support and assertions enabled. The first two computations each verify the full box inequality; no data files are required. Floating-point weights are suggestions only. The programs round them to integers and check bounds with outward error allowances. The respective counts were 198,089 and 244,816 leaves at depth at most 22. Coverage does not depend on identical subdivision choices. The supplementary exact vertex tests use Python 3.10 or later and python-flint 0.9.0.

For the **convolution theorem**:

```sh
python3 -B checkconvolution.py
python3 -B replayconvolution.py
python3 -B ballconvolution.py
```

Use Python 3.10 or later with assertions enabled. The first script uses the standard library and checks the Taylor bounds, Laurent inverse and finite path estimates. The other two use python-flint 0.9.0. The replay tests the matrix transformation, recovers the original identity at small orders and rejects alterations. The examples check five large orders with 320-bit real balls and exact rational cut parameters. Only the printed values are rounded. These examples are supplemental; the theorem uses analytic bounds.

For the **midpoint theorem**, the following checks are supplemental:

```sh
python3 -B checkmidpoint.py
python3 -B stringmidpoint.py
```

Use Python 3.10 or later with assertions enabled. The first script uses the standard library. It solves both scaled and unscaled equations, reconstructs the identity using positive transfer columns, checks intermediate parameters and rejects modified coefficients and a reversed terminal sign. The second uses python-flint 0.9.0 to solve independently for the value in the two string bases. Its outside case fails a sign test only; it is not a counterexample.

For **thirty fermions**, keep thirty.jsonl.gz compressed:

```sh
python3 -B verifythirty.py
python3 -B replaythirty.py
python3 -B checkthirty.py
python3 -B projectthirty.py
```

Use Python 3.10 or later with assertions enabled in this directory. Keep verifytwelve28.py, replaytwelve28.py, verifyjointbound28.py, verifyextend26.py and verifyrange26.py for imports. The standard library suffices; gmpy2 is optional. Both reconstructions check all 488 records, with 344,040 multipliers, 143,472 strict signs and 45,994 cancellations.

For the **joint 28-fermion comparison**, keep jointbound28.jsonl.gz compressed:

```sh
python3 -B verifyjointbound28.py
python3 -B replayjointbound28.py
python3 -B checkjointbound28.py
python3 -B projectjointbound28.py
```

Use Python 3.10 or later with assertions enabled in this directory. Keep verifytwelve28.py, replaytwelve28.py, verifyextend26.py and verifyrange26.py for imports. The standard library suffices; gmpy2 is optional. The 56 records contain 39,256 multipliers. The controls include disjoint determinants and omissions of every individual cut.

For **26 fermions through 1000 orbitals and the global comparison**, keep extend26.jsonl.gz compressed:

```sh
python3 -B verifyextend26.py
python3 -B replayextend26.py
python3 -B checkextend26.py
python3 -B projectextend26.py
```

Run from this directory with Python 3.10 or later and assertions enabled. Keep verifyrange26.py, replayrange26.py, checktwelve28.py, verifytwelve28.py and replaytwelve28.py in the same directory for imports. The standard library suffices; the second verifier can use gmpy2. The 195 records give 142,935 multipliers, 62,790 strict signs and 19,305 cancellations.

For **all even cuts of 26 and 28 through 630 orbitals**, keep range26.jsonl.gz, range28-6.jsonl.gz and range28-7.jsonl.gz compressed:

```sh
python3 -B verifyrange26.py
python3 -B replayrange26.py
python3 -B verifyrange28.py
python3 -B replayrange28.py
python3 -B checkrange.py
python3 -B projectrange.py
```

Run from this directory with Python 3.10 or later and assertions enabled. The standard library suffices, with optional gmpy2 in the replays. Keep the six Python scripts from the 352-orbital result for 28 below in the same directory: the new verifiers reuse the two earlier row constructions. The extension checks 417 records with 237,383 multipliers, 108,113 strict signs and 32,843 zero coefficients.

For **all even cuts of 28 through 352 orbitals**, keep both twelve28.jsonl.gz and diag28.jsonl.gz compressed:

```sh
python3 -B verifytwelve28.py
python3 -B replaytwelve28.py
python3 -B checktwelve28.py
python3 -B verifydiag28.py
python3 -B replaydiag28.py
python3 -B checkdiag28.py
```

Python 3.10 or later with assertions enabled and optional gmpy2 for the replays. The two calculations together have 298 certificates, 148,220 multipliers, 70,529 strict signs and 20,932 zero coefficients. Supplementary tests include both sets of rows on paired trial spectra.

For **ten out of 28**, leave ten28.jsonl.gz compressed:

```sh
python3 -B verifyten28.py
python3 -B replayten28.py
python3 -B checkten28.py
```

Python 3.10 or later with assertions enabled and optional gmpy2 for replayten28.py. Expect 291 records, 182,958 multipliers, 67,647 positivity checks, 26,501 zero coefficients and 6,075 rejections of altered inputs.

For **eight out of 28**, leave band410.jsonl.gz compressed and retain the earlier wide8.json:

```sh
python3 -B verifyband410.py
python3 -B replayband410.py
python3 -B checkband410.py
python3 -B pivot410.py
python3 -B replaypivot410.py
```

Python 3.12 with assertions enabled, SymPy 1.14 for pivot410.py and optional gmpy2 for replayband410.py. The two finite verifiers check 99,506 multipliers, 34,553 signs and 14,216 zero coefficients. The scalar programs check 319 identities and two proofs for the infinite interval.

For **twelve out of 26**, leave cuts67.jsonl.gz compressed:

```sh
python3 -B verifycuts67.py
python3 -B replaycuts67.py
python3 -B checkcuts67.py
```

Python 3.10 or later with assertions enabled, optional gmpy2 for the replay. Expect 153 records with 96,603 multipliers, 33,690 positivity checks, 14,081 zero coefficients, and 3,240 rejections of altered inputs.

For **ten out of 26**, keep steps58.jsonl.gz and tail58.json.gz compressed:

```sh
python3 -B verifysteps58.py
python3 -B replaysteps58.py
python3 -B checksteps58.py
python3 -B verifytail58.py
python3 -B replaytail58.py
python3 -B checktail58.py
```

Python 3.12, python-flint 0.9.0, SymPy 1.14.0, NumPy and optional gmpy2. The finite checks give 216,576 multipliers, 74,064 signs and 31,508 zero coefficients. For the unbounded range expect 199 polynomials, 7,744 coefficient matrices and 84 cancellations, plus 16,800 replay checks.

For **the middle cut of 24 in the unbounded interval**, use the following scripts alongside the middle66 scripts, leaving both sets of data compressed:

```sh
python3 -B verifyexact66.py
python3 -B replayexact66.py
python3 -B checkexact66.py
```

Python 3.12, python-flint 0.9.0 and optional gmpy2 2.3.2. The 116 polynomials have degree at most 72. Expect 33 polynomial identities, 2,572 positive definite coefficient matrices, 4,389 independent replay coordinates, five paired tests, 25 explicit spectra and 132 rejections.

For **the middle cut of 24 fermions**, keep middle66.json.gz compressed and run:

```sh
python3 -B verifymiddle66.py
python3 -B replaymiddle66.py
python3 -B checkmiddle66.py
```

Python 3.12, python-flint 0.9.0 and optional gmpy2 2.3.2 for faster replay. Seven intervals use 812 multiplier polynomials. Expect 17,447 positive coefficient matrices, 231 zero polynomial coordinates, 31,416 replay coefficients, 385 rejections of altered inputs, paired spectrum and projection tests. The controls check the sharper displayed decimal by integer comparison.

For **ten or fourteen out of 24**, keep steps57.jsonl.gz compressed and run:

```sh
python3 -B verifysteps57.py
python3 -B replaysteps57.py
python3 -B checksteps57.py
```

Standard library with optional gmpy2 for speed. Expect 623 records, 358,848 multipliers, 121,485 strict signs and 51,086 zero coefficients. The controls include 1,869 moves, 6,853 high-precision checks and 12,677 rejections.

For **22 fermions in all dimensions**, combine the preceding finite and lower-cut theorems with the following checks for $m\ge651$ (leave the data compressed):

```sh
python3 -B verifyclose56.py
python3 -B replayclose56.py
python3 -B checkclose56.py
```

Python 3.12, python-flint 0.9.0 and SymPy 1.14.0; optional gmpy2 2.3.2 for replay speed. Expect 404 polynomial multipliers, 20,562 coefficient matrices and 162 symbolic identities. The replay checks 38,880 coefficients and 23,048 difference matrices. The controls check the spectral margins, four rank polynomials, 48 moves and 88 rejections.

For **the previous 22-particle comparison**, keep cut56.jsonl.gz compressed and run:

```sh
python3 -B verifycut56.py
python3 -B replaycut56.py
python3 -B checkcut56.py
```

Standard library, optional gmpy2 for the replay. Expect 623 exact and 27 weighted records, 386,154 multipliers, 128,754 positive minors or scalars and 52,054 zero coefficients. The independent calculation also checks every projection step through 20,000 orbitals and the limiting factor. The controls include 2,600 moves, 6,853 decimal tests and 12,719 rejections.

For **eight out of 22, 24 and 26**, use the components referenced in the paper and run:

```sh
python3 -B verifyband789.py
python3 -B replayband789.py
python3 -B checkband789.py
python3 -B uniform789.py
python3 -B checkuniform789.py
```

Keep band789.jsonl.gz compressed. The first three use the standard library with optional gmpy2 acceleration in the second and third. The fourth imports verifystrip67.py and uses python-flint 0.9.0. The last uses SymPy 1.14. Expect 747 cases, 457,749 integer multipliers, 155,442 strict signs and 61,788 zero coefficients. Supplemental checks include 8,217 high precision tests and 15,240 rejections. The two rigidity intervals use 338 strict polynomial signs; the alternate calculation uses 33 determinant differences on each.

For **the exact result on twenty fermions**, use the earlier components in the proof (including the finite range below) and run:

```sh
python3 -B verifystrip67.py
python3 -B replaystrip67.py
python3 -B checkstrip67.py
```

Keep strip67.json.gz compressed and include wide8.json and replaywide8.py. Use python-flint 0.9.0 for symbolic verification and controls. The independent transfer replay uses the standard library with optional gmpy2. Expect 400 integer polynomials, 15,294 coefficient matrices and 154 rational identities. The replay uses 402 interpolation nodes, 30,954 coordinate tests and 16,875 forward difference matrices. Supplemental tests include 108 rejections.

For **the earlier finite and approximate bounds on twenty fermions**, keep the data compressed and run:

```sh
python3 -B verifytwenty46.py
python3 -B replaytwenty46.py
python3 -B checktwenty46.py
```

Use Python 3.12, standard library (optional gmpy2 to accelerate the replay). Expect 709 records, 407,675 integer multipliers, 133,292 strict signs and 53,884 zero coefficients. The second verifier iterates the one-orbital bound directly through 41,136 orbitals and checks the limit. Supplementary checks include 7,700 high precision tests and 14,228 rejections. The four-page proof specifies the prior results used.

For **ten particles out of twenty**, keep the data compressed:

```sh
python3 -B verify55.py
python3 -B replay55.py
python3 -B check55.py
```

Use SymPy 1.14 for the first and third commands. The transfer replay is standard library only. Expect 451 cases, 81,631 integer multipliers, 37,433 strict signs and 13,530 zero coefficients. The polynomial check gives degrees 33, 37 and 51 for the common denominator, cleared rows and multipliers; the replay checks 99 nodes and 875 positive differences. Controls include 3,608 high-precision tests, 3,317 rejections and direct complex examples. See the earlier results below for the cited ingredients.

For **equality and the larger uniform range**:

```sh
python3 -B verifyridge.py
python3 -B replayridge.py
python3 -B checkridge.py
```

Run next to the included modules and data. The second command uses SymPy 1.14; the first and third use the standard library. The integer calculation checks 1,200 and 7,225 determinant coefficients and 4,488 reverse signs. The symbolic calculation uses a different basis and checks 1,128, 6,975 and 4,288 nonzero shifted terms. Both check six additional cases (4,274 multipliers, 1,850 strict signs, 574 zero coefficients). Ancillary checks include 50 exact systems, 90 intermediate systems, complex examples and 66 rejections. The uniform theorem is analytic. The finite results also use the earlier proofs and checks below.

For **eight particles through 100 orbitals**, leave the data compressed:

```sh
python3 -B verifyband8.py
python3 -B replayband8.py
python3 -B checkband8.py
```

The first uses only the standard library. The other two optionally use gmpy2 (tested at 2.3.2); the alternate verifier falls back to fractions.Fraction. Expect 270 pairs, 201,392 integer multipliers, 88,262 positive minors including scalar signs and 25,765 zero coefficients in each calculation, 4,458 moves and 3,338 rejections. The proof also uses the earlier results, in particular the 25 central cases and the six-particle theorem.

For **the eight-particle central line and quadrants**:

```sh
python3 -B verifywide8.py
python3 -B replaywide8.py
python3 -B verifycentral8.py
python3 -B replaycentral8.py
python3 -B checkcentral8.py
```

The first command uses SymPy 1.14; the rest use the standard library and included code. Expect nine equations over two indeterminates and 23 translations, 14,706 nodes and 78,522 Newton coefficients, 16 altered fractions rejected; 25 central cases, 6,422 multipliers, 3,647 strict signs and 1,175 zero coefficients. Supplementary tests include 4,591 excess counts, 275 high-precision comparisons and 375 rejections. For the earlier six-particle ingredients see the next commands.

For **the six-particle theorem in every even dimension** (Python 3.10+, standard library, leave the data compressed):

```sh
python3 -B verifyspectrum.py
python3 -B replayspectrum.py
python3 -B checkspectrum.py
```

Expect 64 records, 44,540 integer multipliers, 18,684 strict signs and 5,598 zero coefficients. The independent replay uses forward products and checks all 12,700 possible excess counts of at least two within the trace bound. The controls test complex eigenvectors and Gaussian moments, the partition into 231 and 64 cases, 704 high-precision inequalities and 862 rejections. For the preceding reduction use the 231-case and quadrant checks below.

For **the weighted bound on all 64 gaps** (Python 3.10+, standard library):

```sh
python3 -B verify64.py
python3 -B replay64.py
python3 -B check64.py
```

Expect 64 records (19 sharp), 44,412 multipliers, 18,556 sign tests, 5,598 coefficients, 704 high-precision tests and 788 rejections. Leave the data compressed.

For **the 231 additional six-particle cases** (Python 3.10+, standard library, keep assertions enabled and leave the data compressed):

```sh
python3 -B verify231.py
python3 -B replay231.py
python3 -B check231.py
```

The first two checks give 155,674 multipliers, 62,509 strict signs and 18,095 zero coefficients. The last lists 64 gaps, tests 2,541 inequalities in 80-digit arithmetic and checks 2,365 rejections. The main verification uses exact arithmetic.

For **the arbitrary-order argument and the six-particle quadrants**:

```sh
python3 -B verifywide.py
python3 -B replaywide.py
python3 -B checkwide.py
```

The first command uses SymPy 1.14.0 to derive and check the rational functions in (8) of wide.pdf. The other two use the standard library and included files. Expect 3,403 nodes, 11,976 Newton coefficients, twelve altered fractions rejected, ten direct exterior examples, 27 norm checks and 27 exact dual solves. The finite tests of Theorem 1 are supplementary.

For **all even cuts of eighteen fermions**:

```sh
python3 -B verify45.py
python3 -B replay45.py
python3 -B check45.py
```

Run from the repository with assertions enabled. The first uses SymPy 1.14.0 for the polynomial calculation and fractions for 292 finite certificates. The second and third use the standard library. Expect 154 independent interpolation nodes, 5,457 Newton coefficients and 353 rejected mutations. The last command tests the complementary occupation estimate, sixth-order cross term and 3,212 threshold margins. The numerical checks supplement the rational ones.

For **the six-particle cut of eighteen fermions**:

```sh
python3 -B verify36.py
python3 -B replay36.py
python3 -B check36.py
```

The first command uses SymPy 1.14.0. Check 57 polynomial multipliers and two lists of 79 integers. The second and third use the standard library and included code. Expect 154 interpolation nodes, 4,606 Newton coefficients, 215 perturbations rejected, two independent decimal checks of the rational hypotheses and three direct exterior controls.

For **fourteen and sixteen fermions in arbitrary even dimension**:

```sh
python3 -B verify16.py
python3 -B replay16.py
python3 -B check16.py
```

The first command uses SymPy 1.14.0 and checks 83 polynomial identities and 6,161 signs by exact arithmetic. The other two require only Python and files here. The transfer replay verifies 140 dimensions per identity and rejects 223 damaged certificates. The direct controls use ten exterior products over the Gaussian integers, with rational normalization. Keep assertions enabled.

For **two six-forms and all cuts of twelve fermions**:

```sh
python3 -B verifysixall.py
python3 -B replaysixall.py
python3 -B checksixall.py
```

The proof gives all ten coefficients explicitly. The first program uses SymPy 1.14.0 to check their signs and exact polynomial cancellation. The other two use the standard library and included files. Expect 28 independent recoveries of the multipliers, 280 perturbed coefficients rejected and seven exterior-product controls. The last program imports the paired generator in checkfourall.py.

For **four-particle reductions in every even dimension**:

```sh
python3 -B verifyfourall.py
python3 -B buildfourall.py
python3 -B replayfourall.py
python3 -B checkfourall.py
```

The first two use SymPy 1.14.0. The verifier clears the rational coefficients and checks all 17 bivariate identities and all positivity tests. The builder independently recovers the data from 190 linear systems and interpolation; if the file exists, it checks all 1,627 monomials against it. The last two use the standard library and included modules. The replay uses transfer weights on a triangle of 1,176 nodes and 9,842 finite difference coefficients for positivity. It also checks 32 damaged values. The last program tests complex exterior products on paired, nonpaired and stationary inputs, including two different four-forms.

For **four and six-forms in every even dimension**:

```sh
python3 -B verifyfour6.py
python3 -B replayfour6.py
python3 -B checkfour6.py
```

The first uses SymPy 1.14.0 to verify 276 positive scalar coefficients, 620 positive leading minors, the exceptional zero entries and all 32 identities in the dimension variable. The second uses standard-library fractions and alternate transfer coordinates at all 123 integers from 7 through 129, and checks 909 altered inputs. The third uses the included integer and split modules for direct tests of complex exterior products, projections and the paired spectrum.

For **all even cuts in 54 orbitals**, use the weighted comparison and variance tests below, then:

```sh
python3 -B tangent54.py
python3 -B checktangent54.py
```

The first verifies both required JSON files with the standard library. Expect 36 direct and 206 quadratic leaves, then 203 terms, 35 cubics, 83 weight columns and floor 646. The independent checks require SymPy 1.14.0 and include the phase intervals, 1,854 quadratic forms, 630 strings, direct inversion of 57 systems, complementary reconstruction and 266 damaged inputs or rows.

For the **variance argument at (5,11,11)**, after the weighted comparison:

```sh
python3 -B variance54.py
python3 -B checkvariance54.py
```

The first uses only the standard library. Expect 86 terms, 10 cubics, 29 weight columns, and floor 1037. The second uses SymPy 1.14.0 to cross-check the new and preceding lists, including 38 systems by inversion. Its controls include 83 sign or pivot errors, 10 cubic errors, a false final bound and four invalid row choices.

For the **54-orbital weighted comparison**:

```sh
python3 -B verify54.py
python3 -B replay54.py
python3 -B check54.py
```

Use the complete checkout. The first checks the 46 integer certificates and spectral parameters using standard-library fractions. It prints the subdivision counts and linear margins, followed by:

```text
27 46 5666 1385 2474 618472
```

The next two also need SymPy 1.14.0. The replay uses complementary reductions to recover the second moment, with the occupation identities in the proof, and checks all 2,474 weight columns modulo block constants. The controls include 513 direct linear system inversions, both signs of the correction across the eigenvalue threshold, paired reductions and damaged inputs. The summary columns have the same meanings as below.

For **all cuts in 50 and 52 orbitals**:

```sh
python3 -B verify52.py
python3 -B replay52.py
python3 -B check52.py
```

Use the full checkout of this version. The first command checks the integer lists and [spectral bounds](mean52.py) with standard-library fractions, including the table of leaves and margins. Summary lines:

```text
25 39 4496 1140 1937 40083
26 42 4986 1245 2159 227592
```

The next two also need SymPy 1.14.0. They compare all 4,096 weight columns modulo block constants, check the subdivision, repeated-position bound and 741 linear systems independently, and exercise paired reductions and damaged certificates. The columns of the summary lines have the same meanings as below.

For **all cuts in 48 orbitals**:

```sh
python3 -B verify48.py
python3 -B replay48.py
python3 -B check48.py
```

The first checks the certificates and the [mean spectrum bounds](mean48.py) with standard-library fractions. It reports the phase subdivision and gap checks from the paper, then:

```text
24 35 3975 1025 1683 425405
```

The next two also use SymPy 1.14.0. One compares all 1,683 weight columns modulo block constants by an independent reconstruction; the other checks the phase bounds with different boxes, verifies 114 affine estimates by direct matrix inversion and exercises the paired and damaged inputs. The counts in the summary line have the same meanings as below.

For **44 and 46 orbitals**:

```sh
python3 -B verify46.py
python3 -B replay46.py
python3 -B check46.py
```

The first uses standard-library fractions and cross46.json. The next two also use SymPy 1.14.0. The independent reconstruction checks all 2,713 weight columns up to block constants. The last script checks the polynomial inequalities on whole intervals, exterior cubes, paired controls and damaged certificates. For the 60 lists with 6,519 terms and 1,725 cubic cancellations, the first script reports:

```text
22 29 3071 815 1270 733435
23 31 3448 910 1443 43550
```

The columns have the same meanings as below. Keep assertions enabled.

For **all cuts from 30 through 42 orbitals**:

```sh
python3 -B verifycross.py
python3 -B replaycross.py
python3 -B checkcross.py
```

The first uses standard-library fractions and the integer data in cross42.json. Its columns are half the orbital dimension, number of triples, terms, cubic cancellations, block weights, and the scaled minimum sign margin in the paper. The second (SymPy 1.14.0) checks the 4,704 weight columns modulo block normalization by an independent reconstruction. The third (standard library) builds rectangular operators on complex examples, checks paired reductions and tests sign, pivot, coefficient and final-bound errors. Clarabel 0.11.1 was used only to find multipliers. No solver is required to check the proofs.

For the **earlier 30-orbital comparison**:

```sh
python3 -B verifyweight30.py
python3 -B replayweight30.py
python3 -B checkweight30.py
```

The first (standard library) checks overlap and norm constants, rational pivots, 11 integer certificates, 310 exact cubic cancellations and 11 strictly negative bounds. The second (SymPy 1.14.0) uses polynomial division and complementary strings to reconstruct all 374 weight columns modulo block normalization. The third (standard library) checks ordered complex traces, norming with spectators, paired counts and 1,145 deliberate errors. The search used Clarabel 0.11.1. Only the exact sign calculations are needed for the proof.

For the **last 28-orbital cut**:

```sh
python3 -B verifyjoint28.py
python3 -B replayjoint28.py
python3 -B checkjoint28.py
```

The first uses only the standard library. It checks the overlap constants, the signs and matrices in the 88-term certificate, cancellation of all 35 cubics and a strict negative upper bound on six blocks of 42 weights in total. The second (SymPy 1.14.0) uses formal polynomial division, string inversion and alternating kernel projection; it compares all columns up to normalization of each block. The third (standard library) tests noncommuting complex products, all six norming orders, paired values and 119 deliberate errors. Clarabel 0.11.1 was used in discovery only.

For the **one-orbital descent**:

    python3 -B checkdescent.py

This standard-library check covers the values, traces, polarization, the two orientations of the lift and a prescribed orbital with a rotated partner. The proof is analytic.

For the **balanced case in 72 orbitals** the required data are in balanced72.json:

    python3 -B verifycap72.py
    python3 -B verifybalanced72.py
    python3 -B boxesbalanced72.py
    python3 -B checkbalanced72.py
    python3 -B replaycap72.py
    python3 -B replaybalanced72.py
    python3 -B intervals72.py

The first three check the prefix bound, ten direction recursions, the mixed inequality, 1179 rational systems and the joint projection estimate over 9076 rectangles. The coefficient checks reject 14148 mutations. The fourth tests the paired trial and complex identities with unequal weights. The last three give independent checks by vertex enumeration, alternating projectors on strings and fixed-point interval arithmetic (15994 rectangles). Only replaycap72.py and replaybalanced72.py require SymPy 1.14.0; the other five use the standard library and included modules.

For the **balanced case in 66 orbitals**:

    python3 -B verifybalanced66.py
    python3 -B replaybalanced66.py
    python3 -B checkbalanced66.py

The first checks the mixed inequality on 23 string components, eight removal recursions, eight scalar tests and 88 rational identities. It rejects 968 altered coefficients. The second requires SymPy 1.14.0, recovers all coefficients via the alternating projector, and checks the full quartics by real root isolation. The third tests the transfers, primitive double contraction and paired trial on exact data. The first and third use only the standard library and the included modules.

For the **balanced case in 60 orbitals**:

    python3 -B verifybalanced60.py
    python3 -B replaybalanced60.py
    python3 -B checkbalanced60.py

The first checks 33 rational identities, five recursions and six scalar inequalities, and rejects 330 perturbations. The second reconstructs the coefficients in different coordinates and uses SymPy 1.14.0 for independent root checks of the full quartics. The third tests the fourth projection, unequal pair weights, complex signs and trial purities. Only the second requires a third-party library.

For the **balanced case in 54 orbitals**:

    python3 -B verifybalanced54.py
    python3 -B replaybalanced54.py
    python3 -B checkbalanced54.py

The first checks the recursions, four exact identities and thirty-six perturbations. The second uses SymPy 1.14.0 to reconstruct the coefficients in different coordinates and verify the interpolation and sphere factors. The third tests the operator identities on complex forms, including a nonzero projection onto the first lift space, and independently integrates the sphere averages by collecting monomials. The first and third require only the standard library.

For the **balanced cases in 42 and 48 orbitals**:

    python3 -B verifybalanced48.py
    python3 -B replaybalanced48.py
    python3 -B checkbalanced48.py

The first checks the forward and backward recursions, solves four small rational systems and rejects thirty changes. The second independently reconstructs all coefficients using the two-copy strings, and checks the interpolation and curvature with SymPy 1.14.0. The third tests the crossed contractions, complex sphere averages, eigenvector projections and paired purities. The first and third require only the standard library.

For the **balanced cases through 36 orbitals**:

    python3 -B verifybalanced36.py
    python3 -B replaybalanced36.py
    python3 -B checkbalanced36.py

The first verifies the identities on affine bases and rejects twenty changes to the constants. The second (SymPy 1.14.0) derives the fifteen coefficients from two-copy coordinates and the alternating projector. The third calculates the trial purities by counting and tests complex determinants. The first and third use only the standard library.

For the **seven sharp cases and two bounds in 28 orbitals**:

    python3 -B verifyupper28.py
    python3 -B replayupper28.py
    python3 -B checkupper28.py

The first checks sixteen integer lists and twelve scalar rows with exact fractions and interval subdivision. The second (SymPy 1.14.0) independently reconstructs 517 coefficients, checks the scalar rows by real root isolation and tests altered certificates. The third checks complex contractions, the trial spectra and the repeated-slot exclusion. The first and third require only the standard library. No numerical optimizer is needed.

For the **earlier 28-orbital reduction**:

    python3 -B verify28.py
    python3 -B replay28.py
    python3 -B check28.py

The first checks [eleven lists](reduction28.json) with exact arithmetic, including [ten scalar rows](scalar28.py). The second uses SymPy 1.14.0 for an independent reconstruction of 316 coordinates, root isolation and eleven mutation tests. The third checks complex examples, paired spectra and the high-degree cutoff. The first and third need only the standard library.

For the **sharp 26-orbital result**:

    python3 -B verifysharp26.py
    python3 -B replaysharp26.py
    python3 -B checksharp26.py

The first checks [sharp26.json](sharp26.json) with exact fractions, including the scalar inequalities via [scalar26.py](scalar26.py). The second (SymPy 1.14.0) compares all 282 coordinates under a different reconstruction, tests the scalar rows by real root isolation and rejects ten mutations. The last tests the paired values, complex cross terms and the cutoff for a sixteen-form. The first and third need only the standard library. No numerical optimizer is needed for verification.

For the **sharp 24-orbital result**:

    python3 -B verifysharp24.py
    python3 -B replaysharp24.py
    python3 -B checksharp24.py

The first checks the integer certificate [sharp24.txt](sharp24.txt) with exact fractions and the standard library. The second (SymPy 1.14.0) reconstructs all coefficients by triangular inversion, checks the level and overlap constants and tests eight corrupted certificates. The third (standard library) checks the complex cross term and the conjugations by determinant expansion. No numerical solver is required.

For the finite step (10)–(11) in the mixed paper use either of these exact implementations:

    python3 -B certificate.py
    python3 -B interpolation.py

The first uses SymPy 1.14.0 for the initial polynomial basis change, then integer bisection. It checks 237 terminal boxes with at most 18 bisections on a path. The second uses only the Python standard library. It computes the signs afresh with rational interpolation at a different degree, reversing the order of the cuts. It proves 165 boxes and excludes 117 others. Neither accepts on the basis of sample values alone.

For the reduction to one inequality and the constrained theorem use the standard library:

    python3 -B verifyreduction.py
    python3 -B checkreduction.py
    python3 -B uniform6.py

The first command solves the mixed trace certificate over the rationals, checks the six residuals and the 39, 34, 69 and 73 positive interval coefficients, then verifies the numerical consequences. The second checks the transfer formulas on sparse complex inputs and the paired mixed trace. The third checks the general six-form identity and the contraction used for equality.

For the phase test, the first script checks the moment, sine, tangent and spectral inequalities, the 148 coefficients of the six-form argument and the three numerical consequences. The second checks the sample moments by exact enumeration and the two-form identities by complex determinant arithmetic. Both use the standard library.

    python3 -B verifyphases.py
    python3 -B checkphases.py

The occupation bound has an analytic proof. The first script checks the signed moment substitution and endpoint polynomials in SymPy 1.14.0. The second script uses the standard library to check the complex variation in two directions, paired and determinant endpoints, and an eight-fermion example with two disjoint blocks.

    python3 -B occupation.py
    python3 -B checkocc.py

For the 24-orbital reduction, the first command checks the bivariate signs in 4 and 14 bands with SymPy 1.14.0. The second independently reconstructs coefficients from integer evaluations. The third checks the caps, cubic tests, complex moments and both transfer identities. The last two need only the standard library. As a negative control, replacing the final divisor 12 in the definition of K by 24 in either certificate should give an undecided box on the first band of either case.

    python3 -B bands24.py
    python3 -B replay24.py
    python3 -B checkmixed24.py

For the stability theorem and three upper bounds, the first program checks all constants, including the two revised scalar certificates (148 positive coefficients). The second checks the tilted-pair decomposition, the odd-dimensional overlap budget and the cubic normalization on exact examples. Both use only the standard library.

    python3 -B verify345.py
    python3 -B check345.py

For the 24-orbital comparison involving $(2,5,5)$, both commands use the standard library. The first checks the triangular system, the lift coefficients, both polynomial signs (93 coefficients) and the numerical upper bound. The second checks the contractions against direct transfers between two copies, and uses a polynomial spectral projector on a small example.

    python3 -B verify255.py
    python3 -B check255.py

For the additional $(3,3,6)$ upper bound, the first command checks the dimension factors, occupation floor, all 164 positive coefficients and both contradiction margins using only rational arithmetic and the standard library. The second is an optional numerical check on complex inputs (NumPy 2.5.5).

    python3 -B verify336.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B check336.py

For the balanced 24-orbital proof, the tangent comparison can be checked directly on paper. These additional checks use only the standard library:

    python3 -B balanced24.py

For the **sharp 22-orbital result**, use the following commands. The first checks 56 positive coefficients for (8), the mixed constants, gaps, and trace normalizations. The next two independently verify (14) with different subdivision orders, degrees and basis conversions. Only boxes22.py needs SymPy. The fourth checks exact determinant examples, including complex inputs and the paired equality blocks.

    python3 -B scalar22.py
    python3 -B boxes22.py
    python3 -B replay22.py
    python3 -B check22.py

For $(2,4,5)$ and $(2,3,6)$, boxes22.py checks 364 and 97 boxes. The standard-library replay proves 271 and 60 boxes and excludes 318 and 97 more respectively. Only the rational inequalities, not numerical searches or sample forms, are used for the proof.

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
