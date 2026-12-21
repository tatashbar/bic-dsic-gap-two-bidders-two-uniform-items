# Bayesian auctions earn strictly more than dominant-strategy auctions for two bidders and two uniform items: a certified gap

Tohid Atashbar. Version 1.5, December 2026. Preliminary draft; not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24637319 (all versions). Version 1.5: https://doi.org/10.5281/zenodo.24789767 . Version 1.4: https://doi.org/10.5281/zenodo.24765351 . Version 1.3: https://doi.org/10.5281/zenodo.24693936 . Version 1.2: https://doi.org/10.5281/zenodo.24671955 . Version 1.1: https://doi.org/10.5281/zenodo.24639754 . Version 1.0: https://doi.org/10.5281/zenodo.24637320 .

## Changes since version 1.0

Version 1.5 (3 December 2026) narrows the bracket for the Bayesian optimum from [0.892506228, 0.894537330] to [0.893600608274, 0.893926593180], about six times narrower. New in the paper: Theorem 4.2, an upper bound from a dual vector field that is quadratic in one coordinate on each grid cell (an order-one Raviart-Thomas field), with its proof and a certificate on a 64 x 64 grid; and a fourth menu in Theorem 3.2, with 1119 entries, found by solving a linear programme on a triangulation adapted to the solution (the triangulation induced by the lower convex envelope of a non-convex solution), with an explicit allocation rule built by exact maximum flow. The separation margin from our own objects rises from 0.008029 to 0.009124. The two new bounds and the proof of Theorem 4.2 were also checked once more, with AI assistance and with two further checking programs (see below). New files in `verification/` are listed in its README. Nothing of version 1.4 has been withdrawn: its theorems and certificates are unchanged. Four programs (`programs_A/verify_lower.py`, `programs_B/verify_cert.py`, `programs_B/exact_expost.py`, `programs_B/flow_check.py`) gain one line that lifts Python's limit on the length of integer strings, which the new certificate needs; the line does not affect what they compute.

Version 1.4 (2 December 2026) cites the public repository of J. Butler, https://github.com/joe-butler-23/auction-bic-dsic-certificates (files of 26 November 2026, commit 5472caf), which certified the strict separation of Bayesian from dominant-strategy revenue for this instance earlier, with a proof checked in Lean (62105/69984 ≈ 0.887417 against 2324277/2621440 ≈ 0.886641), and which also states OPT_B >= 0.8911490551 and OPT_D <= 0.8817556131 with exact rational certificates. Its files precede version 1.0 of this note; its statements are quoted from there and are not verified here. The abstract, the introduction, the paragraph on related work and the lists of external statements and of what is not established now say so, and state what this note adds: the certified upper bound on the Bayesian optimum, which that repository does not have, hence the bracket; a higher certified lower bound (0.892506228 against 0.8911490551); and a certificate of the separation obtained independently (on the Bayesian side the two constructions are of the same kind: a finite menu, an explicit ex-post allocation rule and payments proportional to the value received; the allocation rules and the dominant-strategy witnesses differ). No theorem, bound, certificate, proof or program has changed.

Version 1.3 (30 November 2026) changes only the paragraph on related work and the acknowledgements: the paragraph now states Yao's explicit result for the uniform distribution on two intervals, where it said "for large a", and cites Cai, Devanur and Weinberg (SIAM Journal on Computing 50, 2021), whose result bounds the size of any gap between Bayesian and dominant-strategy revenue from above; the acknowledgements have one more sentence. No theorem, bound, certificate, proof or program has changed.

Version 1.2 (30 November 2026) changes only the wording of the section "How this work was carried out": The Studio is now named in its first sentence. No statement, proof, number, certificate or program has changed.

No theorem, bound, certificate or proof has changed. Version 1.1 corrects two passages of the text, following remarks by Jiarui Fang.

1. Section 3. Version 1.0 said that the least slack in the supply condition (1) on [0, 1) was 1.986e-4, 6.2e-6 and 5.9e-6 for the three menus. That was wrong as stated: above the largest allocation probability of a menu the slack is (1 - t)^2 / 2, which tends to zero as t tends to 1. The three numbers are the minimum of the slack up to the largest allocation probability (equivalently, the least slack of Border's inequality over the upper level sets), and the paper now says so. The slack is nonnegative for every t in [0, 1], as before.
2. Section 5. The account of J. Fang's own bounds is corrected and completed: 0.885758303 is the archived bound of his version 3 for the witness used here; his version 4.6.2 evaluates the same witness more sharply (0.884368577300, below our 0.884476380); a changed construction gives 0.882923053259 and his final bound is 0.882351585489. These four numbers are as reported by him and were not verified here.
3. An acknowledgement and a list of changes are added to the paper.
4. Verification package: the label of one output line of `programs_B/verify_cert.py` (and of its saved outputs) is corrected in the same sense as item 1, and `programs_A/slack_profile.py` is added, which prints the slack profile of a menu.

## Contents

| Path | Content |
|---|---|
| `paper/auction2_paper.pdf` | The paper (15 pages). |
| `paper/auction2_paper.tex`, `paper/numbers.tex` | LaTeX source; every number of the paper is in `numbers.tex`. Build with `pdflatex auction2_paper.tex`, run twice (with MiKTeX add `--disable-installer`). |
| `verification/` | Certificates, verifiers, the programs that found the certificates, saved outputs, and a README with one command per theorem. |
| `LICENSE` | Licences: CC BY 4.0 for the paper and data, MIT for code. |
| `.zenodo.json` | Metadata for the archived release. |

## The statements, in plain words

The setting is the standard test case of multi-item auction design: two bidders, two items, each bidder's value for each item drawn independently and uniformly from [0, 1], and a bidder who gets both items values them at the sum. The seller may randomise and may keep items. Selling the two items separately by optimal single-item auctions earns 5/6.

1. **The Bayesian benchmark.** If truthful bidding only has to be a Bayes–Nash equilibrium, the largest achievable expected revenue lies between 0.893600608274 and 0.893926593180 (an interval of width less than 0.00033).
2. **A strict gap.** If truthful bidding has to be a dominant strategy, revenue cannot exceed 0.884476380. So Bayesian auctions earn at least 0.009124 more than dominant-strategy auctions in this test case. This separation was certified earlier, with a proof checked in Lean, in the public repository of J. Butler (26 November 2026); our certificate was obtained independently of it. Both sides use the same participation rule (no bidder ever loses from taking part, whatever happens, and bidders never receive money).
3. **A method.** Each bound is a certificate that a short program checks in exact rational arithmetic: a finite menu with exact cell areas, an explicit allocation rule found by an exact maximum-flow computation, a conversion to ex-post participation that keeps revenue unchanged, and a duality inequality stated on the continuum for the upper bound.
4. **A reconciliation.** A published numerical value of the Bayesian benchmark (about 0.8808) agrees, to the printed precision, with the value our programme gives when winning probabilities are restricted to five levels; with all levels allowed the value lies in the bracket of statement 1. That the published computation used five levels is our inference.

The exact revenue-optimal dominant-strategy auction for this test case remains an open problem; this work does not solve it.

## Status of each claim

| Claim | Status |
|---|---|
| Bayesian lower bounds 0.890560178, 0.892190753, 0.892506228, 0.893600608274 | Certified by exact rational arithmetic and re-verified by an independently written program. The allocation rule is built and re-checked exactly for all four menus. |
| Bayesian upper bounds 0.894537330 (Theorem 4.1) and 0.893926593180 (Theorem 4.2) | Certified by exact rational arithmetic and re-verified by an independently written program; the proofs are in the paper. The exact value of the second bound is 140602495705489729/157286400000000000. |
| Further check of the version 1.5 results | The bounds 0.893600608274 and 0.893926593180 and the proof of Theorem 4.2 were checked once more, with AI assistance and with two further checking programs written from the statements alone; both reproduce the exact rationals, and they are not in the verification package. This further check did not run our verifiers or the maximum-flow program (it checked the rule files they produced), did not re-verify the certificates of version 1.4, and did not examine how the certificates were found. |
| Dominant-strategy upper bound 0.884476380 | The duality inequality is proved in the paper (it is due to J. Fang). The dual witness, 32 rational coefficients, is data from J. Fang's public repository. Its hypotheses are checked exactly; the integral is bounded in exact integer arithmetic with upward rounding. A second, independently written program re-evaluates it in floating point with upward padding and gives 0.884472053. J. Fang's own evaluation of the same witness is sharper (0.884368577300, as reported in his repository; not verified here). |
| Conversion to ex-post participation | Proved in the paper (two lines). |
| Explanation of the published value 0.8808 | A floating-point reproduction; that the published run used five levels is an inference, not stated in that paper. |
| Comparison with the published bound 0.8919 of Jiang, Parkes and Wang | Our lower bound exceeds 0.89195, the largest number that rounds to the printed value, by 0.001650. Their bound is published; it was not recomputed or verified here. |
| Comparison with the bound 0.882352 claimed in J. Fang's preprint | Conditional on that preprint, which is not peer reviewed; not verified here. |
| Statements of J. Butler's repository (separation in Lean; OPT_B >= 0.8911490551; OPT_D <= 0.8817556131) | Stated in that repository at commit 5472caf; not verified here. |

Checks made: every certificate was re-verified by an independently written program, and every proof was checked step by step a second time with AI assistance. These checks relied on the same AI system and may share blind spots. **The paper has not yet been peer reviewed.**

## What is not established

- Priority for the separation: it was certified earlier in J. Butler's public repository (files of 26 November 2026, commit 5472caf), which precede version 1.0 of this note.
- The exact Bayesian optimum and the optimal Bayesian auction itself (the menus are numerical objects; no characterisation of the optimal mechanism is claimed; no estimate inside the bracket is claimed), and the exact dominant-strategy optimum (the open problem).
- A machine-checked proof: the proofs are written out, and the certificates are checked by exact-arithmetic programs; no proof assistant was used.
- A separation in which every object is ours: the dominant-strategy side uses either J. Fang's witness (evaluated here) or the published number of Jiang, Parkes and Wang (not verified here).
- Novelty of the bracket: we did not find an earlier certified upper bound for the Bayesian optimum. The closest works are J. Butler's repository and Kolesnikov, Sandomirskiy, Tsyvinski and Zimin (arXiv 2203.06837), compared with this note in the paper; the other related works are Yao (EC 2017), Zuo (arXiv 1711.10922), Tang and Wang (arXiv 1603.00562), Liu, Liu and Wang (arXiv 2610.11051), Jiang, Parkes and Wang (arXiv 2606.10112) and J. Fang's repository.

## Material by others

`verification/programs_B/fang_stream_manifest.json` is an unmodified copy of `certificate/continuous_stream_degree4_two_level_nonuniform_upper_bound/manifest.json` from https://github.com/Baymax-ray/two-bidder-two-item-dsic-certificates (commit fb8a1222446c0543bd9f875b142ccbc32c3c1833), © 2026 Jiarui Fang, licensed under Creative Commons Attribution 4.0 International (https://creativecommons.org/licenses/by/4.0/). No code from that repository is included or used. See `verification/NOTICE.md`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of the AI system Claude (Anthropic) and his own tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI system was used to derive and check proofs, to write the programs, to run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

## Acknowledgement

The author thanks Jiarui Fang for reading version 1.0 and for the two corrections listed above.

## Licence

The paper, the certificates and the other data and text are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0). The programs in `verification/` are licensed under the MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Bayesian auctions earn strictly more than dominant-strategy auctions for two bidders and two uniform items: a certified gap.* Version 1.5, December 2026. https://doi.org/10.5281/zenodo.24637319 (all versions); https://github.com/tatashbar/bic-dsic-gap-two-bidders-two-uniform-items.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
