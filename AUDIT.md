# What was checked

Sri Nesan · 27 December 2026

The paper gives exact variational answers. A finite certificate bounds each answer from one side. The tables bracket the thresholds, and the two comparisons used for strict separation have positive slack.

| Claim | Evidence | Limits |
|---|---|---|
| Best online endpoint and peak at each fixed positive ratio | Hand proof, Sections 2–4 of [paper.pdf](paper.pdf) | The limit theorem has no Lean proof. The grids in Theorem 1 can be impractically large. |
| Peak constant and simultaneous divergent-ratio endpoint | Hand proof, Section 5 | The peak constant takes dimension first. |
| Table, separation for all ratios at least 1 and bounds in Figure 1 | Sections 6–7, the raw [witnesses](certificates) and [verify.py](verify.py) | Exact rational inequalities, conditional on the written analytic reduction. |
| Finite arithmetic in [Certificates.lean](lean/Certificates.lean) | Lean core, kernel decisions on 22 lower comparisons, 410 upper segments, six sets of radii, the initial hold and scalar inequalities | Input consists of row summaries. Python computes pair interactions, polynomial bounds, quadrature and the summaries. |
| Toy signing game and algebra checks | The function `small_cases` in the verifier | Diagnostics only. |
| Review | Anthropic's Claude Opus 5.6 checked the original Gaussian proofs line by line on 27 December 2026, before the new certificates. A later run the same day read this manuscript once. With its own programs it recomputed the lower bounds in exact arithmetic and the upper path bounds in interval arithmetic | Both readings were by an AI model. The second did not repeat the line-by-line check of Sections 2–5. No mathematician has refereed it. |

OpenAI's GPT-6.3 Astra found and wrote the proofs. Sri Nesan ran the project and takes responsibility. The AI attribution records the project history. The public model names can be compared with [OpenAI's announcement](https://openai.com/index/introducing-gpt-6-3-astra/) (accessed 27 December 2026) and [Anthropic's announcement](https://www.anthropic.com/claude-opus-5-6-and-sonnet-5-6) (21 December 2026).

## Reading order

1. Check the units and quantifiers on pp. 1–2. Each matrix has off-diagonal variance $1/d$. The sign sees the current input. A small cost is required with high probability.
2. Check Lemma 6 on p. 5. The particle count can be sent to infinity at fixed block count without nested grids.
3. Check Lemmas 7–8 on pp. 6–7. Unsigned spectra are approximated in mean square. The drift bound uses one common Gaussian for the two candidate futures. The sign can select either candidate discontinuously.
4. Check Section 4 on pp. 8–9. The matrix coupling controls the largest eigenvalue after full payment. The slack in (15) is fixed before taking the dimension limit.
5. Check Section 5 on pp. 9–11. The final-sum proof needs one good prefix endpoint at a predetermined time. Peak monotonicity uses a restriction to an initial part.
6. Check Proposition 11 and Proposition 12, then compare the formulas to the verifier. The [proof record](PROOFS.md) includes attacks and small cases.

## Reproducing the numbers

Run `python3 verify.py` from the root, with assertions enabled. A local Python 3.9 run took about 20 seconds. Only the standard library is used. Every certificate input is a whitespace-separated integer file. Floating optimization suggested candidates and plays no role in acceptance.

* In `one`, `bridge`, `hold`, `peak1`, `peak15` and `peak225`, the first integer of a row is the cumulative time and the others are the odd polynomial coefficients, starting in degree one. Divide by $10^{14}$. In `rule`, positive nodes and individual weights have denominator $10^{24}$. The verifier checks the actual Chebyshev moments. It assumes no exactness property of the proposed rule.
* In `p100`, `p115`, `p200` and `e300`, a row runs backwards. Divide its duration by $10^{12}$ and its price by $10^{14}$. The next half of the remaining entries are positive reference coordinates in units of $10^{-13}$, then the new test coordinates in units of $10^{-14}$. In the end table the first price is a terminal atom. A peak price is spread uniformly over its row.
* The original lower numbers and the retimed numbers are printed separately. For every displayed chord, both endpoint durations come from one table. At a change of table both checks must pass.
* To obtain the input for the lower Lean checks, Python exports duration, a lower gain, an upper cost and the total residual bound. For each upper segment it rounds the two force bounds' maximum, the velocity square and the mean ratio upwards at scale $10^{14}$. It checks every line of the generated Lean block for exact agreement. Lean checks sums, duration limits, signs of factors and the resulting rational comparisons. The verifier checks all reported bounds even when Lean is unavailable.

From `lean/`, run `lean -j 1 -s 32768 Certificates.lean` with the pinned toolchain. It took about two seconds locally with Lean 4.34.1, one thread, a 7 GiB virtual memory limit and no Mathlib imports. Five representative `#print axioms` commands reported no dependencies. The proof uses `decide +kernel` and no native decisions. Run `tectonic -X compile paper.tex` from the root to build the 15-page PDF. The figure is part of the source.

## Clean-copy check

On 27 December 2026 a clean export of the tracked sources was tested without the private inputs or the witness search programs. The rebuilt PDF had 15 pages and the same extracted text. The isolated Python 3.9 verifier passed in 20.8 seconds. The Lean file passed in 2.4 seconds under the limits above. The lower vertices in the TeX figure were compared with all ten pairs of verified values. Its upper edges were compared with the rounded bounds.

## Priority and sources

The priority check concerns the exact optimal online GOE thresholds, the strict separation and the sharp limiting peak constant. An AI assistant searched the public web, arXiv and the 2026 proceedings on 27 December 2026 and found no earlier answer. This is a search result. Priority remains uncertain.

The search used public terms including “random matrix discrepancy”, “Frobenius-greedy”, “GOE”, “online algorithms” and the published titles. It included a recent-week pass, general web and arXiv searches, extended full-text literature searches and the [SODA proceedings index](https://dblp.org/db/conf/soda/soda2026.html) (11–14 January 2026), [STOC proceedings](https://acm-stoc.org/stoc2026/toc.html) (22–27 June 2026) and [FOCS accepted papers](https://focs.computer.org/2026/accepted-papers/) (8–11 November 2026). The proceedings check covered indexed titles and available abstracts. No private mathematics was submitted to a search service.

The following are PDF page numbers counting front matter.

* [Maillard, 13 October 2025, v3, pp. 6 and 12](https://arxiv.org/pdf/2410.17887v3#page=12) gives the GOE normalization and Open Question 1.4. The statement asks for an efficient algorithm, with no irrevocable arrival constraint.
* [Chen and El Alaoui, 3 November 2026, v2, pp. 6–8](https://arxiv.org/pdf/2609.11836v2#page=6) answer the offline question. Their use of the linear operator and its adjoint allows access to future matrices.
* [Kızıldağ and Li, 1 October 2026, v1, pp. 14–15](https://arxiv.org/pdf/2610.01591v1#page=15) give the greedy curve. Their [p. 17](https://arxiv.org/pdf/2610.01591v1#page=17) fixes the online filtration. Their [pp. 43–44](https://arxiv.org/pdf/2610.01591v1#page=43) prove an exponentially small success probability with the explicit coefficient $1/(10e)$ for the final sum. The coefficient in the greedy guarantee is $\pi/4$. The exact optimal endpoint coefficient here lies in $[0.5464609929,0.554472347641]$. The peak coefficient is $\pi^3/48$.
* [Fiedler, Jackson, Lacker and Niles-Weed, 13 May 2026, pp. 3–4 and 7](https://arxiv.org/pdf/2605.14149#page=3) establish the vector control precedent. [Remark 7.3, p. 74](https://arxiv.org/pdf/2605.14149#page=74) discusses the Euclidean version. Neither norm under the Frobenius identification is the operator norm. [Jo and Lee, 8 September 2026](https://arxiv.org/abs/2610.00103) treat vector universality and probability thresholds. Their [asymmetric perceptron paper, 2 September 2026](https://arxiv.org/abs/2609.02124) treats coordinate inequalities.
* [Kunisky and Zhang, 19 July 2024, v2](https://arxiv.org/pdf/2307.10055v2#page=1) analyze online signing in the average-case matrix problem. [Stojnic, 15 October 2026](https://arxiv.org/abs/2611.18650) studies the proportional random matrix optimization problem over sign vectors. The latter abstract gives no reduction to an irrevocable sequential strategy.

The Gaussian control idea and the offline algorithm question have clear predecessors. See [QUESTIONS.md](QUESTIONS.md) for the claim-by-claim comparison.
