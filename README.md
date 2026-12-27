# Exact online thresholds for signing Gaussian matrices

Sri Nesan · 27 December 2026

A random symmetric matrix arrives. You see all its entries and must immediately choose whether to add it or subtract it. Another arrives, and you repeat. **How small can you make the final sum? How much harder is it to keep every partial sum small?**

[Read the paper](paper.pdf) · [TeX source](paper.tex) · [Proof record](PROOFS.md) · [Checks and prior work](AUDIT.md) · [Question register](QUESTIONS.md)

## One example

Take as many arrivals as the square of the dimension. Measure a sum by its largest absolute eigenvalue. As the dimension grows, one online rule finishes below 0.730 times the dimension with probability tending to one. Every online rule has probability tending to zero of staying below 0.736 times the dimension throughout.

The matrices are independent samples from the Gaussian orthogonal ensemble. The entries on and above the diagonal are centered and independent, of variance $1/d$ off the diagonal and $2/d$ on it, for dimension $d$. The rule knows the horizon. It can see the current matrix and the entire past and may use an independent random seed.

## The result

Let the number of arrivals divided by $d^2$ tend to $a>0$. Divide norms by $d$. The paper gives two exact thresholds as variational formulas. Below either threshold the success probability is exponentially small in $d^2$. Above it a deterministic online rule succeeds with probability tending to one. Equality is open.

| Ratio | Best final norm | Best peak norm |
|---:|---:|---:|
| 1 | 0.719531–0.729881 | 0.736938–0.750162 |
| 1.15 | 0.726014–0.735411 | 0.746707–0.774012 |
| 2 | 0.737904–0.744629 | 0.775595–0.788457 |
| Limit as the ratio grows | 0.739230–0.744629 | $\pi^{3/2}/(4\sqrt{3})$ |

The intervals follow from the hand proofs in the paper together with exact computer checks of the certificate files. The peak is strictly larger for every ratio at least one. The last row takes the dimension limit first. For the final sum the result also holds along any sequence with diverging ratio.

### Computing the thresholds

Start $m$ ordered points at zero. In each of $K$ rounds let them repel for time $h=a/K$ according to

$$
\dot x_i=\frac{1}{m}\sum_{j\ne i}\frac1{x_i-x_j}.
$$

At ties use the continuous extension. Move the list by root mean square distance at most $2h/\sqrt\pi$. Minimize the largest absolute coordinate at the end or over all round ends. The supremum of these minima over $m,K$ is the corresponding threshold. Theorem 1 gives an explicit error bound and Section 2 gives a convex program. The grids can be large. The table instead uses the direct upper and lower certificates in Sections 6 and 7.

The online rule makes each correction one block late. It projects the current sum onto a convex set of matrices and uses the Gaussian component toward that set to choose signs. One direction stays fixed within the block. This lets the proof control the full operator norm of the remaining noise.

## What was already known

[Maillard, 13 October 2025, Open Question 1.4, p. 12](https://arxiv.org/pdf/2410.17887v3#page=12) asks for an efficient signing with no online requirement. [Chen and El Alaoui, 3 November 2026, p. 6](https://arxiv.org/pdf/2609.11836v2#page=6) answer it. [Kızıldağ and Li, 1 October 2026, pp. 14–17](https://arxiv.org/pdf/2610.01591v1#page=15) give the exact limit for Frobenius-greedy and a lower bound of the same order for every online algorithm. [Fiedler and coauthors, 13 May 2026, pp. 3–4](https://arxiv.org/pdf/2605.14149#page=3) give an earlier control formula for vectors. Our questions concern the optimal online operator norm for matrices, both at the end and along the path.

## Check it yourself

From this directory run the numerical checks with Python 3.9 or later. They need only the standard library, the [certificate files](certificates) and the text of [Certificates.lean](lean/Certificates.lean). The verifier reads that file to check the input data. It runs without a Lean installation.

```sh
python3 verify.py
```

Lean rechecks the final sums and comparisons. Its input is the row summaries computed by Python. It does not read the raw certificates or check the proofs. Use the pinned toolchain in [lean/lean-toolchain](lean/lean-toolchain). This file uses only Lean core.

```sh
cd lean
lean -j 1 -s 32768 Certificates.lean
```

To rebuild the article from the repository root, run the following with Tectonic.

```sh
tectonic -X compile paper.tex
```

The [audit](AUDIT.md) describes what each check establishes. The probability arguments are hand proofs.

## Authorship and license

OpenAI's GPT-6.3 Astra found and wrote the proofs. Anthropic's Claude Opus 5.6 checked the original Gaussian proofs line by line. The new numerical certificates and the separation down to ratio one came after that reading. A later Claude Opus 5.6 run read the manuscript once and recomputed the certificate bounds with its own programs. Sri Nesan ran the project and takes responsibility. No mathematician has refereed it.

[MIT for code and data, CC BY 4.0 for the article and text](LICENSE).
