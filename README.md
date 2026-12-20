# Entropy flow from five adaptive or six fixed quadrature variances

**Manny Villegas** · Independent researcher · Preprint v1 · 19 December 2026

[Read the paper](entropy-flow.pdf) · [Download the complete package](https://github.com/Droptops/gaussian-entropy-flow/releases/download/v1/entropy-flow-v1.zip) · [LaTeX source](entropy-flow.tex) · [Symbolic checks](anc/checks.py)

How many quadrature variances determine the instantaneous entropy rate of one mode of a two-mode Gaussian state? For a known interaction $gq_1q_2$ with $g\ne 0$ and arbitrary local quadratic terms, this preprint gives matching worst-case bounds.

| Quantity to recover | Fixed settings | Adaptive settings |
| --- | ---: | ---: |
| Signed entropy rate, pure or mixed Gaussian inputs | 6 | 5 |
| Full covariance, pure Gaussian inputs ([One Extra Variance](https://github.com/Droptops/one-extra-variance/releases/tag/v1)) | 7 | 7 |

One setting returns one exact population variance on identical preparations. Estimating it can take many preparations. The directions are unrestricted real linear combinations of the four canonical quadratures.

## How the adaptive protocol saves a setting

Write $C=2\Sigma$ for twice the physical covariance and $V(u)=C(u,u)$. Measure $q_1$, $p_1$ and $q_1+p_1$. This gives the retained covariance entries $a,b,c$. With $U=bq_1-ap_1$, two more settings recover the interaction term directly.

$$
\frac{V(U+q_2)-V(U-q_2)}{4}
=b C(q_1,q_2)-a C(p_1,q_2).
$$

The paper gives both constructions on page 2, the adaptive lower bound on pages 4–6, and the fixed lower bound on pages 7–9. Page 10 gives a pair of pure states that agree on five particular fixed readings and have opposite entropy-flow signs.

## Reproduce the calculations

Run these commands from the repository root with Python 3.12.

```sh
python -m pip install sympy==1.13.1
python -B anc/checks.py
```

Compare the 11 lines with the [recorded output](anc/checks.txt). The [verification notes](anc/README.txt) describe the exact identities and synthetic examples. The lower bounds are proved in the manuscript. The examples do not exhaust all measurement designs.

## Citation and disclosure

Manny Villegas, *Entropy flow from five adaptive or six fixed quadrature variances*, [version 1](https://github.com/Droptops/gaussian-entropy-flow/releases/tag/v1), 19 December 2026.

OpenAI Codex assisted with developing the protocols and proofs, writing and running the checks, and drafting and revising the manuscript. This is a preprint without external peer review.
