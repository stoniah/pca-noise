# Research directions

[Results and checks](README.md) · [Session log](research/log/)

The starting points are [Dobriban and Owen on deterministic parallel analysis](https://arxiv.org/abs/1711.04155), [Dobriban on permutations](https://arxiv.org/abs/1710.00479), and [Hong, Sheng and Dobriban on sign flips](https://arxiv.org/abs/2012.02985). The project also covers related questions in random matrices, heterogeneous noise and PCA. The following questions are open within this project. Their status in the literature needs checking separately.

| Direction | Established here | Next test |
| --- | --- | --- |
| [Rare symmetry violations](theory.md) | Sharp size for connected support, with separate models for dependence on clean signs. Exact optimization for disconnected support under exhaustive calibration. | For finite Monte Carlo samples on disconnected supports, can the best ordering of component scores be described by a merge of the component lists? Check two components of unequal cycle rank first. |
| [Small conditional biases](bias.md) | Sharp sorted bounds if affected cycles share no edge. Sharp first-grid bound in general. | Investigate a theta graph and then $K_{3,3}$. Sort the sign classes by probability, ask which rankings positive magnitudes can realize, and look for a strict gap. |
| Dense matrices with regular tails | The independent-entry extremizing sequence can have very large tails. | With unit variances and a fixed fourth-moment cap, quantify how much a small asymmetric submatrix can move the largest-singular-value comparison. Distinguish asymptotic control from finite guarantees. |
| Centering and structured noise | The current proof needs conditional sign assumptions on the matrix actually flipped. | Compare centering once with recentering each reference matrix. Test which row or column switches remain symmetries and which dependence is introduced by estimating a mean. |
| Deterministic parallel analysis | Separate starting point. The sign-flip calculations do not apply directly. | Review correlated measurement blocks, replicate observations and the effect of estimating the noise spectrum before deflation. Look for an explicit failure or a provable correction. |
| Other random matrix problems | No restriction to parallel analysis. | Check recent questions about spectral edges after variance normalization, small factors hidden by strong ones and stable selection under missingness. Track existing solutions before pursuing a claim. |

## Sessions

* [30 December 2026](research/log/2026-12-30.md) · Rare violations, sharp sign-flip bounds, integer witness, small biases and literature review.

## Research record

Use dated entries with time and zone. State the question, primary sources, attempted approaches, decisions, failures, evidence, uncertainty and next test. Keep mathematical validity, experimental evidence and priority separate. Record corrections alongside superseded claims and link published work by verified revision. Keep inputs synthetic or explicitly public and reproducible.
