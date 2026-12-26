# Sharp constants for identification and reconstruction in linear associative memory

Zirun Nie · Qiuzhen College, Tsinghua University · Preprint 1.0 · 26 December 2026

[Paper](paper.pdf) · [LaTeX source](paper.tex) · [Exact checks](check.py) · [Checksums](SHA256SUMS) · [Version 1.0](https://github.com/GhoulRabbit/sharp-linear-memory-capacity/tree/v1.0) · [Paper page](https://ghoulrabbit.github.io/sharp-linear-memory-capacity/)

## The two sharp constants for Hebbian linear attention

How many associations can one fixed set of keys and values retrieve under every assignment? At equal widths d, **the identification capacity divided by d<sup>3/2</sup> tends to 1/4**. For reconstruction at any fixed common radius ε ≥ 1 the limit is **1/8**. After normalizing each read the constant remains 1/8 uniformly over 0 < ε < √2, including sequences approaching either endpoint. These results settle [Kunal Tyagi’s Problem 2 and both radius-dependence questions in Problem 4](https://hexagonmath.org/pdf/2612.07274v1#page=29) for the model of [Guo and coauthors](https://arxiv.org/abs/2612.03155v1).

## Unequal key and value widths

At key width p and value width q with 1/4 ≤ p/q ≤ 8, the identification capacities for Hebbian and least-squares retrieval and for arbitrary fixed matrices of rank at most p are all asymptotic to max{p√q/8, q√p/4}. Swapping the two widths can change the leading term by a factor of two. At 1/8 ≤ p/q ≤ 8, common-radius reconstruction for arbitrary fixed coefficients instead has the symmetric leading term max{p√q, q√p}/8, uniformly for all positive radii. The paper also extends the [Hebbian saturation thresholds](https://github.com/GhoulRabbit/hebbian-unequal-widths/tree/v1.0) to least squares and arbitrary fixed coefficient matrices.

## Least squares and fixed coefficient matrices

For the fixed-matrix part of Tyagi’s Problem 6, least squares and arbitrary fixed rank-at-most-d reads give the same identification constant 1/4 at equal widths. For arbitrary fixed matrices of rank at most d, the common-radius constant is 1/8 uniformly over all ε > 0. The normalized constant is 1/8 throughout 0 < ε < √2.

## Common-radius reconstruction by least squares

Every correct distance must be at most ε and every incorrect distance must exceed ε. At equal widths the least-squares capacity has order d<sup>3/2</sup> for 0 < ε ≤ 1 and order d min{√d, 1/(ε²−1)} for 1 < ε < √2. For each fixed 0 < ε < 1 the leading constant is 1/8, and the same holds in the normalized problem at each fixed 0 < ε < √2. The normalized least-squares capacity lies between (1/16−o(1))d<sup>3/2</sup> and (1/8+o(1))d<sup>3/2</sup> uniformly over 0 < ε < √2. At comparable widths with p/q ≤ 8, the leading term for each fixed unnormalized radius strictly between zero and one is p√q/8. For equal widths and original distances with 1 < ε < √2 the capacity is asymptotic to d/(ε²−1) when (ε²−1)√d tends to infinity. It equals d+1 at √2 and min{d+1, ⌈2/(ε²−2)⌉} above √2.

## Hebbian transitions below radius one

Write Δ = 1−ε². The capacity is asymptotic to d/Δ when Δ√d tends to infinity and Δ(d/log d)<sup>1/3</sup> tends to zero. If Δ√d tends to a finite a > 9/2, the upper constant at scale d<sup>3/2</sup> improves to 16a³/(27+4a²)².

## Stability of the coefficient bound

At equality in the averaged coefficient bound, the centered and scaled rows approach a Gram matrix of signed incidence vectors. After deletion of a vanishing fraction of labels, the approximation is uniform. This gives the sharp bound (2+o(1))p² on the number of labels, improved to (1/2+o(1))p² when the negative entries have negligible total magnitude. The paper characterizes equality in a density bound and gives a finite optimization for the minimum negative mass, with uniform error at most 1/(4k) in k variables.

## 线性注意力的置换无关识别容量与共同半径

同一组键和值在任意配对下都要识别正确。键和值均为 d 维时，赫布读取、最小二乘读取、秩至多为 d 的固定系数矩阵读取，三者识别容量除以 d<sup>3/2</sup> 的极限都是 1/4。若要求所有正确距离至多为 ε，所有错误距离严格大于 ε，赫布读取在每个固定 ε ≥ 1 时的极限是 1/8。每次先把读出归一化时，整个 0 < ε < √2 区间的极限统一为 1/8。允许一般固定矩阵且读出保留原长度时，任意正半径的极限统一为 1/8。正文解答 Tyagi 第 2 问和第 4 问中两项关于半径依赖性的提问，并处理第 6 问中的固定系数矩阵与最小二乘读取。最小二乘在每个固定 0 < ε < 1 的共同半径下也得到极限 1/8。

## Exact finite checks

Run `python check.py` with Python 3.10 or later and compare with [the recorded output](checks.txt). For 578 labels the minimum score differences are 7/34 and 7/68. For the 110-label common-radius construction the two scaled boundary errors are −573/2000 and 431/2000. The program also checks three exact cosine thresholds, both orders of the 110-label construction, a nonsymmetric rank-15 example, both incidence extremizers, all 4096 signed triangle patterns, the vertex projection and the two matching sign patterns, real mutually unbiased bases, signed edge vectors, a nine-label projection and orthogonal four-row blocks. The general results are proved in the manuscript.

## Citation

```bibtex
@misc{Nie2026SharpMemory,
  author = {Zirun Nie},
  title = {Sharp constants for identification and reconstruction in linear associative memory},
  year = {2026},
  note = {Preprint 1.0, 26 December 2026},
  url = {https://github.com/GhoulRabbit/sharp-linear-memory-capacity/tree/v1.0}
}
```

[Preferred citation](CITATION.cff) · [Question and answer](https://ghoulrabbit.github.io/sharp-linear-memory-capacity/)

How many associations can Hebbian linear attention retrieve under every permutation?

赫布线性注意力在任意配对下的识别和重构容量是多少？等宽识别常数为 1/4。指定半径下的赫布与最小二乘重构常数为 1/8。还处理不等宽、刚性和过渡区间。
