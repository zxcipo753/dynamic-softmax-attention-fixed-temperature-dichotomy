# A Fixed-Temperature Dichotomy for Dynamic Softmax Attention

Qian Peng and Peiwei Wu · December 28, 2026  
[LaTeX](main.tex) · [Repository](https://github.com/zxcipo753/dynamic-softmax-attention-fixed-temperature-dichotomy) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
[Published preprint on Zenodo](https://doi.org/10.5281/zenodo.25750369)

This source revision extends the published preprint. Its new bounds cover
weak coefficients, running times that depend on the coefficient supplied
with a query, and approximate lists whose size can be chosen by the index.
The link above identifies the earlier public text.

## The problem

Each of $n$ rows holds a key $k_i$ and a value in $[-1,1]$. A fresh
query $x$ gives row $i$ weight $n^{C\langle x,k_i\rangle/d}$. The
coefficient $C$ is fixed, so the inverse temperature of the normalized
scores grows as $C\ln n$. Both keys and queries have norm at most
$\sqrt d$ in polylogarithmic dimension. The inputs use logarithmic-bit
fixed-point coordinates. One update replaces a complete row.

## Results

For a fixed rational $C>0$, the index takes $n\,\mathrm{polylog}\,n$
time and space to build and polylogarithmic time per replacement.
With data-dependent centering the worst-case query time is
$n^{T_+(C)+o(1)}$, where

$$
T_+(C)=\max_{0\le g\le 1}\min\{1,Cg\}(1-g^2).
$$

For $0\le C\le\sqrt 3$ this is $2C/(3\sqrt 3)$. For $C\ge\sqrt 3$
it is $1-1/C^2$. In particular the exponents at $C=1,2$ are about
$0.385$ and exactly $3/4$, respectively. No lower bound on the sum of
the weights is needed for this algorithm. The same index accepts any
representable dyadic $C'\in[0,C]$ at query time and attains the exponent
$T_+(C')$ on that query. The exponent overhead is
$O(\log\log\log n/\log\log n)$ for fixed parameters.

If the weights sum to at least $n$ and $C\ge\sqrt 3$, the exponent
$1-1/C^2$ is also optimal for near-linear collections of records
encoded separately by row with adaptive interval probes. The search
in that model uses a separate construction without data-dependent
centers. With $n^{1+\sigma+o(1)}$ records for any fixed $\sigma\ge0$,
repeated keys force a positive probe exponent for every fixed $C>0$.
For $0<C\le1$ the exponent is at least $C^2/(16(1+\sigma))$, even
for nonnegative scores. The unrestricted word-RAM optimum remains open.

A query can return a batch of sampled indices or an estimate of the
weighted mean. For any fixed $A>0$, the transcript of at most $n^A$
operations is within $n^{-4}$ in total variation of ideal sampling.
All estimates have absolute error at most $1/10$ with probability
at least $1-n^{-3}$. The next operation may use previous answers.
Seeds, internal state, failures, timing and accesses remain private.

Assume randomized low-dimensional Orthogonal Vectors. For any fixed
polynomial build exponent and positive query saving, every sufficiently
large fixed integer coefficient is hard, even on static Boolean inputs.
The paper bounds the threshold in terms of the hard source dimension
and states the encoding assumptions for prescribed growing scales.

For fixed rational normalized slack $0<\xi<1$, a separate dynamic
index returns an approximate top list of length $k$ in worst-case
time $k\,\mathrm{polylog}\,n+n^{1-\xi^2+o(1)}$ on a word RAM.
With vanishing normalized slack, any nonempty proper list requires
$n^{1-o(1)}$ probes in the ordered-record model, even if the algorithm
chooses the size, the output is free and all scores are nonnegative.

## Reproduction

Run the finite checks with Python 3.8 or later, using the standard
library with assertions enabled.

~~~sh
python3 -I -B verify.py
~~~

The checks cover exact projection comparisons, narrow slabs, tilting,
first-hit distributions, address enumeration,
padded buckets and partial scans, proposal probabilities, a two-query
interaction, dyadic translations, delayed batch coverage, list merging,
isolated extrema, Boolean and modular embeddings, and small
ordered-record examples with single and repeated keys. They also check arithmetic behind the
exponents and the Hadamard factorization. The asymptotic results have
analytic proofs. The parameter schedule has a very long initial range
using direct scans. The program supplies no latency measurements.

The source includes its bibliography. A PDF can be built from
`main.tex` with Tectonic and its standard package bundle. The
manifest covers the source, the check program, this file,
[citation metadata](CITATION.cff) and [deposit metadata](.zenodo.json).
Check it from this directory with `shasum -a 256 -c SHA256SUMS.txt`.
