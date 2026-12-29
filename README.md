# A Fixed-Temperature Dichotomy for Dynamic Softmax Attention

Qian Peng and Peiwei Wu · December 28, 2026  
[Paper](main.pdf) · [LaTeX](main.tex) · [Repository](https://github.com/zxcipo753/dynamic-softmax-attention-fixed-temperature-dichotomy) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
[Original preprint on Zenodo](https://doi.org/10.5281/zenodo.25747785)

## The problem

Each of $n$ rows holds a key $k_i$ and a value in $[-1,1]$. A fresh
query $x$ gives row $i$ weight $n^{C\langle x,k_i\rangle/d}$. The
coefficient $C$ is fixed, so the inverse temperature of the normalized
scores grows as $C\ln n$. Both keys and queries have norm at most
$\sqrt d$ in polylogarithmic dimension. The inputs use logarithmic-bit
fixed-point coordinates. One update replaces a complete row.

## Results

For a fixed rational $C\ge 1$, the index takes $n\,\mathrm{polylog}\,n$
time and space to build and polylogarithmic time per replacement.
With data-dependent centering the worst-case query time is
$n^{T_+(C)+o(1)}$, where

$$
T_+(C)=\max_{0\le g\le 1/C} Cg(1-g^2).
$$

For $1\le C\le\sqrt 3$ this is $2C/(3\sqrt 3)$. For $C\ge\sqrt 3$
it is $1-1/C^2$. In particular the exponents at $C=1,2$ are about
$0.385$ and exactly $3/4$, respectively. No lower bound on the sum of
the weights is needed for this algorithm.

If the weights sum to at least $n$ and $C\ge\sqrt 3$, the exponent
$1-1/C^2$ is also optimal for near-linear collections of records
encoded separately by row with adaptive interval probes. The search
in that model uses a separate construction without data-dependent
centers. The unrestricted word-RAM optimum remains open.

A query can return a batch of sampled indices or an estimate of the
weighted mean. For any fixed $A>0$, the transcript of at most $n^A$
operations is within $n^{-4}$ in total variation of ideal sampling.
All estimates have absolute error at most $1/10$ with probability
at least $1-n^{-3}$. The next operation may use previous answers.
Seeds, internal state, failures, timing and accesses remain private.

Under randomized low-dimensional Orthogonal Vectors, no fixed
polynomial build exponent and positive query saving work for every
fixed integer coefficient. The paper specifies the representation
conditions for coefficient envelopes and prescribed growing scales.

For fixed rational normalized slack $0<\xi<1$, a separate dynamic
index returns an approximate top list of length $k$ in worst-case
time $k\,\mathrm{polylog}\,n+n^{1-\xi^2+o(1)}$ on a word RAM.

## Reproduction

Run the finite checks with Python 3.8 or later, using the standard
library with assertions enabled.

~~~sh
python3 -I -B verify.py
~~~

The checks cover exact projection comparisons, address enumeration,
padded buckets and partial scans, proposal probabilities, a two-query
interaction, dyadic translations, delayed batch coverage, list merging, reduction gadgets, and small
ordered-record examples. They also check arithmetic behind the
exponents and the Hadamard factorization. The asymptotic results have
analytic proofs. The parameter schedule has a very long initial range
using direct scans. The program supplies no latency measurements.

The paper contains its bibliography. With Tectonic 0.17.0 and a populated
cache, run the following commands from this directory.

~~~sh
mkdir -p ../build
SOURCE_DATE_EPOCH=1798459200 tectonic --only-cached --untrusted --outdir ../build main.tex
shasum -a 256 -c SHA256SUMS.txt
~~~

The manifest covers the paper, its source, the check program, this
file, [citation metadata](CITATION.cff) and [deposit metadata](.zenodo.json).
The Zenodo link above identifies the original public text. The local
paper includes stronger bounds and a different sampling construction.
