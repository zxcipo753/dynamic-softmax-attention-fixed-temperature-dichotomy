# A Fixed-Temperature Dichotomy for Dynamic Softmax Attention

Qian Peng and Peiwei Wu  
Preprint v1.0.0 · December 28, 2026  
[Repository](https://github.com/zxcipo753/dynamic-softmax-attention-fixed-temperature-dichotomy) · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) or [view the LaTeX source](main.tex).

## Result and scope

A table stores $n$ keys in $[-1,1]^d$ with scalar values in $[-1,1]$.
For a fresh query $x$ in the same cube, row $i$ has weight
$n^{C\langle x,k_i\rangle/d}$. The answer is the weighted mean of the values.
The dimension satisfies $1\le d\le\lceil\log_2 n\rceil^2$, and the inputs use
$O(\log n)$ bits of fixed-point precision.

For each fixed integer $C\ge1$, construction and space are near-linear.
Replacing a whole row takes polylogarithmic time. A query takes
$O(n^{1-1/(16C^2)}\,\mathrm{polylog}\,n)$ time in the worst case, including
failure paths. For every fixed $A>0$, all answers in up to $n^A$ operations
have additive error at most $1/10$ with probability at least $1-n^{-3}$.
Operations may depend on previous answers while the index state, random
coins, failures, running times and access patterns remain private.

A bounded coefficient envelope admits a common positive saving.
For envelopes tending to infinity, the randomized low-dimensional
Orthogonal Vectors hypothesis rules out such a saving over every
$1\le C\le G(n)$ with a fixed polynomial construction bound. This
conclusion requires $G(n)\to\infty$. It does not cover isolated spikes
or a problem prescribing only one coefficient at each size.

The paper also treats Euclidean norm bounds, ordered records with adaptive
interval probes, and approximate top lists. The quantitative lower bound
for ordered records uses a restricted access model. The optimal exponent
for general word-RAM structures remains open.

## Run the finite checks

Use Python 3.9 or later with assertions enabled. The program needs only
the standard library. Run it from this directory.

```sh
python3 -I -B verify.py
```

A successful run prints a final `PASS` line and exits with status 0.
The checks use exact arithmetic and fixed seeds. They include 2,046 pilot
tie patterns, 320 whole-row replacements, 2,592 proposal laws, 4,368
message encodings and 1,536 median cases. The last group includes a
$7/8$ acceptance fraction for which either threshold decision is possible
despite an accurate estimate.

The program counts large Hamming balls by integer recurrences. It exercises
the indexed search on small inputs below the theoretical switch at
$\lceil\log_2 n\rceil=2048C^2$. The checks do not establish the asymptotic
proofs or the hardness hypothesis. The implementation is a finite test
suite and gives no benchmark for the asymptotic index.

## Build and check the release

The source includes its bibliography. To reproduce the offline build,
use Tectonic 0.17.0 with a populated TeX cache. Keep build products in
a separate directory.

```sh
mkdir -p ../build
SOURCE_DATE_EPOCH=1798459200 tectonic --only-cached --untrusted --keep-logs --outdir ../build main.tex
```

To verify the distributed files on macOS, run the following command in
this directory. On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The manifest covers `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and
`verify.py`. Citation metadata is in [CITATION.cff](CITATION.cff).
[Zenodo metadata](.zenodo.json) identifies the preprint and its repository.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
