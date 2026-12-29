# An Explicit Pseudorandom Generator for Width-Four Read-Once Branching Programs with $o(\log^2 n)$ Seed Length

**Qian Peng** and **Peiwei Wu**  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Reference decoder](generator.py) · [Finite checks](verify.py) · [Repository](https://github.com/zxcipo753/explicit-prg-width-four-robp-subquadratic-seed)

## Result

Fix an integer $b\ge 1$. A single unweighted generator works for every binary read-once branching program $P$ of length $n\ge 1$ and width at most four in the same known order. With $U_j$ uniform on $j$ bits, Theorem 1.1 gives

$$
\left|\Pr[P(G_{n,b}(U_s))=1]-\Pr[P(U_n)=1]\right|\le 2^{-b},
\qquad
s=O_b\!\left(\frac{\log^2(2n)}{\log\log(4n)}\right).
$$

One output bit takes time polynomial in $\log(2n)$ and space linear in the seed length. The constant depends on $b$. The theorem allows arbitrary transition tables, including singular maps and arbitrarily long stretches of permutations. It makes no claim of a subquadratic bound in $\log n$ for unknown reading order or inverse-polynomial error.

Section 1.2 specifies the sampler. Section 4 explains how one recursive comparison handles several untouched permutation intervals. Section 6 shows why comparing two translated copies retains a factor proportional to the probability of an excursion. Sections 7 and 8 use this estimate to approximate the acceptance probability from both sides.

## Compute one bit

Use Python 3.8 or later. Both programs use only the standard library. From this directory, run

```sh
python3 -B - <<'PY'
from generator import seed_length, output_bit

n, b = 1024, 4
s = seed_length(n, b)
seed = 13
print(s)
print(output_bit(n, b, seed, 0))
PY
```

The example prints `641` and `1` on successive lines. The fixed seed makes the example reproducible. To sample a row, draw one integer uniformly from $0$ through $2^s-1$ and reuse it for every index $0\le i<n$. Seed fields are read from low to high bits. Appendix A.4 specifies the coordinate convention.

The cutoff in Section 1.2 is deliberately large. Feasible lengths use the finite-range tree in Section 2.2. When this would cost at least $n$ bits, the decoder returns the input seed itself. Timings in this range do not measure the asymptotic construction.

## Reproduce the checks

Check the distributed files before rebuilding. On macOS run `shasum -a 256 -c SHA256SUMS.txt`. On systems with GNU Coreutils use `sha256sum -c SHA256SUMS.txt`. The manifest covers the paper, its source, both programs, this guide and the citation file. It excludes itself and the hidden archive metadata.

```sh
python3 verify.py
```

A successful run ends with `All finite checks passed.` and exits with status 0. The verifier is standalone and does not import the decoder.

| Paper location | What the script checks |
| --- | --- |
| Sections 2–3 | Shifted leaf polynomials in a degree-four field and all 243 partial assignments of a five-step program in the stopped Fourier expansion |
| Section 4 | Mixed Walsh averages, signed projections, 3,372 permutation interiors and 7,872 mask configurations |
| Section 5 | Exceptional-gap descriptions on 3,840 tapes, affine bridge examples, group projections, reflection identities and subset truncations |
| Sections 6–8 | A finite convolution estimate, excursion budgets, contracting cuts and 16,128 terminal rows of the signed telescope |
| Appendix A | Selected numerical inequalities at 312 parameter settings |

These checks use integer and rational arithmetic. The all-length result and the running-time and space bounds rely on the mathematical proof. The reflection example checks an XOR identity without certifying small bias. The script does not exercise the large-length construction end to end.

## Build and cite

The bibliography is included in the source. To rebuild a separate copy with Tectonic, run

```sh
mkdir -p build
tectonic --outdir build main.tex
```

The [citation file](CITATION.cff) identifies the software release. The [archive metadata](.zenodo.json) describes the preprint. Release 1.0.0 is dated December 30, 2026 and licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
