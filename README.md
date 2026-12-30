# An Explicit Pseudorandom Generator for Width-Four Read-Once Branching Programs with $o(\log^2 n)$ Seed Length

Qian Peng and Peiwei Wu · December 30, 2026 · Source revision of v1.1.1

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised manuscript](main.tex) · [Formal companion](WidthFour-lean4-e2e.tar.gz) · [Decoder](generator.py) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/explicit-prg-width-four-robp-subquadratic-seed)

The [archived version](https://doi.org/10.5281/zenodo.25780530) supplies the [original PDF](main.pdf). The revised source includes sharper estimates and a new separation in Section 12.3. The PDF predates those changes. The release identifiers refer to the archived version.

## Result

For any positive integers $n,b$, one unweighted generator simultaneously approximates the acceptance probability of every binary length-$n$ read-once branching program of width at most four in a common known order. The transition tables, start state and accepting set are arbitrary. With $U_j$ uniform on $j$ bits, Theorem 1.1 gives

$$
\left|\Pr[P(G_{n,b}(U_s))=1]-\Pr[P(U_n)=1]\right|\le 2^{-b}.
$$

Set $L=\lceil\log_2(2n)\rceil$ and $g=\lfloor\log_2 L\rfloor$. Let $h$ be the least positive integer with $8^{h-1}(h-1)!\ge 2^{2b+60}$.

| Range | Uniform seed length |
| --- | --- |
| $h\le g$ | $O(hL^2/(1+g))$ |
| $h>g$ | $O(\min\{n,L(L+b)\})$ |
| Fixed $b$ | $O_b(\log^2(2n)/\log\log(4n))$ |
| $b=\lceil A\log_2 L\rceil$ for fixed $A>0$ and large $n$ | $O_A(L^2/\log_2(2g))$ for error at most $L^{-A}$ |

The seed length is $o(L^2)$ whenever $b=o(g\log_2(2g))$. At error $1/n$ the construction still uses quadratic order in $L$. A coordinate takes time polynomial in $L+b$ and $O(s)$ work bits with random access to the seed.

## Reading the proof

Section 1.2 specifies the sampler. Sections 4–5 keep literal probabilities in the resampling estimate and share one suffix budget across the three-state computations. Section 6 uses a second moment to preserve the excursion probability. The order of the excursions gives a factorial saving in Section 7. Section 8 completes the two-sided comparison.

The entropy results have additional hypotheses.

- Theorem 10.1 bounds the cost of an absolute counter estimate on every support of the prescribed sizes. The exposure can vary with the support. At logarithmic precision this method can require $\Omega(L^2)$ seed bits.
- Theorem 11.1 fixes one output law on a complete $q$-ary interval tree of depth $D_0=\lfloor\log_q n\rfloor$. At every internal node, for every child and every tuple of nonzero sibling parities, there must exist a subcoupling of mass at least $1/2$ with both marginals dominated by the node law. Each pair differs in exactly one bit of that child and preserves the specified sibling answers. The subcoupling may depend on the node, child and parities. For $L\le q\le L^2$ and large $n$ the seed then has at least $qD_0/100$ bits.

Section 11.3 derives the tree property at $q=hL$ for the main sampler. Its seed length has the right order under this property.

The revised proofs give three further estimates. Parseval in Section 4.1 reduces the character count to its square root. With $J=\lfloor\log_2(n/m_0)\rfloor\ge1$, the absolute counter hypothesis implies $s\ge (J+1)t/2$ for positive $t$. The tree hypothesis gives $8s\ge D_0(q-1-\log_2(2s+2))$ even without the size condition on $q$.

Section 12.1 determines the exact range of switch parity probabilities over all laws that agree with uniform input on every $k$ full blocks. Its diameter is within a factor four of the absolute remainder at depth $k$ for the example in that section.

Section 12.3 constructs a different explicit generator, using a visible seed and two check bits. For $b=O(L)$ and sufficiently large $n$, it retains the two-sided error and seed orders while violating both resampling requirements. The first child of the root has no neighboring support points for any $2\le q\le L^2$. The result leaves the subquadratic seed question at error $1/n$ unresolved.

## Lean 4 formalization

The [reindexed companion](WidthFour-lean4-e2e.tar.gz) contains proofs of Theorems 1.1, 10.1 and 11.1 and Lemmas 2.1, 3.1, 4.1, 5.1 and 7.1. Its `SCOPE.md` maps each statement to its hypotheses and proof. Lemma 5.1 uses a first-collapse count and suffix erasure in place of marker overlap. The entropy bounds retain their exposure and subcoupling hypotheses.

The eight numbered statements are unchanged. The proof sources, exported declarations and two kernel replay records are those of the [archived version](https://doi.org/10.5281/zenodo.25780530). The current source digest, line references and finite checks are recorded separately from the historical evidence. The sharper inequalities and the constructions in Sections 12.1 and 12.3 have proofs in the paper only.

The proof of `trade_coordinate` identifies the computed bit with the corresponding coordinate of the mathematical generator on every seed. The theorem `binary_decoder` bounds time and work space in the register model, including the cost of scanning a binary precision input most significant digit first, with an end indicator. This model counts the bits needed to determine the precision clipped at $n$. The separate Python checks test finite examples. They give no general equivalence proof for `generator.py`.

## Compute a coordinate

Use Python 3.8 or later. Both programs use only the standard library. From this directory, run

```sh
python3 -B - <<'PY'
from generator import seed_length, output_bit

n, b = 1024, 4
seed = 13
print(seed_length(n, b))
print(output_bit(n, b, seed, 0))
PY
```

The example prints `641` and `1` on successive lines. For a random output draw one uniform integer in $[0,2^s)$ and reuse it for every index `i` from `0` through `n-1`. Seed fields are read from low to high bits. Appendix A.4 gives the coordinate conventions.

The main sampler has a deliberately large cutoff of $g\ge 2^{20}$ and additional parameter tests. Feasible input lengths use the ordinary XOR tree or direct copying. If the ordinary tree would consume at least $n$ seed bits, the output is the seed itself.

## Check and rebuild

Run the checksum check on the distributed files before recompiling. The manifest includes the revised source, the archived PDF, both Python files, the formal companion, this guide and the metadata files. On systems with GNU Coreutils, `sha256sum -c SHA256SUMS.txt` is equivalent.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

Keep `generator.py` beside `verify.py`. The verifier checks the SHA-256 digest of that decoder and loads the checked bytes even in isolated mode. The checks use exact arithmetic on finite examples.

| Location | Selected finite checks |
| --- | --- |
| Sections 2–4 | Indexed leaf parities, stopped Fourier expansions, untouched literals, permutation interiors and mask counts |
| Sections 5–8 | Shared-budget identities, list truncations, affine bridges, signed telescope and factorial remainders |
| Sections 9–12 | Counter spectra on 6, 12 and 18 bits, weighted edges, matchings, form quantifiers, scalar tests, joint laws and lifted subcouplings |
| Section 12.1 | Switch containment probabilities and both parity extrema by independent enumeration of moment supports |
| Section 12.3 | All single-bit changes of the visible seed and all nonconstant characters of the two checks and three inner bits in a four-dimensional field |
| Appendix A | Decoder clipping at 641 bits, ordinary tree paths, a reduced layout with all field types, unscaled layout sizes and parameter checks |

The small field in the separation test checks the algebra below the dimension needed for the error bound. The reduced layout deliberately sets $n=7,L=4,g=8$ and bypasses the public branch decision. The three full size calculations at $L=256,278,534$ do not allocate the corresponding fields. The all-length proof, the entropy bounds and the resource estimates are analytic. The checks do not exercise the public main branch end to end.

The bibliography is included in the LaTeX source. To rebuild separately with Tectonic, run

```sh
mkdir -p build
tectonic --outdir build main.tex
```

The [citation file](CITATION.cff) identifies the software. The [Zenodo metadata](.zenodo.json) describes the preprint. The license is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
