# A three-eighths lower bound for monotone graph properties

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verifier](verify.py) · [Repository](https://github.com/zxcipo753/deterministic-graph-evasiveness-three-eighths-lower-bound)

Qian Peng is the sole corresponding author ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)).

## Result

Let $f$ be a nonconstant monotone property of simple undirected graphs on $n$ labelled vertices, invariant under all vertex permutations. Let $D(f)$ be the minimum worst-case number of individual adjacency queries used by a deterministic decision tree. For every $n\ge 8$, let $q$ be the largest prime power $p^a\le n/4$ with $a\ge 1$. Theorem 1 proves

$$
D(f)\ge 6q^2+q-1.
$$

Uniformly over the properties at each order, this gives $D(f)\ge 3n^2/8-O(n^{1.525})$, or at least a $3/4-o(1)$ fraction of all pairs. The finite bound holds for every indicated order. The exponent in the asymptotic estimate uses the [Baker–Harman–Pintz prime-gap theorem](https://doi.org/10.1112/plms/83.3.532). The full Aanderaa–Karp–Rosenberg conjecture, $D(f)=\binom n2$, remains open.

## Reproduce the finite verification

Run the commands below from the directory containing this README. The verifier uses Python 3.8 or later and the standard library. It needs no data files, network access, external solver or LaTeX installation. It was tested with Python 3.9.6 and 3.12.16.

```sh
python3 -I -B verify.py
```

A successful run exits with status 0 and ends with `PASS: finite checks only. See main.pdf for the general argument.` A failed check raises an exception and exits nonzero.

| Check | Expected result |
| --- | --- |
| Four-vertex graph properties | All 22 nonconstant increasing tables have nonzero alternating sum |
| Table 1 in Section 4 | 32,768 labelled masks, 1,992 symmetry types, 13 rows, 736 signed terms |
| Implications before branching | 240 forced zeros, 324 forced ones, 118 undecided types in the equations |
| All 13 sums constrained to zero | 339 nodes, 170 contradictory leaves, maximum branch depth 22 |
| One equation omitted at a time | 13 witnesses, each with only the omitted sum nonzero |
| Pair orbits in Section 5.1 | All 16 actions agree for $q=2,3,4,5$ and $t\in\{1,q\}$ |
| Nine-vertex example in Section 5.2 | Core sums $0,0,1,1$ for neither attachment, $a$, $b$, both |
| Orders 8 through 124 outside $4q\le n\le 5q$ | 11, 26 and 27, proved separately in Section 6 |
| Elementary interval proof in Appendix C | 44 primes and all 30 residue classes checked |

The essential computer-assisted step is **Lemma 3**. The constant `TABLE` in `verify.py` encodes the thirteen rows of Table 1, with the leftmost slot as the low bit. The program constructs the equations from these data, propagates implications and explores both values of each unresolved pivot. The omission witnesses are Boolean tables and need not extend to graph properties.

Sections 2–6 prove how the finite comparison yields a bound for arbitrary orders. In particular, $q$ stays fixed from the original order. At a reduced order $4q+t$ with $1\le t\le q$, the paper proves the stronger bound $6q^2+qt-1$ under two hypotheses. An isolated vertex must force rejection and a universal vertex must force acceptance. Appendices A–C supply the orbit-complex argument, the finite-field facts and an elementary interval proof. The program checks finite calculations, leaving these general arguments to the text.

## Context and attribution

- [Scheidweiler and Triesch (2013)](https://doi.org/10.1137/120888703) obtained the general deterministic coefficient $1/3$. The improvement to $3/8$ is asymptotic. Individual orders may admit stronger bounds.
- [Miller (2013), Theorem 4.11](https://arxiv.org/pdf/1306.0110#page=67) gives the integer Euler-characteristic conclusion used in Lemma 2. Appendix A proves the needed case directly.
- [Vipul Naik, `notes/restriction-game.md`, §§5.3–5.5](https://github.com/vipulnaik/ark-conjecture/blob/5466c808cfe8d2ab29a3527a11924e02f130e4b4/notes/restriction-game.md#L104-L128) gives the conditional four-clique count $3n^2/8$ at $n=4q$ when the restriction changes value. The paper also handles acceptance of the disjoint cliques and orders with a remainder.
- [Sun and Wang, arXiv:2612.06110](https://arxiv.org/abs/2612.06110) prove a **randomized** bounded-error lower bound $R(f)=\Omega(n^{3/2})$. This citation is for context only. The deterministic theorem and verifier have no logical dependence on that preprint.

## Check file integrity and rebuild the paper

Check the five recorded digests with either command.

```sh
shasum -a 256 -c SHA256SUMS.txt
# On systems with GNU Coreutils
sha256sum -c SHA256SUMS.txt
```

The manifest covers `main.tex`, `main.pdf`, `verify.py`, `README.md` and `CITATION.cff`. It excludes itself and `.zenodo.json`.

The LaTeX source includes its bibliography. To rebuild alongside the distributed PDF with [Tectonic](https://tectonic-typesetting.github.io/) 0.17.0, run

```sh
mkdir -p build
TZ=UTC SOURCE_DATE_EPOCH=1798459200 tectonic --outdir build main.tex
```

Tectonic may fetch TeX resources on the first build. With the resources cached, add `-C` for an offline build. The fixed timestamp matches the release build. Other engine or package versions may produce different PDF bytes.

## Citation

Peiwei Wu and Qian Peng. *A three-eighths lower bound for monotone graph properties*. Version 1.0.0, December 28, 2026. <https://github.com/zxcipo753/deterministic-graph-evasiveness-three-eighths-lower-bound>

[Machine-readable citation](CITATION.cff) · [Zenodo metadata](.zenodo.json)

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
