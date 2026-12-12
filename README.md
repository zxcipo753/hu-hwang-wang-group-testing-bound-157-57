# A lower bound for adaptive group testing beyond the counting threshold

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 12, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · [Repository](https://github.com/zxcipo753/hu-hwang-wang-group-testing-bound-157-57) · MIT license

[The manuscript](main.tex) studies noiseless adaptive tests that report whether a pool contains at least one defective. The tester knows that exactly $d$ of the $n=d+g$ labels are defective. Write $M(d,n)$ for the minimum worst-case number of tests.

## Results

**Theorem 1.** For $d\ge 1$ and $1\le g\le 2d$,

$$
M(d,d+g)\ge \min\left\{d+g-1,\ 2d+\frac{43}{100}g-576\log_2(24g)-209\right\}.
$$

For each fixed $1<c<157/57\approx 2.754386$, individual testing is minimax for $d<n\le cd$ once $d$ is sufficiently large. Sufficient values of $d$ are 7,000,000 for $c=2.75$, 90,000,000 for $c=2.754$, and 420,000,000 for $c=2.7543$.

**Proposition 8** bounds the depth of a nonempty exact layer below by $\Phi-209$, where $\Phi=1152\log_2 N+1151\log_2 a+W$. Here $N$ counts the surviving candidates, $a$ is their common reference mass, and $W$ assigns a negative baseline to each label and credits to 20 types of clause blocks. Contracting a positive pair inside the tree uses exchangeability on the exact layer. A partition by the first positive part of a large query preserves all the clauses on the chosen family.

**Theorem 2.** Both classes below have the same exact minimax depths for every $d\ge1$.

| Number of labels | $d<n\le3d$ | $3d+1$ | $3d+2$ | $3d+3$ |
| --- | ---: | ---: | ---: | ---: |
| Worst-case tests | $n-1$ | $3d-1$ | $3d$ | $3d$ |

- **Proposition 9** permits arbitrary interleaving of splits of disjoint positive pools of any size. Its adversary gives the lower bound $L(d,g)=\min\{d+g-1,2d+\lfloor g/2\rfloor-1,3d\}$. Any unrestricted tree of depth at most $L(d,g)-j$ has a path with at least $j$ crossings costing two units under Rule 7.
- **Proposition 10** permits arbitrary overlaps with at most five labels in the union of unresolved positive clauses after the specified syntactic reductions. A fresh singleton is allowed even at width five. A finite table and an analytic extension establish the lower bound $L(d,g)$ through $g=2d+3$.

The unrestricted Hu–Hwang–Wang conjecture at $n=3d$ remains open.

## Earlier work

[Hu, Hwang and Wang (1981)](https://doi.org/10.1137/0602011) proved the $5/2$ bound and strict savings above $3d$, and conjectured individual optimality up to $3d$. Lemmas 3 and 4 in their Section 3 give the original positive-pair argument and the conditional transfer at fixed $g$. [Leu (2008, Lemma 2.8)](https://doi.org/10.1017/S1446181108000175) gives the pair equality without exterior clauses.

[Riccio and Colbourn (2000)](https://doi.org/10.11650/twjm/1500407300) obtained every fixed ratio below $\log_{3/2}3$ for sufficiently large $d$. The [December 10, 2026 working paper in Yolanda101/minimax-group-testing](https://github.com/Yolanda101/minimax-group-testing/blob/0529b290dde85ed7385f4d6ac3f02b4bf45c9589/paper/entropy-bound.md) reached $c_*\approx2.726414087135$. We use its product reference law, guarded private labels, relative-entropy inequality and extension of the isolated-pair identity to exterior clauses (Section 6, Lemma 3).

## Reproduction

Run [verify.py](verify.py) from the repository root with Python 3.9 or later. Both full runs use only the standard library.

```sh
OMP_NUM_THREADS=1 python3 -W error -I -B verify.py
OMP_NUM_THREADS=1 python3 -O -W error -I -B verify.py
```

Both runs end in `PASS` and produce byte-identical stdout with SHA-256 `7b0bacb73f9c7a8be5af7ad402a5f3c3c5e573c7c31fbf7e850f01ebfb5c0189`. The AST counts are `0/0/0/0` for `assert` statements, calls to `eval` or `exec`, floating-point literals or calls to `float`, and `try` statements, respectively. Required checks raise exceptions explicitly and never depend on `__debug__`.

The verifier checks 51, 1,376 and 26,041 local test patterns by size, the identities of all seven joined triples, and 1,320 interval bounds. Among the 116 single-block hit representatives, 51 hit one vertex, 51 hit two and 14 hit three. None hit more than three. The width-five graph has 180 states and 1,713 transitions, including 160 extra fresh-singleton transitions. The verifier checks 852,699 Bellman inequalities, unrestricted instances at $3d$ and $3d+1$ through $d=4$, 602 isolated-pair instances, and negative controls.

The separate disjoint-pool search tests one member of each newly positive pair immediately and evaluates both outcomes. It matches Theorem 2 at all four sizes from $3d$ through $3d+3$ for $1\le d\le50$ (321,488 cached states). Appending `--fast` to either command limits only this search to $1\le d\le10$ (3,575 cached states). Both counts include infeasible calls. The manuscript proves the reductions, inductions and extension outside the finite rectangle.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
