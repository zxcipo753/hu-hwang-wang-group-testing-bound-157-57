# Individual testing below 2.984575d in adaptive group testing

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485) · December 12, 2026  
[Manuscript](main.tex) · [Correspondence](mailto:qianpeng@student.unimelb.edu.au) · [MIT license](LICENSE)

Exactly $d$ of $n$ labels are defective. A noiseless test reports whether a chosen pool contains a defective. Let $M(d,n)$ be the minimum worst-case number of adaptive tests needed to identify all defectives. Individual testing takes at most $n-1$ tests.

## Results

**Theorem 1.** For every fixed $1<c<c_0$ and all sufficiently large $d$, individual testing is minimax throughout $d<n\le cd$. With binary logarithms and the unique root $p_0\in(0,1/2)$ of $8p_0^3-24p_0^2+25p_0-4=0$,

$$
c_0=1+\frac{-\log p_0-1}{1+\log(1-p_0)}=2.984575189282555\ldots .
$$

At the conjectured boundary, $M(d,3d)\ge 2.989366d-O(\sqrt{d\log(2d)})$. The proof chooses a new law for the free label left by a contracted pair. Untouched components absorb the change in the defective count. Table 1 gives eleven explicit thresholds, including $n\le 2.98d$ for $d\ge 360{,}000{,}000$.

**Theorem 2.** A second count at the exact mode uses two changes of probability law. Three of the ten sufficient thresholds in Table 2 are

| Range | Sufficient $d$ for $M(d,n)=n-1$ |
| --- | ---: |
| $d<n\le 2.85d$ | 480 |
| $d<n\le 2.90d$ | 920 |
| $d<n\le 2.95d$ | 6,500 |

**Theorem 3.** Throughout the entire conjectured range $1\le d<n\le3d$, every adaptive testing tree of width at most $w$ (bounding at each query the undetermined previously touched labels plus the newly touched labels) has worst-case height at least $n-O(n^{2/3}w^{1/3})$, ruling out linear savings from any sublinear-width protocol.

**Sharp local ceilings.** For a unit charge on one positive triple and arbitrary exterior laws, three adaptive probes followed by finite disclosure force the sharp ratios $2.9672750456129\ldots$ with a projected spare and $c_0$ with a newly chosen spare. Without a neighboring-triple charge, the path and single-triple rules of Section 9 attain their maximum $c(2^{-7/3})=2.9581661820\ldots$. These limits concern the specified proof methods. Equality at the limiting ratio $c_0$, the unrestricted Hu–Hwang–Wang conjecture at $3d$, and the unrestricted case $(9,27)$ remain open here.

## Earlier work

- F. K. Hwang, *A minimax procedure on group testing problems*, Tamkang J. Math. **2** (1971), 39–44. M. C. Hu, F. K. Hwang and J. K. Wang, [A boundary problem for group testing](https://doi.org/10.1137/0602011), SIAM J. Algebraic Discrete Methods **2** (1981), no. 2, 81–87. The latter paper posed the $3d$ conjecture and proved a saving above $3d$.
- P. Fischer, N. Klasner and I. Wegener, [On the cut-off point for combinatorial group testing](https://doi.org/10.1016/S0166-218X(98)00119-X), Discrete Appl. Math. **91** (1999), nos. 1–3, 83–92. D.-Z. Du and F. K. Hwang, [Combinatorial Group Testing and Its Applications](https://doi.org/10.1142/4252), 2nd ed., Series on Applied Mathematics 12, World Scientific, 2000.
- L. Riccio and C. J. Colbourn, [Sharper bounds in adaptive group testing](https://doi.org/10.11650/twjm/1500407300), Taiwanese J. Math. **4** (2000), no. 4, 669–673, Theorem 2.7, give every fixed ratio below $\log_{3/2}3$. M.-G. Leu, [A note on the Hu–Hwang–Wang conjecture for group testing](https://doi.org/10.1017/S1446181108000175), ANZIAM J. **49** (2008), no. 4, 561–571, gives the isolated-pair equality in Lemma 2.8.
- H. C. Jung, [Two boundary cases of the Hu–Hwang–Wang conjecture in adaptive group testing](https://doi.org/10.5281/zenodo.24975935), Zenodo, 2026, proves $M(7,21)=20$ and $M(8,24)=23$.
- Yolanda101, [A weighted Kraft inequality for adaptive group testing](https://github.com/Yolanda101/minimax-group-testing/blob/0529b290dde85ed7385f4d6ac3f02b4bf45c9589/paper/entropy-bound.md), December 10, 2026. Theorem 1 gives the limiting ratio $2.72641408713\ldots$. Section 6, Lemma 3 extends pair contraction to exterior clauses.

## Reproduction

Run both standalone programs from the repository root with Python 3.9 or later. Only the standard library is required.

```sh
OMP_NUM_THREADS=1 python3 -W error -I -B verify_hhw_29846.py
OMP_NUM_THREADS=1 python3 -O -W error -I -B verify_hhw_29846.py
OMP_NUM_THREADS=1 python3 -W error -I -B verify_hhw_finite_thresholds.py
OMP_NUM_THREADS=1 python3 -O -W error -I -B verify_hhw_finite_thresholds.py
```

For each file the two modes produce identical stdout ending in `PASS` and report `AST 0 0 0 0`. The SHA-256 digests cover the complete stdout, including the final newline.

- [verify_hhw_29846.py](verify_hhw_29846.py) checks 326 path products, 25,000 multi-component inequalities, 28 mask trees and 11 thresholds. It rejects 25 negative controls.  
  `7602735bb58c58588fffccf3572be8cc96b0805fabfb95f2cc636216e0f912ad`
- [verify_hhw_finite_thresholds.py](verify_hhw_finite_thresholds.py) checks 151 path products, the double-tilt inequalities, the path-charge ceiling and 10 thresholds. It rejects 16 negative controls.  
  `bbdfe79fc9ff94bb57f19d8f0df844fec2830d736a4cf7d0466ad45c9c8b3f99`

Each program also checks 10,457 small clause families, 42,075 clause additions, 21,073 queries on 1,288 states, six four-arm configurations and all 27 supports in a depth-five crossing tree. Section 10 distinguishes these finite checks from the analytic proofs for arbitrary sizes and Theorem 3. There is no proof-assistant formalization.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
