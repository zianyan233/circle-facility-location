# An 11/8-Approximation and Exact Certificates for Strategyproof Facility Location on a Circle

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24922314.svg)](https://doi.org/10.5281/zenodo.24922314)

Yuanhongde Wang · December 7, 2026 · Computer Science and Game Theory (cs.GT) · [ORCID](https://orcid.org/0009-0002-0915-1481)

Draw fifteen agents independently with replacement. Start from a uniform point on the circle, scan clockwise, and choose the seventh or ninth sampled report with equal probability. For every population size, the rule is strategyproof in expectation and its expected total geodesic distance is at most **11/8 times optimal**. The upper bound improves the uniform 3/2 guarantee of Chan, Lin, and Wang. [Paper (PDF)](paper/main.pdf) · [TeX source](paper/main.tex) · [Prior 3/2 theorem](https://arxiv.org/abs/2609.12792v2)

## Results and scope

| Domain | Certified result |
| --- | --- |
| Continuous circle, every population | The fifteen-slot rule has a 52-leaf certificate for 11/8. The uniform-cut median of nine (PCD on the sampled slots) has a 151-leaf certificate for 6891/5000. Independent enumeration of 57,940,519 count vectors gives the same nine-slot rule the weaker bound 887432267657/635627275767 < 7/5. |
| Unrestricted continuous circle | The 122-point dual proves a four-agent lower bound of 21784962455/19999999792, approximately 1.08924813. It applies to the uniform problem and all multiples of four. |
| Symmetric random-cut rank laws | The continuous optima at four, five, and six agents are 5/4, a degree-five algebraic number approximately 1.24583432, and 11/2 − 3√2, respectively. Theorem 4.1 specifies the five-agent weights and exact value. |
| Unrestricted finite cycles | Matching rational primal and dual certificates for every combination of 8, 12, 16, or 24 sites with four, five, or six agents. The lower endpoints transfer to the continuous circle. |
| Two facilities | Global Pair is SP on the continuous circle at three through six agents. Its tight continuous total-cost ratios at four through six agents are 2, 9/4, and 12/5. The transcript also gives its twelve exact grid ratios and maximizing profiles. |

The unrestricted continuous optimum for each fixed population of at least three agents remains open. The exact worst-case ratios of both sampled rules remain open. The finite-cycle optima and fixed-population rank-family optima are proved within their stated domains. [Exact results](scripts/results.txt)

## Reproduce the exact checks

On 64-bit Linux use Python 3.10 or later, GNU C++ with C++17 and 128-bit integer support, and the GMP C/C++ development libraries. The numeric replay uses the Python standard library. From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1
mkdir -p .build
python3 -B scripts/verify_all.py > .build/results.txt
diff -u scripts/results.txt .build/results.txt
```

The entry point runs the independent Python and C++ implementations, compiles temporary executables, validates the certificates offline, and exits on a failed check. Run Python with assertions enabled. `diff` exits zero when all output agrees byte-for-byte.

| Proof component | Files in `scripts/` |
| --- | --- |
| Semicircle counts, simplex subdivision, elevated PCD bound | `bernstein_bound.py`, `bernstein_rank.cpp`, `verify_sample.py`, `sample_certificate.cpp` |
| Continuous ranks, copositivity, algebraic signs and witnesses | `rank_attribution.py`, `exact_rank_ratio.py`, `rank_optimal.py` |
| Finite-cycle matching certificates | `cycle.py`, `certify_grid.py`, `certificates/C*_n*.json.gz` |
| Continuous four-agent lower certificate | `fine_dual.py`, `fine_certificates/C122_n4.json.gz` |
| Global Pair incentives and welfare | `pair_sp.cpp`, `pair_ratio.cpp`, `pair_ratio.py`, `two_facility.py` |

Each finite primal stores an integer weight per vertex of each stabilizer orbit. Normalization gives an exact lottery. The verifier reconstructs all profiles and single-agent moves, compares rational costs, then computes a dual lower bound from the deposited nonnegative row weights. The sparse fine-grid dual supplies explicit profile isometries. Regenerating the adaptive polynomial certificates needs only their published parameters. [Verification transcript](scripts/results.txt)

## Lean 4

The module uses Lean 4.33.1 and mathlib at revision `0df444a360eaa60ab8c11dca51a86af692955474`. It proves the fifteen-sample binomial CDF identity, reflection, monotonicity and weight normalization, the derivative and convexity inequalities, all eight four-agent quadratic bounds, the ratio comparisons, and the short-arc limiting lower bounds. The paper supplies the geometric arguments. The exact checkers above handle the Bernstein trees, LP data, and Global Pair cell enumerations. [Lean source](lean/CircleFacilityLocation.lean) · [Axiom transcript](lean/verification.log)

To use the prebuilt mathlib environment from the original verification, run from the repository root

```sh
mkdir -p .build
PATH="$HOME/.elan/bin:$PATH" lake --dir "$HOME/open-math-agents/.oma/formal-conjectures" env lean lean/CircleFacilityLocation.lean > .build/lean.log 2>&1
diff -u lean/verification.log .build/lean.log
```

For a fresh machine with Elan, the pinned Lake project can fetch its dependencies once. Run inside `lean/`

```sh
lake update
lake exe cache get
lake env lean CircleFacilityLocation.lean
```

## Build the paper

With pdfLaTeX and BibTeX, run inside `paper/`

```sh
pdflatex -halt-on-error main.tex && bibtex main && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex
```

The build status records the checked counts, tools, and size. The paper acknowledges generative AI assistance and specifies which statements Lean and the exact verifiers check. [Build status](BUILD_STATUS.txt) · [Correspondence drafts](docs/author_email_draft.md)

## Citation and licenses

Cite Yuanhongde Wang, *An 11/8-Approximation and Exact Certificates for Strategyproof Facility Location on a Circle* (2026), DOI: [`10.5281/zenodo.24922314`](https://doi.org/10.5281/zenodo.24922314). The code, certificates, and repository materials outside `paper/` use the MIT License. The paper, including its TeX, bibliography, and PDF, is © 2026 Yuanhongde Wang and licensed under Creative Commons Attribution 4.0 International. [Citation metadata](CITATION.cff) · [MIT License](LICENSE) · [Paper license](paper/LICENSE)
