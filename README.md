# On the Odd Moments of Six- and Seven-Dimensional Box Integrals

Reproduction archive for manuscript version 1.6. The supplied manuscript PDF is available in the [v1.6 release](https://github.com/ShallowsRoaming/odd-moments-box-integrals/releases/tag/v1.6). [Paper on alphaXiv](https://www.alphaxiv.org/abs/2612.odd-moments-box-integrals).

The manuscript establishes a hyperdegree bound of three for the box integrals B₆(s) and B₇(s) at every nonpolar odd integer s, using meromorphic continuation outside the convergence domain. For convergent odd moments it gives terminating sums for the rational coefficients of a fixed basis expressed in logarithms and classical polylogarithms at algebraic arguments. It includes explicit formulas for B₆(1) and B₇(1) and algebraic and interval certificates for the branch data.

GPT generated the manuscript, mathematical derivations, proofs, computational certificates, and programs. The manuscript carries no human author byline and awaits independent review by human mathematical experts. OpenAI has no official role in this research.

## Files

| Path | Contents |
| --- | --- |
| `main.tex` | Complete LaTeX manuscript, including bibliography and certificate appendix |
| `anc/` | Odd-moment evaluators, reference series, and six-dimensional certificates |
| `anc/box7_certificate/` | Seven-dimensional evaluator and certificates |
| `anc/review/` | Exact checks of coefficients, low-weight terms, degeneracies, and formula structure |
| `requirements.txt`, `verify.sh` | Pinned Python dependencies and verification entry point |

The finite evaluators store the branch corrections in their `LOG_BRANCH` and `POLY_BRANCH` tables. The audit modules also supply symbolic path arguments used by the certificate scripts.

## Environment and evaluation

Use Python 3.12 and Bash (including Git Bash on Windows). In an activated Python virtual environment, run from the repository root with assertions enabled.

```sh
python -m pip install -r requirements.txt
python anc/odd_moments_finite.py 6 1
python anc/odd_moments_finite.py 7 1
python anc/odd_moments_finite.py 7 3 --dps 90
```

The positional arguments are the dimension and the exponent. The evaluator accepts odd integer exponents s > −n. It prints the finite-formula value alongside a reference-series value for numerical comparison. The printed difference is a numerical diagnostic.

To build the manuscript, use pdfLaTeX from TeX Live with the AMS classes and packages, Latin Modern, mathtools, booktabs, geometry, xcolor, and hyperref installed. Run `pdflatex -halt-on-error main.tex` until cross-references stabilize.

## Computational certificates

```sh
bash verify.sh quick
bash verify.sh
```

The quick suite checks rational coefficients, compares the stored branch tables exactly, and runs numerical comparisons and the three evaluations above. The full suite also runs the exact structure checks and the algebraic, root, logarithm, and polylogarithm branch certificates for both dimensions. The polylogarithm path certificates can take substantially longer than the quick checks. The manuscript appendix describes the scope of each certificate.

The v1.6 manuscript compiled to 26 pages with pdfLaTeX. The quick suite passed on Windows with Python 3.12.12 and the pinned dependencies. The full certificate suite was not rerun for this release.

## Licensing

The manuscript and its LaTeX source (`main.tex`) are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). For attribution, cite the title, version, and manuscript link above.

The Python code in `anc/` and the verification script `verify.sh` are licensed under the [MIT License](LICENSE-CODE). This license also applies to the same code in the v1.3 release. The Python dependencies are installed separately under their respective licenses.
