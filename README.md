# Sharp prefactors in radial Fourier concentration and a bound for the volume of the negative set

**janahesse580 · v1.0.0 · 2026-12-27 · Research preprint · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/radial-fourier-concentration/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25691975](https://doi.org/10.5281/zenodo.25691975)

**[Read the paper](paper/radial.pdf)** (21 pages) · [LaTeX](paper/radial.tex) · [Literature comparison](docs/radial-comparison.md)

## Results

Use the Fourier kernel $\exp(-2\pi i x\cdot\xi)$ and write $G$ for Catalan's constant. **Theorem 1.1** gives the sharp equivalent

$$
\sup_{h\ \mathrm{radial}}\frac{\|h\|_2^2}{\|h\|_1\,\|\widehat h\|_1}
\sim C\, n^{-1}e^{-\kappa n},\qquad
\kappa=2G/\pi-(\log 2)/2.
$$

The supremum uses nonzero functions with both norms finite. The unrestricted radial constant is $36.873521636\ldots$. Each pointwise nonnegativity requirement on the function or its transform multiplies it by $2/\pi$. Imposing both gives $14.944275428956\ldots$. [Edwin, Theorem 1.4](https://arxiv.org/abs/2611.08224v4) already establishes the radial exponential rate and provides the base outer function. The paper sharpens the polynomial factor and determines the constants.

* **Theorems 1.2 and 4.1** determine the leading constant for Gaussian testing and give a relative entropy bound in terms of the two radial mass distributions. The entropy has the target distribution as its first argument. The proof suppresses each fixed higher harmonic, then takes a limit in the harmonic cutoff.
* **Theorems 9.1 and 9.2** treat weighted powers, inner balls and truncated inverse powers. The last equivalent is uniform for every $p\ge1$ at a fixed $0<v<2/\pi$, with radius squared $nv/(2\pi)$ and power $np$.
* **Theorem 10.1** gives the sharp loss for fixed budgets on the two means of $2\pi|x|^2/n$ in the nonnegative class. At the symmetric test point the smallest budgets with no loss are both $3/4$. The proof controls signs and moments on the entire half-line.
* **Theorem 11.1** gives a second term for a lower bound on the equivalent radius of the entire strict negative set of a real radial function. This includes an unbounded union of disjoint shells. The matching comparison for the **nonpositive** set in the radial eigenfunction problem uses external results of [Lewis](https://hexagonmath.org/pdf/2612.00838v2) and [Xu](https://arxiv.org/abs/2612.29909v1). The nonradial case of Edwin's Problem 1.5 remains open.

## Numerical checks

[check_radial.py](code/radial/check_radial.py) integrates the constants in angle coordinates at 55 decimal digits of working precision. It checks a family of moment optimizers, twelve Airy residues, 48 complex square completions, four vertical lines through the real saddle, and samples of inverse transforms near and beyond the transition. An auxiliary Airy kernel test uses up to 65,536 nodes. The log retains the raw double-precision discrepancy, which can change sign, and the result after refining the first 36 terms. These numerical checks do not prove an asymptotic formula, a sampling theorem or a global sign.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Sharp prefactors in radial Fourier concentration and a bound for the volume of the negative set*. Version 1.0.0. Zenodo. [10.5281/zenodo.25691975](https://doi.org/10.5281/zenodo.25691975).
