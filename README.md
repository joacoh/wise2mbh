<p align="center"><a href="#" target="_blank"><img src="logos/logo_oficial.png" width="500" alt="WISE2MBH Logo"></a></p>

<p align="center">
<a href="#"><img src="https://img.shields.io/badge/version-2.0.2-white" alt="Version"></a>
<a href="https://github.com/joacoh/wise2mbh/actions"><img src="https://github.com/joacoh/wise2mbh/actions/workflows/python-package.yml/badge.svg" alt="CI"></a>
</p>

<div id="hi" align="center">
  <h2>
    Original Work
  </h2>
</div>

<p align="center">
<a href="https://doi.org/10.1093/mnras/stae1372"><img src="https://img.shields.io/badge/DOI-10.1093%2Fmnras%2Fstae1372-blue" alt="!Paper"></a>
<a href="https://doi.org/10.48550/arXiv.2405.18336"><img src="https://img.shields.io/badge/arXiv-arXiv%3A2405.18336-orange" alt="!arxiv"></a>
<a href="https://ascl.net/2409.017"><img src="https://img.shields.io/badge/ascl-2409.017-blue.svg?colorB=262255" alt="ascl:2409.017" /></a>
</p>

---

### About

**WISE2MBH** uses infrared photometric data from the *Wide-field Infrared Survey Explorer* (WISE) to estimate the mass of supermassive black holes (SMBH) and other galaxy properties such as star formation rate (SFR) and total stellar mass. This package/pipeline is currently maintained as a side-project. Updates will eventually be published in **[Hernandez-Yevenes et al. (in prep.)]()**

- Main publication: **[Hernandez-Yevenes et al. (2024), MNRAS, 531, 4503](https://doi.org/10.1093/mnras/stae1372)**

  If the results, discussion, and/or code are useful for your research, **please consider referencing us**:

  ```bibtex
  @ARTICLE{2024MNRAS.531.4503H,
        author = {{Hern{\'a}ndez-Y{\'e}venes}, J. and {Nagar}, N. and {Arratia}, V. and {Jarrett}, T.~H.},
          title = "{WISE2MBH: a scaling-based algorithm for probing supermassive black hole masses through WISE catalogues}",
        journal = {\mnras},
      keywords = {Astrophysics - Astrophysics of Galaxies},
          year = 2024,
          month = jul,
        volume = {531},
        number = {4},
          pages = {4503-4523},
            doi = {10.1093/mnras/stae1372},
  archivePrefix = {arXiv},
        eprint = {2405.18336},
  primaryClass = {astro-ph.GA},
        adsurl = {https://ui.adsabs.harvard.edu/abs/2024MNRAS.531.4503H},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
  }
  ```

---

### Installation

Requires Python >= 3.9. We recommend a dedicated virtual environment.

```bash
pip install git+https://github.com/joacoh/wise2mbh.git
```

**Dependencies:** `numpy>=1.23`, `astropy>=5.3.4`, `scipy>=1.12.0`, `pandas>=2.2.1`, `astroquery>=0.4.6`

To install with test dependencies:

```bash
pip install "wise2mbh[test] @ git+https://github.com/joacoh/wise2mbh.git"
```

To install a specific version (for example, the legacy stable `v1.0.1` before the v2.0 restructure):

```bash
# Legacy v1.0.1
pip install git+https://github.com/joacoh/wise2mbh.git@v1.0.1

# Any other tagged release (e.g. v2.0.0, v2.0.1, v2.0.2)
pip install git+https://github.com/joacoh/wise2mbh.git@v2.0.2
```

---

### Quick start

**CLI:**

```bash
# Serial pipeline
wise2mbh AllWISE_sample.fits -o output.fits

# Parallel with 8 workers
wise2mbh AllWISE_sample.fits -o output.fits --workers n_workers
```

**Python API:**

```python
from wise2mbh.pipeline import run_pipeline

result = run_pipeline("AllWISE_sample.fits", output_path="output.fits")
```

**Using individual functions:**

```python
import numpy as np
from wise2mbh import wise_to_logsm, bulge_to_mbh, w3_to_SFR

# Stellar mass from WISE photometry
log_sm = wise_to_logsm(w1abs=20.5, w1w2=0.25)

# SMBH mass from bulge mass (Schutte+2019)
log_mbh = bulge_to_mbh(np.array([10.5]), mc=True, n=1000)

# Star formation rate
log_sfr = w3_to_SFR(w3=6.0, w2w3=2.5, z=np.array([0.1]))
```

---

### Scripts and Tutorials

| Resource | Location |
|---|---|
| Serial pipeline | [`scripts/pipeline.py`](scripts/pipeline.py) |
| Parallel pipeline | [`scripts/pipeline-mp.py`](scripts/pipeline-mp.py) |
| Sample creator | [`scripts/query.py`](scripts/query.py) |
| Pipeline tutorial | [`notebooks/pipeline_tutorial.ipynb`](notebooks/pipeline_tutorial.ipynb) |
| Input sample tutorial | [`notebooks/inputsamp_tutorial.ipynb`](notebooks/inputsamp_tutorial.ipynb) |
| Documentation (WIP) | [GitHub Wiki](https://github.com/joacoh/wise2mbh/wiki) |

---

### Running tests

```bash
pip install -e ".[test]"
pytest tests/ -v
```

---

### What's new in v2.0.2

**Bug fixes:**
- Fixed parallel pipeline (`run_parallel_pipeline` / `--workers N`) failing with `KeyError: 'INTERNAL_ID'` and dtype mismatches by passing depured chunk slices to workers, matching output column dtypes, and safely skipping empty chunks
- Fixed `depure_sample` unconditionally overwriting existing `NED_TYPE` and `T` columns (now only missing/null/NaN values are filled)
- Fixed `ex` resolved-source check comparing against `bytes` literals instead of strings
- Fixed cancelling factor-of-10 unit conversion constants in `w3_to_SFR` (`1e-26` Jy→W and `1e7` W→erg/s)

**Packaging & documentation:**
- Fixed `pip install` command for test extras (`"wise2mbh[test] @ git+..."`)
- Updated `pyproject.toml` license field (`license = { text = "MIT" }`) for broader `setuptools` compatibility and fixed PyPI Astronomy classifier

**Testing:**
- Added pipeline unit and integration tests (`tests/test_pipeline.py`) covering `depure_sample`, `ex` string/bytes handling, and serial vs. parallel parity — test suite now has 64 tests

---

### What's new in v2.0.1

**Bug fix:**
- Fixed `bulge_to_mbh`, `w3_to_SFR`, and `w2w3_to_morph` MC mode producing wrong output shapes when called with 2D input arrays (the pipeline passes MC-sampled arrays to these functions, triggering a broadcasting bug that created 3D results and crashed the pipeline at the final outlier step)
- Unified serial and parallel pipelines into a single `wise2mbh` CLI — `--workers N` runs in parallel, omit or `--workers 1` for serial

**Testing:**
- Added 4 regression tests for 2D MC input — test suite now has 60 tests

---

### What's new in v2.0.0

This is a major update that modernises the entire codebase while preserving the scientific algorithm unchanged.

**Bug fixes:**
- Fixed `w3_to_SFR` ULIRG Monte Carlo branch using wrong coefficients
- Fixed `w2w3_to_morph`, `bulge_to_mbh`, `w3_to_SFR` MC mode broadcasting errors that produced wrong output shapes for multi-source inputs
- Fixed `get_correction_factor` variable shadowing in loop
- Fixed NED_TYPE bytes vs string comparison inconsistency in pipeline
- Fixed quality flag construction to handle short `qph` strings gracefully
- Pipeline now saves output automatically (save code was previously commented out)

**Performance:**
- `clipping_dist` vectorised (was using Python `while`-loops per source)
- `array_montecarlo` vectorised with numpy broadcasting (was using list-append pattern)

**Architecture:**
- Core pipeline logic extracted into `wise2mbh/pipeline.py` as reusable functions
- `run_pipeline()` callable function with configurable parameters
- Serial and parallel scripts are now thin wrappers around the shared core
- Parallel pipeline uses `multiprocessing.Pool` with shared chunk logic
- Input validation and error handling before processing
- `logging` module replaces `print()` for proper verbosity control

**Package modernisation:**
- Migrated from `setup.py` to `pyproject.toml` (PEP 621)
- Replaced deprecated `pkg_resources` with `importlib.resources`
- Type hints on all public functions
- numpydoc-style docstrings
- CLI entry point: `wise2mbh <input.fits> [options]`

**Testing & CI:**
- 56 unit tests covering all core functions (`tests/test_core.py`)
- CI updated: Python 3.10/3.11/3.12, Ubuntu/macOS/Windows matrix
- flake8 linting now fails the build on syntax errors

---

### Acknowledgements

- I greatly appreciate the support from my collaborators: **Neil Nagar** (MSc thesis advisor), **Thomas H. Jarrett (deceased)**, **Michelle E. Cluver** and **Vicente Arratia**.
- Also to **Yuri Kovalev**, **Angelo Ricarte**, **Dominic Pesce** and **Priyamvada Natarajan** for useful discussions during my internship in the Black Hole Initiative at Harvard and to **Yuhan Yao** for providing comparisons to put in the original paper.
- We, as a team, acknowledge funding from **ANID Chile via Nucleo Milenio TITANs (Project NCN19-058)**, **Fondecyt Regular (Project 1221421)** and **Basal (Project FB210003)**. T.H.J. acknowledges support from the **National Research Foundation (South Africa)**.
- All lookup tables were produced by T.H.J and come originally from the publication: [A New Wide-field Infrared Survey Explorer Calibration of Stellar Mass](https://iopscience.iop.org/article/10.3847/1538-4357/acb68f/meta) in ApJ. The original TBL files can be found in the `wise2mbh/kcorrections` folder. If you only need those tables, please consider citing that publication instead of WISE2MBH.
- Logos were made by **Benjamin Ramirez**, a very good friend of mine! You can contact him on [Instagram](https://www.instagram.com/2nt3_/).
