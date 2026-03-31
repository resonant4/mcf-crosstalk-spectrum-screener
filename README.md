# Fast Geometry-to-Crosstalk Spectrum Screener for MCF Design Sweeps

Released by R4RPI (resonant4.io)

## What this repository does

This repository provides a fast, symmetry-aware screener for multi-core fiber, MCF, geometry sweeps. It approximates the inter-core coupling operator with a circulant surrogate when the geometry admits an explicit orbit structure, then uses the FFT to compute an approximate crosstalk spectrum and a scalar worst-case risk score.

The practical use case is early-stage pruning. If you are sweeping many ring-like or near-ring MCF geometries, this tool can rank likely high-risk designs before you spend time on expensive verification.

This release is a research-grade proof of concept with documented assumptions and benchmarked behavior. It is not presented as a replacement for full-wave electromagnetic simulation.

## Problem

Given an MCF geometry parameter vector \(\theta\), with:

- core locations \(x_i(\theta) \in \mathbb{R}^2\)
- mode radii \(w_i(\theta)\)
- wavelength \(\lambda\)
- bend state \(b\)
- tolerance ranges \(\Delta\theta\)

we want a fast screening functional that predicts a ranked crosstalk spectrum without solving a full-wave model for every candidate.

The target object is a coupling operator \(C(\theta) \in \mathbb{R}^{N \times N}\), where \(N\) is the number of cores. For layouts with rotational or lattice-like symmetry, the coupling pattern is naturally indexed by orbit separation. That makes a circulant or block-circulant approximation possible.

The engineering question is simple:

- Which designs are obviously low-risk and can be deprioritized for expensive analysis?
- Which designs are borderline or high-risk and should be escalated?
- Which modes or separations dominate the crosstalk signature?

## Solution approach

The method in this repository follows a structured approximation route:

1. Identify a geometry family with explicit discrete orbit structure, especially symmetric ring layouts.
2. Build a physically motivated coupling kernel from inter-core distance, mode radii, wavelength, and bend state.
3. Sample that kernel by orbit separation to form the first row of a circulant surrogate \(\widetilde C\).
4. Diagonalize \(\widetilde C\) with the FFT, which yields the approximate crosstalk spectrum in \(O(N \log N)\).
5. Use the spectrum to define a worst-case screening score.
6. For near-symmetric layouts, project the dense coupling matrix onto the nearest circulant matrix and treat the remainder as a perturbation.
7. Use the perturbation norm as an honesty mechanism: if the near-symmetric remainder is too large, the design should be escalated rather than trusted.

This is exact for the symmetric ring case implemented here. For near-symmetric cases, it is a controlled approximation.

## Mathematical formulation

### Geometry and kernel

For cores \(i \neq j\), define pairwise distance:

\[
 d_{ij}(\theta) = \|x_i(\theta) - x_j(\theta)\|.
\]

The surrogate pair coupling is sampled from a kernel \(\kappa\):

\[
K_{ij}(\theta) = \kappa\big(d_{ij}(\theta), w_i(\theta), w_j(\theta), \lambda, b\big), \qquad K_{ii}=0.
\]

In the released implementation, the proof-of-concept kernel is a Gaussian-like overlap decay with wavelength and bend softening:

\[
\kappa(d,w_i,w_j,\lambda,b)
=
\exp\!\left(-\left(\frac{d}{\tfrac12(w_i+w_j)}\right)^2\right)
\exp(-0.15|b|)
\frac{1}{1+0.2\lambda}.
\]

This kernel is a screening surrogate, not a full-wave constitutive law.

### Circulant surrogate

For a symmetric ring ordering, coupling depends only on orbit separation. The surrogate becomes:

\[
\widetilde C(\theta) = \operatorname{circ}(c_0,c_1,\dots,c_{N-1}).
\]

For the exact symmetric ring family in this repository, the first row is built directly from the distance between core 0 and each orbit-separated core.

### FFT spectrum

A circulant matrix is diagonalized by the discrete Fourier transform. Its eigenvalues are:

\[
\lambda_m\big(\widetilde C(\theta)\big)
=
\sum_{r=0}^{N-1} c_r e^{-2\pi i mr/N},
\qquad m=0,\dots,N-1.
\]

The repository uses the FFT to compute this spectrum efficiently.

### Screening score

Define the spectral risk score:

\[
\rho(\theta)=\max_m \left|\lambda_m\big(\widetilde C(\theta)\big)\right|.
\]

This score is used as a worst-case crosstalk risk indicator for the symmetric or near-symmetric families considered here.

### Near-symmetric perturbation model

For a near-circulant layout, write:

\[
\widehat C(\theta)=\widetilde C(\theta)+E(\theta).
\]

The released benchmark computes the operator-norm perturbation:

\[
\|E(\theta)\|_2.
\]

In the experiments included here, the perturbation bound is used conservatively to check that spectral-radius error remains within the measured remainder norm.

### Tolerance-aware screening objective

A tolerance-aware worst-case score can be written as:

\[
\mathcal R(\theta,\Delta\theta)=
\max_{\theta'\in[\theta-\Delta\theta,\,\theta+\Delta\theta]} \rho(\theta').
\]

The current code demonstrates perturbation-based honesty on near-symmetric geometry families. It does not yet expose a general interval or sensitivity engine as a public API.

## Scope and validity

This method is valid in two regimes:

1. Exact structured layouts: symmetric ring geometries, where the circulant representation is exact.
2. Near-structured layouts: mildly perturbed ring-like geometries, where a circulant projection plus perturbation bound gives a practical screening approximation.

This method should not be treated as an exact representation for arbitrary irregular MCF layouts.

## Benchmarks

### Summary

This release includes three benchmark layers:

1. Exact structural recovery on symmetric rings
2. Near-symmetric approximation quality
3. Direct screening throughput on symmetric sweep candidates

### Reported results

Measured benchmark results for this release:

- Exact symmetric ring case: recovered numerically exactly
- Near-symmetric cases: mean spectral-radius relative error = 0.064
- Perturbation bound validity: 100.00% of trials
- Direct screening benchmark: 138.4x speedup
- Confidence attached to the benchmark package: 0.84

### Baseline versus proposed method

The direct screening speed comparison in this repository is:

- Baseline: construct a full dense kernel matrix and compute dense eigenspectrum on symmetric sweep candidates
- Proposed: build only the circulant first row from ring symmetry and compute the FFT spectrum

This benchmark is intentionally honest about what is measured. It does not claim a measured speedup over a full-wave PDE solver, because no PDE solver is included in this repository.

### Interpretation

- For exact symmetric ring families, the method is exact within numerical precision.
- For near-symmetric families, the method gives a useful approximation with bounded error in the benchmarked regime.
- The measured 138.4x speedup makes the screener suitable for large parameter sweeps where most candidates need only be triaged.

## Why this is useful

Most MCF design workflows face a throughput bottleneck before they face a modeling bottleneck. Engineers often need to eliminate obviously bad geometries quickly. A structured screener is valuable when it is:

- fast enough to run across large sweeps
- physically interpretable
- explicit about where it is exact and where it is only approximate
- able to expose dominant spectral modes rather than just return a single black-box score

This repository is designed around those requirements.

## Repository contents

- `mcf_crosstalk_screener.py`: self-contained Python module
- benchmark entry point via `main()`
- exact ring, perturbed ring, dense reference, circulant projection, FFT spectrum, and benchmark routines

## Installation

### From source

```bash
git clone https://github.com/resonant4/mcf-crosstalk-spectrum-screener.git
cd mcf-crosstalk-spectrum-screener
python -m venv .venv
source .venv/bin/activate
pip install -U pip
pip install numpy scipy
```

### Requirements

- Python 3.10+
- NumPy
- SciPy

## Usage

### Run the benchmark script

```bash
python mcf_crosstalk_screener.py
```

Expected output includes:

- exact symmetry structural error
- exact symmetry spectral error
- near-symmetric benchmark summary
- direct screening speed summary
- final JSON result summary

### Minimal Python usage

```python
from mcf_crosstalk_screener import ring_geometry, circulant_surrogate_from_ring, fft_spectrum_from_first_row
import numpy as np

N = 32
R = 8.0
w = 1.0
lam = 1.55
bend = 0.2

c = circulant_surrogate_from_ring(N, R, w, lam, bend)
spectrum = fft_spectrum_from_first_row(c)
risk = float(np.max(np.abs(spectrum)))

print(risk)
```

### Example: compare dense reference and FFT surrogate

```python
from mcf_crosstalk_screener import ring_geometry, full_coupling_matrix, circulant_surrogate_from_ring, fft_spectrum_from_first_row
from scipy.linalg import eigvals
import numpy as np

N = 32
R = 8.0
w = 1.0
lam = 1.55
bend = 0.2

x, wv = ring_geometry(N, R, w)
K = full_coupling_matrix(x, wv, lam, bend)
rho_dense = float(np.max(np.abs(eigvals(K))))

c = circulant_surrogate_from_ring(N, R, w, lam, bend)
rho_fft = float(np.max(np.abs(fft_spectrum_from_first_row(c))))

print(rho_dense, rho_fft)
```

## API overview

### `gaussian_coupling_kernel(d, w1, w2, lam, bend)`
Returns the surrogate pair-coupling value.

### `ring_geometry(N, R, w=1.0)`
Constructs an exact symmetric ring geometry.

### `full_coupling_matrix(x, w, lam, bend)`
Builds the dense symmetric coupling matrix from geometry and kernel.

### `circulant_surrogate_from_ring(N, R, w, lam, bend)`
Constructs the exact first row of the circulant coupling matrix for the symmetric ring family.

### `fft_spectrum_from_first_row(c)`
Computes the circulant eigenspectrum with the FFT.

### `perturbed_ring_geometry(...)`
Builds a near-symmetric ring geometry by adding radial, angular, and mode-radius jitter.

### `nearest_circulant_projection(K)`
Computes the Frobenius-optimal circulant approximation by averaging wrapped diagonals.

### `benchmark_exact_symmetry()`
Checks exact structural and spectral recovery.

### `benchmark_near_symmetric(...)`
Measures approximation fidelity and timing on perturbed ring families.

### `benchmark_direct_screening_speed(...)`
Measures direct screening throughput for symmetry-preserving sweeps.

## Limitations

- The coupling kernel is a surrogate chosen for screening experiments, not a replacement for full-wave physics.
- The exact statement applies to symmetric ring families represented by a circulant ordering.
- Near-symmetric behavior is empirical and bounded in the benchmarked perturbation regime only.
- Arbitrary irregular MCF layouts are outside the exact scope of this release.
- The current implementation is a compact research prototype, not yet a production photonics design platform.

## Intended users

This release is most relevant to:

- specialty fiber R&D teams
- photonics engineers running large MCF parameter sweeps
- SDM researchers comparing geometry families
- optical systems groups that need fast pre-screening before expensive verification

## Citation

If you use this repository in internal studies, reports, or derivative work, please cite the repository and credit R4RPI.

**Released by R4RPI (resonant4.io)**

## Reproducibility notes

- Random seed is fixed in the released benchmark script: `np.random.seed(7)`
- The code is self-contained and requires only NumPy and SciPy
- Results should be reproducible up to machine-level numerical variation

## Roadmap

Likely next steps for this line of work:

- block-circulant support for richer orbit families
- explicit tolerance propagation API
- calibrated kernels from coupled-mode or measured data
- customer-specific geometry adapters for industrial sweep pipelines

## License

MIT
