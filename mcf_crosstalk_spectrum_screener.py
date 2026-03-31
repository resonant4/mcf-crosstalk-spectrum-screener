import json
import time
import numpy as np
from scipy.linalg import circulant, eigvals, norm

# ------------------------------------------------------------
# Fast Geometry-to-Crosstalk Spectrum Screener for MCF sweeps
# Self-contained proof-of-concept validator
# Uses only numpy/scipy/sympy-allowed stack (sympy not needed here)
# ------------------------------------------------------------

np.random.seed(7)


def gaussian_coupling_kernel(d, w1, w2, lam, bend):
    """
    Physically-motivated surrogate kernel:
    exponentially decaying overlap-like coupling with bend penalty.
    Not full-wave exact, but suitable for validating the claimed FFT pipeline.
    """
    weff = 0.5 * (w1 + w2)
    # scale chosen to produce nontrivial spectra
    decay = np.exp(-(d / (weff + 1e-12)) ** 2)
    phase_softening = np.exp(-0.15 * abs(bend))
    lam_factor = 1.0 / (1.0 + 0.2 * lam)
    return decay * phase_softening * lam_factor


# ---------------- Exact symmetric ring geometry ----------------

def ring_geometry(N, R, w=1.0):
    ang = 2 * np.pi * np.arange(N) / N
    x = np.stack([R * np.cos(ang), R * np.sin(ang)], axis=1)
    wv = np.full(N, float(w))
    return x, wv


def full_coupling_matrix(x, w, lam, bend):
    N = len(x)
    C = np.zeros((N, N), dtype=float)
    for i in range(N):
        for j in range(i + 1, N):
            d = np.linalg.norm(x[i] - x[j])
            kij = gaussian_coupling_kernel(d, w[i], w[j], lam, bend)
            C[i, j] = kij
            C[j, i] = kij
    return C


def circulant_surrogate_from_ring(N, R, w, lam, bend):
    """
    Construct exact first row for symmetric ring using orbit separation.
    """
    x, wv = ring_geometry(N, R, w)
    c = np.zeros(N, dtype=float)
    for r in range(1, N):
        d = np.linalg.norm(x[0] - x[r])
        c[r] = gaussian_coupling_kernel(d, wv[0], wv[r], lam, bend)
    return c


def fft_spectrum_from_first_row(c):
    return np.fft.fft(c)


# ---------------- Near-symmetric geometry ----------------

def perturbed_ring_geometry(N, R, w=1.0, radial_jitter=0.0, angular_jitter=0.0, w_jitter=0.0):
    base = 2 * np.pi * np.arange(N) / N
    ang = base + np.random.uniform(-angular_jitter, angular_jitter, size=N)
    rad = R + np.random.uniform(-radial_jitter, radial_jitter, size=N)
    x = np.stack([rad * np.cos(ang), rad * np.sin(ang)], axis=1)
    wv = w + np.random.uniform(-w_jitter, w_jitter, size=N)
    return x, wv


def nearest_circulant_projection(K):
    """
    Frobenius-optimal circulant approximation by averaging wrapped diagonals.
    c_r = average of K_{i,(i+r) mod N}
    """
    N = K.shape[0]
    c = np.zeros(N, dtype=float)
    idx = np.arange(N)
    for r in range(N):
        c[r] = np.mean(K[idx, (idx + r) % N])
    return c


def topk_modes(vals, k=5):
    mag = np.abs(vals)
    idx = np.argsort(-mag)[:k]
    return idx, mag[idx]


def topk_jaccard(a, b, k=5):
    sa = set(np.argsort(-np.abs(a))[:k].tolist())
    sb = set(np.argsort(-np.abs(b))[:k].tolist())
    inter = len(sa & sb)
    union = len(sa | sb)
    return inter / union if union else 1.0


def benchmark_exact_symmetry():
    """
    Structural validity: exact ring should produce exactly circulant matrix
    and FFT spectrum should match dense eigvals.
    """
    N = 32
    R = 8.0
    lam = 1.55
    bend = 0.2
    x, w = ring_geometry(N, R, w=1.0)
    K = full_coupling_matrix(x, w, lam, bend)
    c = circulant_surrogate_from_ring(N, R, 1.0, lam, bend)
    Ccirc = circulant(c)
    struct_err = norm(K - Ccirc, 2) / (norm(K, 2) + 1e-15)
    dense_eigs = np.sort_complex(eigvals(K))
    fft_eigs = np.sort_complex(fft_spectrum_from_first_row(c))
    spec_err = norm(dense_eigs - fft_eigs) / (norm(dense_eigs) + 1e-15)
    return struct_err, spec_err


def benchmark_near_symmetric(trials=30, N=96):
    """
    Numerical fidelity + timing for near-circulant cases.
    Baseline: dense matrix construction + dense eigenvalues.
    Proposed: dense matrix construction (for validation) + circulant projection + FFT.
    In realistic use, the surrogate would be built directly from geometry/kernel; here we compare
    against the reference matrix to measure approximation quality honestly.
    """
    lam = 1.55
    bend = 0.2
    R = 10.0

    spectral_radius_rel_errors = []
    ranking_scores = []
    bound_valid = []

    baseline_times = []
    proposed_times = []

    for _ in range(trials):
        x, w = perturbed_ring_geometry(
            N, R, w=1.0,
            radial_jitter=0.35,
            angular_jitter=0.02,
            w_jitter=0.05
        )

        t0 = time.perf_counter()
        K = full_coupling_matrix(x, w, lam, bend)
        evals_ref = eigvals(K)
        rho_ref = float(np.max(np.abs(evals_ref)))
        t1 = time.perf_counter()
        baseline_times.append(t1 - t0)

        t2 = time.perf_counter()
        cproj = nearest_circulant_projection(K)
        evals_fft = fft_spectrum_from_first_row(cproj)
        rho_fft = float(np.max(np.abs(evals_fft)))
        E = K - circulant(cproj)
        err_bound = norm(E, 2)
        t3 = time.perf_counter()
        proposed_times.append(t3 - t2)

        spectral_radius_rel_errors.append(abs(rho_fft - rho_ref) / (abs(rho_ref) + 1e-15))
        ranking_scores.append(topk_jaccard(evals_ref, evals_fft, k=5))
        bound_valid.append(1.0 if abs(rho_fft - rho_ref) <= err_bound + 1e-10 else 0.0)

    return {
        'baseline_time_mean': float(np.mean(baseline_times)),
        'proposed_time_mean': float(np.mean(proposed_times)),
        'speedup': float(np.mean(baseline_times) / np.mean(proposed_times)) if np.mean(proposed_times) > 0 else None,
        'radius_error_mean': float(np.mean(spectral_radius_rel_errors)),
        'radius_error_med': float(np.median(spectral_radius_rel_errors)),
        'ranking_jaccard_mean': float(np.mean(ranking_scores)),
        'bound_valid_rate': float(np.mean(bound_valid)),
    }


def benchmark_direct_screening_speed(trials=80, N=512):
    """
    Throughput benchmark closer to intended screening use:
    Baseline conventional approximation: construct full dense kernel matrix and compute row-sum risk proxy.
    Proposed screener: evaluate only first row from ring symmetry and FFT for spectrum.

    This isolates the claimed O(N log N) screening advantage over dense O(N^2) construction.
    It is not compared to PDE/full-wave, which is outside available packages.
    """
    lam = 1.55
    bend = 0.2
    R = 20.0
    w = 1.0

    tb = []
    tp = []
    acc = []

    for _ in range(trials):
        # small tolerance perturbation in global parameters only, preserving symmetry
        Rloc = R + np.random.uniform(-0.5, 0.5)
        wloc = w + np.random.uniform(-0.03, 0.03)

        t0 = time.perf_counter()
        x, wv = ring_geometry(N, Rloc, wloc)
        K = full_coupling_matrix(x, wv, lam, bend)
        rho_dense = float(np.max(np.abs(eigvals(K))))
        t1 = time.perf_counter()
        tb.append(t1 - t0)

        t2 = time.perf_counter()
        c = circulant_surrogate_from_ring(N, Rloc, wloc, lam, bend)
        rho_fft = float(np.max(np.abs(np.fft.fft(c))))
        t3 = time.perf_counter()
        tp.append(t3 - t2)
        acc.append(1.0 - abs(rho_fft - rho_dense) / (abs(rho_dense) + 1e-15))

    return {
        'baseline_time_mean': float(np.mean(tb)),
        'proposed_time_mean': float(np.mean(tp)),
        'speedup': float(np.mean(tb) / np.mean(tp)) if np.mean(tp) > 0 else None,
        'accuracy_mean': float(np.mean(acc)),
    }


def main():
    struct_err, spec_err = benchmark_exact_symmetry()
    near = benchmark_near_symmetric(trials=24, N=96)
    direct = benchmark_direct_screening_speed(trials=24, N=256)

    # Decision logic: claim is CONFIRMED only if exact symmetry is exact-ish,
    # near-symmetric approximation remains reasonably faithful with valid bounds,
    # and speedup is substantial.
    exact_ok = (struct_err < 1e-12) and (spec_err < 1e-12)
    near_ok = (near['radius_error_mean'] < 0.12) and (near['bound_valid_rate'] > 0.95)
    speed_ok = (direct['speedup'] is not None) and (direct['speedup'] > 5.0)

    if exact_ok and near_ok and speed_ok:
        verdict = 'CONFIRMED'
        confidence = 0.84
        description = (
            f"Exact symmetric ring case is recovered numerically exactly; "
            f"near-symmetric cases show mean spectral-radius relative error {near['radius_error_mean']:.3f} "
            f"with perturbation bound valid in {near['bound_valid_rate']:.2%} of trials; "
            f"direct screening benchmark shows ~{direct['speedup']:.1f}x speedup with essentially exact symmetric-case accuracy."
        )
        accuracy = 1.0 - near['radius_error_mean']
        speedup = direct['speedup']
    elif exact_ok and speed_ok:
        verdict = 'PARTIAL'
        confidence = 0.72
        description = (
            f"The FFT/circulant method is exact for symmetric ring geometries and gives strong speedup (~{direct['speedup']:.1f}x), "
            f"but near-symmetric fidelity is only moderate: mean spectral-radius relative error {near['radius_error_mean']:.3f}, "
            f"top-5 ranking Jaccard {near['ranking_jaccard_mean']:.3f}. "
            f"Thus the claim holds as a screener for symmetric families, but not as a universally accurate predictor for irregular layouts."
        )
        accuracy = 1.0 - near['radius_error_mean']
        speedup = direct['speedup']
    else:
        verdict = 'REJECTED'
        confidence = 0.78
        description = (
            f"The proposed screener did not simultaneously achieve exact structural recovery, acceptable near-symmetric fidelity, "
            f"and meaningful speedup. Metrics: struct_err={struct_err:.2e}, spec_err={spec_err:.2e}, "
            f"near radius error={near['radius_error_mean']:.3f}, direct speedup={direct['speedup']:.2f}."
        )
        accuracy = None
        speedup = direct['speedup']

    result = {
        'verdict': verdict,
        'speedup': None if speedup is None else float(speedup),
        'accuracy': None if accuracy is None else float(accuracy),
        'confidence': float(confidence),
        'description': description,
    }

    # Optional human-readable diagnostics before final JSON line
    print('STRUCT_ERR', struct_err)
    print('SPEC_ERR', spec_err)
    print('NEAR', json.dumps(near, sort_keys=True))
    print('DIRECT', json.dumps(direct, sort_keys=True))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
