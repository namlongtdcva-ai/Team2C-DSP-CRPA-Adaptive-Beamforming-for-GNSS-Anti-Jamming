import numpy as np
from scipy.optimize import minimize_scalar

REF_DEG = 0.0
GRID_STEP_DEG = 0.5
FIT_RATIO = 10.0
MIN_REF_RATIO = 0.1
COMPLEXITY = "O(M^2 K + G M^2), G ~ 750 angle evaluations per block"


def steer(theta_deg, pos, lam):
    th = np.deg2rad(np.atleast_1d(np.asarray(theta_deg, dtype=float)))
    A = np.exp(-1j * 2 * np.pi / lam * (np.outer(pos[:, 0], np.cos(th)) + np.outer(pos[:, 1], np.sin(th))))
    return A[:, 0] if np.ndim(theta_deg) == 0 else A


def _system(info):
    pos = np.asarray(info.get("antenna_positions", info.get("positions")), dtype=float)
    return pos, float(info["wavelength"])


def _project_out(v, u):
    return v - u * (np.vdot(u, v) / np.vdot(u, u))


def _estimate_direction(R, pos, lam):
    grid = np.arange(0.0, 360.0, GRID_STEP_DEG)
    A = steer(grid, pos, lam)
    spectrum = np.real(np.sum(A.conj() * (R @ A), axis=0))
    i = int(np.argmax(spectrum))

    def neg(t):
        a = steer(t, pos, lam)
        return -float(np.real(a.conj() @ R @ a))

    res = minimize_scalar(neg, bounds=(grid[i] - GRID_STEP_DEG, grid[i] + GRID_STEP_DEG),
                          method="bounded", options={"xatol": 1e-9})
    return float(res.x % 360.0)


def _null_weights(a_null, pos, lam):
    a0 = steer(REF_DEG, pos, lam)
    w = _project_out(a0, a_null)
    if np.linalg.norm(w) >= MIN_REF_RATIO * np.linalg.norm(a0):
        return w
    cands = steer(np.arange(0.0, 360.0, 15.0), pos, lam)
    return max((_project_out(cands[:, k], a_null) for k in range(cands.shape[1])), key=np.linalg.norm)


def beamform(X, info):
    pos, lam = _system(info)
    X = np.asarray(X, dtype=np.complex128)
    m, k = X.shape
    R = X @ X.conj().T / k
    a_dir = steer(_estimate_direction(R, pos, lam), pos, lam)
    evals, evecs = np.linalg.eigh(R)
    u1, l1, s2 = evecs[:, -1], float(evals[-1]), float(np.mean(evals[:-1]))
    dev = 1.0 - abs(np.vdot(a_dir, u1)) ** 2 / m
    expected = (m - 1) * s2 / (k * max(l1 - s2, 1e-12))
    w = _null_weights(u1 if dev > FIT_RATIO * expected else a_dir, pos, lam)
    return w, w.conj() @ X
