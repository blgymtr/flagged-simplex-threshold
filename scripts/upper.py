"""Upper bound: numerical check of the witness (W) of Step 2.
Maximises W over labelled projective measurements (complex unitaries,
multi-start, smoothed max) and compares with a; also evaluates W at D_v(E)."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

from lower import params, target


def coeffs(d):
    s, v = params(d)
    t = 1 / np.sqrt(d)
    u = s * np.sqrt((d + 1) / d)
    a = t + (d - 1) * u
    b = d - a
    return s, v, t, u, a, b


def witness_povm(M, xs, f, b, t):
    D = len(xs)
    S = sum(xs[i] @ M[i] @ xs[i] for i in range(D)).real
    Pf = np.outer(f, f)
    p = np.trace(Pf @ (np.eye(D) - M[D])).real
    q = np.trace((np.eye(D) - Pf) @ M[D]).real
    return S - b * p + (t + b) * q


def best_labelling(U, X, fvec, b, t):
    """For a basis (columns of U), the best label of each vector and W."""
    ov = np.abs(X.conj().T @ U) ** 2
    ff = np.abs(fvec.conj() @ U) ** 2
    flag = b * ff + (t + b) * (1 - ff)
    vals = np.vstack([ov, flag[None, :]])
    return vals.max(axis=0).sum() - b, vals


def herm(par, D):
    H = np.zeros((D, D), complex)
    iu = np.triu_indices(D, 1)
    n = len(iu[0])
    H[iu] = par[:n] + 1j * par[n:2 * n]
    H = H + H.conj().T
    H[np.diag_indices(D)] = par[2 * n:]
    return H


def main():
    rng = np.random.default_rng(1)
    for d in (2, 3, 4):
        s, v, t, u, a, b = coeffs(d)
        D = d + 1
        T, xs, f = target(d, v)
        X = np.array(xs).T.astype(complex)
        fv = f.astype(complex)
        wT = witness_povm(T, xs, f, b, t)
        T2, _, _ = target(d, v + 1e-3)
        wT2 = witness_povm(T2, xs, f, b, t)
        best = -np.inf
        trials = 400 if d < 4 else 250
        for _ in range(trials):
            def obj(par, tau):
                U = expm(1j * herm(par, D))
                _, vals = best_labelling(U, X, fv, b, t)
                m = vals.max(axis=0)
                sm = m + tau * np.log(np.exp((vals - m) / tau).sum(axis=0))
                return -(sm.sum() - b)

            par = rng.normal(size=D * D) * 2
            for tau in (0.05, 0.01, 0.002):
                par = minimize(obj, par, args=(tau,), method="L-BFGS-B").x
            val, _ = best_labelling(expm(1j * herm(par, D)), X, fv, b, t)
            best = max(best, val)
        print(f"D={D}: a={a:.9f}  max over PMs of W={best:.9f}  diff={best - a:+.2e}  "
              f"W(D_v*)={wT:.9f}  W(D_(v*+1e-3))-a={wT2 - a:+.2e}  u>=t: {u >= t}")


if __name__ == "__main__":
    main()
