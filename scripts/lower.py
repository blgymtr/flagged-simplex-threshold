"""Lower bound: the explicit projective simulation, twirled over the simplex
symmetry group and the flag sign, reproduces D_{v*}(E) exactly (d = 2..5)."""
import itertools
import numpy as np


def simplex(d):
    """d+1 unit vectors in R^d with pairwise inner product -1/d (as columns)."""
    B = np.eye(d + 1) - 1.0 / (d + 1)
    U, S, _ = np.linalg.svd(B)
    X = (U[:, :d] * S[:d]).T
    X /= np.linalg.norm(X, axis=0)
    return X


def params(d):
    s = (d - 1) * np.sqrt(d + 1) / (d * np.sqrt(d) - 1)
    v = ((d + 1) * s**2 - 1) / d
    return s, v


def target(d, v):
    """D_v(E) for the singly flagged regular simplex on C^{d+1}."""
    D = d + 1
    X = simplex(d)
    xs = [np.concatenate([X[:, i], [0.0]]) for i in range(D)]
    f = np.zeros(D)
    f[-1] = 1
    E = [d / (d + 1) * np.outer(x, x) for x in xs] + [np.outer(f, f)]
    return [v * e + (1 - v) * np.trace(e) * np.eye(D) / D for e in E], xs, f


def pm(d, s, j, sign, xs, f):
    """Labelled projective measurement F^(j, sign) of Step 1."""
    D = d + 1
    z = sign * s * f + np.sqrt(1 - s**2) * xs[j]
    others = [i for i in range(D) if i != j]
    Y = np.array([xs[i] - (z @ xs[i]) * z for i in others]).T
    G = Y.T @ Y
    w, V = np.linalg.eigh(G)
    W = Y @ V @ np.diag(w**-0.5) @ V.T
    F = [np.zeros((D, D)) for _ in range(D)] + [np.outer(z, z)]
    for col, i in enumerate(others):
        F[i] = np.outer(W[:, col], W[:, col])
    assert np.allclose(sum(F), np.eye(D), atol=1e-12)
    return F, np.sort(w)


def main():
    for d in range(2, 6):
        s, v = params(d)
        T, xs, f = target(d, v)
        D = d + 1
        X = np.array(xs).T[:d, :]
        acc = [np.zeros((D, D)) for _ in range(D + 1)]
        cnt = 0
        for perm in itertools.permutations(range(D)):
            O = X[:, list(perm)] @ np.linalg.pinv(X)  # x_i -> x_perm(i)
            assert np.allclose(O @ O.T, np.eye(d), atol=1e-10)
            Ofull = np.eye(D)
            Ofull[:d, :d] = O
            for sign in (1, -1):
                F, _ = pm(d, s, 0, sign, xs, f)
                for i in range(D):
                    acc[perm[i]] += Ofull @ F[i] @ Ofull.T
                acc[D] += Ofull @ F[D] @ Ofull.T
                cnt += 1
        G = [a / cnt for a in acc]
        err = max(np.abs(g - t).max() for g, t in zip(G, T))
        _, gram = pm(d, s, 0, 1, xs, f)
        expected = sorted([s**2 / d] + [(d + 1) / d] * (d - 1))
        print(f"D={D} d={d} s={s:.6f} v*={v:.6f} max error={err:.2e} "
              f"Gram={np.round(gram, 6)} expected={np.round(expected, 6)}")


if __name__ == "__main__":
    main()
