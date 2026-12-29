"""Small deterministic design and experiment selection primitives."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial.distance import cdist
from scipy.stats import qmc
from scipy.special import softmax


def pareto(losses):
    """Indices of all non-dominated rows. All objectives minimized."""
    y = np.asarray(losses, float)
    if y.ndim != 2 or not y.size or not np.isfinite(y).all():
        raise ValueError("expected finite objectives per design")
    return [i for i, v in enumerate(y)
            if not np.any((y <= v).all(axis=1) & (y < v).any(axis=1))]


def variations(bounds, n, seed):
    """Paired Latin hypercube draws for comparing designs on the same errors."""
    lo, hi = np.array(list(bounds.values()), float).T
    if n < 1 or not np.isfinite([lo, hi]).all() or np.any(lo >= hi):
        raise ValueError("expected positive sample count and increasing bounds")
    x = qmc.LatinHypercube(len(lo), seed=seed).random(n)
    return [dict(zip(bounds, row)) for row in qmc.scale(x, lo, hi)]


def acquire(points, evaluate, budget, seed=0, exploration=1.6):
    """Finite-pool Gaussian process. Return evaluated indices and scores only."""
    x = np.asarray(points, float)
    if x.ndim != 2 or not np.isfinite(x).all() or not 1 <= budget <= len(x):
        raise ValueError("expected finite candidate matrix and valid budget")
    x = (x - x.min(axis=0)) / np.maximum(np.ptp(x, axis=0), 1e-12)

    def kernel(a, b):
        return np.exp(-cdist(a, b, 'sqeuclidean') / (2 * .42**2))

    initial = min(budget, max(4, 2*x.shape[1]))
    ids = list(map(int, np.random.default_rng(seed).choice(len(x), initial, replace=False)))
    y = [float(evaluate(i)) for i in ids]
    while len(ids) < budget:
        k = kernel(x[ids], x)
        factor = cho_factor(k[:, ids] + np.eye(len(ids)) * .001)
        w = cho_solve(factor, k)
        sigma = np.sqrt(np.maximum(0, 1 - np.sum(k*w, axis=0)))
        mean = ((y - np.mean(y))/max(np.std(y), 1e-9)) @ w
        lcb = mean - exploration * sigma
        lcb[ids] = np.inf
        idx = int(np.argmin(lcb))
        ids.append(idx)
        y.append(float(evaluate(idx)))
    if not np.isfinite(y).all():
        raise ValueError("objective must be finite")
    return ids, y


def next_experiment(predictions, costs, error, observed=None):
    """Choose one experiment by posterior predictive disagreement per cost.

    predictions[model, experiment, bin], observed maps index to measured bins.
    Independent Gaussian errors, same units as predictions, uniform prior.
    """
    p = np.asarray(predictions, float)
    cost = np.asarray(costs, float)
    noise = np.asarray(error, float)
    if (p.ndim != 3 or p.shape[0] < 2 or cost.shape != (p.shape[1],)
            or not np.isfinite(p).all() or np.any(cost <= 0) or np.any(noise <= 0)
            or not np.isfinite(cost).all() or not np.isfinite(noise).all()):
        raise ValueError("invalid experiment inputs")
    ll = np.zeros(len(p))
    for j, measurement in (observed or {}).items():
        if not 0 <= j < len(cost) or np.shape(measurement) != p.shape[2:] or not np.isfinite(measurement).all():
            raise ValueError("measurement must cover the selected experiment")
        ll -= .5 * (((p[:, j] - measurement)/noise)**2).sum(axis=1)
    weights = softmax(ll)
    avg = np.einsum("m,mij->ij", weights, p)
    scores = np.einsum("m,mij->i", weights, ((p-avg)/noise)**2) / cost
    choices = [i for i in range(len(cost)) if i not in (observed or {})]
    return dict(next=max(choices, key=scores.__getitem__) if choices else None,
                posterior=weights.tolist(), disagreement=scores.tolist())
