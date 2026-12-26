"""GBLUP / rrBLUP with variance components estimated by REML.

Model
-----
    y = 1*mu + Z u + e,    u ~ N(0, s2_u I),    e ~ N(0, s2_e I)

Z is the genotype matrix centred with training allele frequencies. The ridge
penalty on marker effects is not a tuning parameter but the variance ratio

    lambda = delta = s2_e / s2_u,

estimated by restricted maximum likelihood (REML) from the training data.
Marker effects are u = Z' (Z Z' + delta I)^-1 (y - 1*mu), which is rrBLUP;
the predicted genetic values Z u are identical to GBLUP with the VanRaden
(2008) relationship matrix G = Z Z' / (2 sum p(1-p)).

REML is evaluated on the eigendecomposition of Z Z' (n x n), as in EMMA
(Kang et al. 2008), so the cost is O(n^3) once per fit, independent of the
number of markers beyond forming Z Z'.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar
from sklearn.base import BaseEstimator, RegressorMixin


def _reml_loglik(log_delta: float, s: np.ndarray, y_rot: np.ndarray,
                 x_rot: np.ndarray) -> float:
    """Negative REML log-likelihood for an intercept-only fixed effect."""
    delta = np.exp(log_delta)
    w = 1.0 / (s + delta)
    xwx = np.sum(w * x_rot * x_rot)
    beta = np.sum(w * x_rot * y_rot) / xwx
    r = y_rot - x_rot * beta
    n_p = len(y_rot) - 1
    sigma2 = np.sum(w * r * r) / n_p
    ll = -0.5 * (n_p * np.log(2.0 * np.pi * sigma2) + np.sum(np.log(s + delta))
                 + np.log(xwx) + n_p)
    return -ll


def reml_delta(kernel: np.ndarray, y: np.ndarray, bounds=(-10.0, 10.0),
               grid_points: int = 100):
    """Estimate delta = s2_e / s2_g for y = 1*mu + g + e, g ~ N(0, s2_g K).

    Returns (delta, s2_g, beta, eigenvalues, eigenvectors).
    A grid over log(delta) is searched first, then refined with Brent's method
    around the best grid point, as in EMMA.
    """
    s, U = np.linalg.eigh(kernel)
    s = np.clip(s, 0.0, None)
    y_rot = U.T @ y
    x_rot = U.T @ np.ones_like(y)

    grid = np.linspace(bounds[0], bounds[1], grid_points)
    values = np.array([_reml_loglik(g, s, y_rot, x_rot) for g in grid])
    i = int(np.argmin(values))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, grid_points - 1)]
    if hi > lo:
        res = minimize_scalar(_reml_loglik, bounds=(lo, hi), method="bounded",
                              args=(s, y_rot, x_rot))
        log_delta = float(res.x)
    else:
        log_delta = float(grid[i])

    delta = float(np.exp(log_delta))
    w = 1.0 / (s + delta)
    beta = float(np.sum(w * x_rot * y_rot) / np.sum(w * x_rot * x_rot))
    r = y_rot - x_rot * beta
    s2_g = float(np.sum(w * r * r) / (len(y) - 1))
    return delta, s2_g, beta, s, U


class GBLUPRegressor(BaseEstimator, RegressorMixin):
    """rrBLUP/GBLUP regressor with REML variance components (sklearn API).

    Expects genotypes coded 0/1/2 with missing values already imputed (the
    GenotypePreprocessor with scale=False does this).

    Fitted attributes
    -----------------
    delta_      REML ratio s2_e / s2_u = ridge penalty on marker effects
    h2_         genomic heritability on the VanRaden G scale
    s2_g_, s2_e_  genetic (VanRaden scale) and residual variances
    coef_       marker effects u
    intercept_  GLS estimate of mu
    """

    def fit(self, X, y):
        X = np.asarray(X, dtype=float)
        y = np.asarray(y, dtype=float).ravel()
        if X.shape[0] != y.shape[0]:
            raise ValueError("X and y have different numbers of samples.")
        if X.shape[0] < 3:
            raise ValueError("GBLUP needs at least 3 training samples.")

        self.mean_ = X.mean(axis=0)
        Z = X - self.mean_
        p = np.clip(self.mean_ / 2.0, 0.0, 1.0)
        self.vanraden_scale_ = float(2.0 * np.sum(p * (1.0 - p))) or 1.0

        delta, s2_u, beta, s, U = reml_delta(Z @ Z.T, y)
        w = 1.0 / (s + delta)
        alpha = U @ (w * (U.T @ (y - beta)))

        self.delta_ = delta
        self.intercept_ = beta
        self.coef_ = Z.T @ alpha
        self.s2_u_ = s2_u
        self.s2_e_ = delta * s2_u
        self.s2_g_ = s2_u * self.vanraden_scale_
        self.h2_ = self.s2_g_ / (self.s2_g_ + self.s2_e_)
        self.n_features_in_ = X.shape[1]
        return self

    def predict(self, X):
        X = np.asarray(X, dtype=float)
        return (X - self.mean_) @ self.coef_ + self.intercept_