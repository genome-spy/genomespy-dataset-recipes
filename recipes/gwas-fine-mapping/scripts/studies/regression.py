"""Estimate marginal effects on the measured phenotype scale, in marker blocks."""

from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
from scipy.special import stdtr  # type: ignore[import-untyped]


def effects(y: np.ndarray, units: str) -> dict[str, Any]:
    sd = float(y.std(ddof=1))
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Expected a variable, finite trait")
    return {"units": units, "priorSd": float(f"{0.15 * sd:.3g}")}


def regress(calls: np.ndarray, y: np.ndarray, axes: np.ndarray) -> np.ndarray:
    """Columns are matched samples. Each row of axes is centered and orthonormal."""
    n = len(y)
    df = n - len(axes) - 2
    if df <= 0 or calls.shape[1] != n or axes.shape[1] != n:
        raise ValueError("Check cohort dimensions and residual degrees of freedom")
    np.testing.assert_allclose(axes @ axes.T, np.eye(len(axes)), atol=1e-10)
    np.testing.assert_allclose(axes.mean(axis=1), 0, atol=1e-10)
    x = calls.astype(float)
    x -= x.mean(axis=1, keepdims=True)
    residual = y - y.mean()
    if len(axes):
        x -= (x @ axes.T) @ axes
        residual -= (residual @ axes.T) @ axes
    xx = np.einsum("ij,ij->i", x, x)
    yy = residual @ residual
    if np.any(xx < 1e-16) or yy < 1e-16:
        raise ValueError("No residual variation after adjustment")
    xy = x @ residual
    beta = xy / xx
    se = np.sqrt((yy - xy * beta) / (df * xx))

    # Check every signed test using the partial correlation formula.
    r = xy / np.sqrt(xx * yy)
    t = r * np.sqrt(df / (1 - r**2))
    score = -np.log10(2 * stdtr(df, -abs(t)))
    result = np.array([t, score, beta, se], dtype="<f8")
    if not np.isfinite(result).all() or np.any(se <= 0):
        raise ValueError("Invalid regression statistic or standard error")
    np.testing.assert_allclose(beta / se, t, rtol=0, atol=1e-8)

    # Refit a sentinel per block without residualization, checking scale and sign.
    i = int(score.argmax())
    design = np.column_stack([np.ones(n), axes.T, calls[i]])
    b = np.linalg.lstsq(design, y, rcond=None)[0]
    variance = np.sum((y - design @ b) ** 2) / df
    stderr = np.sqrt(variance * np.linalg.inv(design.T @ design)[-1, -1])
    np.testing.assert_allclose([beta[i], se[i]], [b[-1], stderr], rtol=1e-8, atol=1e-12)
    return result


def write_scan(
    out: Path, key: str, stats: np.ndarray, y: np.ndarray, units: str
) -> dict[str, Any]:
    filename = f"{key}.linear.bin"
    stats.astype("<f8", copy=False).tofile(out / filename)
    return dict(stats=filename, effects=effects(y, units))


def pack(calls: np.ndarray) -> bytes:
    """Write two-bit counts from the low end of each byte, padding by marker."""
    padded = np.pad(calls, ((0, 0), (0, -calls.shape[1] % 4)))
    return (
        padded.reshape(len(calls), -1, 4) @ np.array([1, 4, 16, 64], np.uint8)
    ).tobytes()
