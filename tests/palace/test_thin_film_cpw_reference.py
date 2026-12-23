"""Reference values of the thin-film CPW in ``test_thin_film_cpw_local.py``.

They come from a quasi-TEM model with no full-wave solver, so they can be made
again here. The metal is a set of zero-thickness sheets of inductance ``Ls`` on
a substrate of permittivity ``eps_r`` and thickness ``h``, with air above and
below:

- ``L'``: the sheet currents ``K(x)`` solve ``Ls K(x) + A(x) = phi`` on each
  conductor, with ``A(x) = -(mu0 / 2 pi) integral K(x') ln|x - x'| dx'``, both
  grounds at one ``phi`` and zero total current. ``L'`` is the difference of
  ``phi`` between the strip and the grounds, per ampere in the strip. The sheets
  are cut in panels of constant current, shorter towards the edges, and the
  equation holds at the middle of each panel.
- ``C'``: conformal mapping of a CPW with grounds of finite width on a substrate
  of finite thickness.

Then ``Z0 = sqrt(L' / C')`` and ``n_eff = c sqrt(L' C')``. The frequency does not
enter.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.constants import c as c0
from scipy.constants import epsilon_0, mu_0
from scipy.special import ellipk

EPS_SI = 11.45
SUBSTRATE_UM = 500.0
GROUND_UM = 500.0

# (strip width um, gap um, sheet inductance pH/sq, Z0 ohm, n_eff)
CASES = {
    "10_6_geometric": (10.0, 6.0, 0.0, 50.909, 2.4951),
    "10_6_kinetic": (10.0, 6.0, 23.2, 135.199, 6.62623),
    "4_2.5_kinetic": (4.0, 2.5, 23.2, 201.717, 9.77166),
}


def _panels(lo: float, hi: float, count: int) -> np.ndarray:
    """Edges of ``count`` panels on ``[lo, hi]``, shorter towards both ends."""
    t = np.linspace(0.0, np.pi, count + 1)
    return lo + (hi - lo) * (1.0 - np.cos(t)) / 2.0


def _inductance(width: float, gap: float, sheet: float, count: int) -> float:
    """``L'`` in H/m, for lengths in um and ``sheet`` in H per square."""
    a, b = width / 2.0, width / 2.0 + gap
    spans = [(-a, a), (b, b + GROUND_UM), (-b - GROUND_UM, -b)]
    edges = [_panels(lo, hi, count) * 1e-6 for lo, hi in spans]
    left = np.concatenate([e[:-1] for e in edges])
    right = np.concatenate([e[1:] for e in edges])
    middle = (left + right) / 2.0

    def antiderivative(u: np.ndarray) -> np.ndarray:
        return u * np.log(np.abs(u)) - u

    # integral of ln|x - x'| over each panel, at the middle of every panel
    log_integral = antiderivative(middle[:, None] - left[None, :]) - antiderivative(
        middle[:, None] - right[None, :]
    )
    n = middle.size
    on_strip = np.arange(n) < count
    matrix = np.zeros((n + 2, n + 2))
    matrix[:n, :n] = -mu_0 / (2.0 * np.pi) * log_integral + sheet * np.eye(n)
    matrix[:n, n] = np.where(on_strip, -1.0, 0.0)
    matrix[:n, n + 1] = np.where(on_strip, 0.0, -1.0)
    matrix[n, :n] = np.where(on_strip, right - left, 0.0)
    matrix[n + 1, :n] = np.where(on_strip, 0.0, right - left)
    # one ampere in the strip, back in the grounds
    rhs = np.zeros(n + 2)
    rhs[n], rhs[n + 1] = 1.0, -1.0
    solution = np.linalg.solve(matrix, rhs)
    return float(solution[n] - solution[n + 1])


def _capacitance(width: float, gap: float) -> float:
    """``C'`` in F/m."""
    a, b = width / 2.0, width / 2.0 + gap
    c = b + GROUND_UM

    def ratio(x: float, y: float, z: float) -> float:
        """``K(k) / K(k')`` of the map of strip ``x``, slot ``y`` and ground ``z``."""
        k2 = (x / y) ** 2 * (1.0 - (y / z) ** 2) / (1.0 - (x / z) ** 2)
        return float(ellipk(k2) / ellipk(1.0 - k2))

    scale = np.pi / (2.0 * SUBSTRATE_UM)
    air = ratio(a, b, c)
    substrate = ratio(*(float(np.sinh(scale * v)) for v in (a, b, c)))
    return 4.0 * epsilon_0 * air + 2.0 * epsilon_0 * (EPS_SI - 1.0) * substrate


@pytest.mark.parametrize("case", CASES)
def test_the_cached_reference_is_reproduced(case):
    width, gap, sheet_ph, z0_ref, n_eff_ref = CASES[case]
    inductance = _inductance(width, gap, sheet_ph * 1e-12, count=300)
    capacitance = _capacitance(width, gap)
    z0 = np.sqrt(inductance / capacitance)
    n_eff = c0 * np.sqrt(inductance * capacitance)
    assert z0 == pytest.approx(z0_ref, rel=2e-4)
    assert n_eff == pytest.approx(n_eff_ref, rel=2e-4)
