"""Illustrate the endpoint angle. The continuous curves are numerical."""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter


def direction(A, radii, masses):
    r = np.asarray(radii)[:, None]
    m = np.asarray(masses)[:, None]
    T = np.hypot(A, r)
    n = len(A)

    def rhs(t, y):
        s, c = np.sin(t), np.cos(t)
        U = np.hypot(r, A * s)
        B = 2 * m / (U * T * (U + T))
        J = A * A / 2 * (B * (1 / U**2 + 1 / U / (U + T))).sum(axis=0) / B.sum(axis=0)
        K = 0.75 * s * s * J * (2 + c * c * J)
        return np.r_[y[n:], (0.5 - K) * y[:n]]

    sol = solve_ivp(
        rhs,
        [0, np.pi / 2],
        np.r_[np.ones(n), np.zeros(n)],
        first_step=1e-6,
        rtol=2e-9,
        atol=2e-11,
        method="DOP853",
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    return np.arctan2(-sol.y[n:, -1], sol.y[:n, -1]) / np.pi


def plot():
    navy = "#162F4C"
    green = "#056457"
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 4.6), layout="constrained")
    for ax, label, r, m, ticks, samples in [
        (axes[0], "One ring", [1], [1], [0.5, 1, 2, 5, 10, 20], []),
        (
            axes[1],
            "Two rings",
            [1, 1000],
            [1, 10**6],
            [0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000],
            [1, 2, 10, 40, 100, 2000, 6000],
        ),
    ]:
        x = np.geomspace(ticks[0], ticks[-1], 800)
        y = direction(x, r, m)
        ax.set_xscale("log")
        ax.axhspan(0, 0.5, color="#d8eee6")
        for edge in (0, 0.5):
            ax.axhline(edge, color=green, lw=0.8)
        ax.plot(x, y, lw=2.1, color=navy)
        if samples:
            ax.scatter(
                samples,
                direction(np.asarray(samples), r, m),
                s=39,
                facecolor="#c75e1a",
                edgecolors="white",
                zorder=5,
            )
        ax.set_xticks(ticks, [f"{j:g}" for j in ticks])
        ax.set_xlim(ticks[0], ticks[-1])
        ax.set_ylim(-0.24, 0.91)
        ax.set_yticks([0, 0.25, 0.5, 0.75])
        ax.set_ylabel(r"$\phi/\pi$", rotation=0, ha="right", va="center", color=navy)
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(label, loc="left", color=navy, weight="bold", fontsize=11, pad=2)
        ax.tick_params(labelsize=9, colors=navy)
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#97a6aa")
    axes[0].text(
        0.025, 0.44, "Stable", color=green, transform=axes[0].transAxes, fontsize=10
    )
    axes[1].set_xlabel("Amplitude in units of the smallest radius", color=navy)
    fig.savefig("bands.png", dpi=240)


if __name__ == "__main__":
    plot()
