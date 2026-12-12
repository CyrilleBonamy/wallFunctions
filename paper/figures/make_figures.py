"""
Generate the analytical figures of the paper.

The wall values are evaluated in wall units (u_tau = nu = 1) from the
formulas implemented in the roughWallFunctions library, so the curves
only depend on the roughness Reynolds number ks+ and, for the Knopp and
Lee omega conditions, on the first-cell distance y1+.

Usage:
    python3 make_figures.py      # writes PDF files next to this script
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

# Model constants, identical to the C++ defaults
BETA_STAR = 0.09  # C_mu
KAPPA = 0.41
BETA1 = 0.075
KR1, KR2 = 200.0, 100.0  # fuhrmanOmegaWallFunction defaults

# Okabe-Ito colours, same mapping as tutorials/PY/plot_tutoRoughChannel.py
STYLE = {
    "Wilcox": dict(color="#0072B2", ls="solid"),
    "Fuhrman": dict(color="#D55E00", ls="dashed"),
    "Knopp": dict(color="#009E73", ls="dashdot"),
    "Lee": dict(color="#CC79A7", ls="dotted", lw=2.5),
    "Aupoix": dict(color="#000000", ls="solid", lw=1.2),
    "Aupoix-Cole": dict(color="#7F7F7F", ls=(0, (3, 1)), lw=1.2),
}

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.8,
        "savefig.bbox": "tight",
    }
)


def sr_wilcox(ksp):
    """omega+ for wilcoxOmegaWallFunction."""
    return np.where(ksp <= 25.0, (50.0 / ksp) ** 2, 100.0 / ksp)


def sr_fuhrman(ksp):
    """omega+ for fuhrmanOmegaWallFunction."""
    smooth = (KR1 / ksp) ** 2
    rough = KR2 / ksp + (smooth - KR2 / ksp) * np.exp(5.0 - ksp)
    return np.where(ksp <= 5.0, smooth, rough)


def d0_plus(ksp):
    """Modified hydrodynamic roughness d0~ in wall units."""
    f = np.minimum(1.0, (ksp / 30.0) ** (2.0 / 3.0))
    f *= np.minimum(1.0, (ksp / 45.0) ** 0.25)
    f *= np.minimum(1.0, (ksp / 60.0) ** 0.25)
    return 0.03 * ksp * f


def omega_viscous(y1p):
    return 6.0 / (BETA1 * y1p**2)


def omega_knopp(ksp, y1p):
    rough = 1.0 / (np.sqrt(BETA_STAR) * KAPPA * d0_plus(ksp))
    return np.minimum(rough, omega_viscous(y1p))


def omega_lee(ksp, y1p):
    d0p = d0_plus(ksp)
    rough = np.log(1.0 + y1p / d0p) / (np.sqrt(BETA_STAR) * KAPPA * y1p)
    return np.minimum(rough, omega_viscous(y1p))


def omega_aupoix(ksp, correlation="Nikuradse"):
    """omega+ for aupoixOmegaWallFunction, Aupoix (2015) Eqs. (24)-(25)."""
    if correlation == "Nikuradse":
        return 4e5 / ksp**4 / np.tanh(1e4 / (3 * ksp**3)) + 70 / ksp * (
            1 - np.exp(-ksp / 300))
    return 300 / ksp**2 / np.tanh(15 / (4 * ksp)) + 191 / ksp * (
        1 - np.exp(-ksp / 250))


def k_aupoix(ksp, correlation="Nikuradse"):
    """k+ for aupoixkWallFunction, Aupoix (2015) Eqs. (24)-(25)."""
    if correlation == "Nikuradse":
        arg = (np.log(ksp / 30) / np.log(8)
               + 0.5 * (1 - np.tanh(ksp / 100))) * np.tanh(ksp / 75)
    else:
        arg = (np.log(ksp / 30) / np.log(10)
               + 1 - np.tanh(ksp / 125)) * np.tanh(ksp / 125)
    return np.maximum(0, np.tanh(arg)) / np.sqrt(BETA_STAR)


def k_knopp(ksp):
    return np.minimum(1.0, ksp / 90.0) / np.sqrt(BETA_STAR)


def figure_omega(ksp):
    y1_list = (1.0, 30.0)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
    for ax, y1p in zip(axes, y1_list):
        ax.loglog(ksp, sr_wilcox(ksp), label="Wilcox", **STYLE["Wilcox"])
        ax.loglog(ksp, sr_fuhrman(ksp), label="Fuhrman", **STYLE["Fuhrman"])
        ax.loglog(ksp, omega_knopp(ksp, y1p), label="Knopp",
                  **STYLE["Knopp"])
        ax.loglog(ksp, omega_lee(ksp, y1p), label="Lee", **STYLE["Lee"])
        ax.loglog(ksp, omega_aupoix(ksp), label="Aupoix (Nikuradse)",
                  **STYLE["Aupoix"])
        ax.loglog(ksp, omega_aupoix(ksp, "Colebrook"),
                  label="Aupoix (Colebrook)", **STYLE["Aupoix-Cole"])
        ax.axhline(omega_viscous(y1p), color="0.5", lw=0.8, ls=(0, (1, 2)))
        for ks_lim in (5.0, 70.0):
            ax.axvline(ks_lim, color="0.85", lw=0.8, zorder=0)
        ax.set_xlabel(r"$k_s^+$")
        ax.set_title(rf"$y_1^+ = {y1p:g}$", fontsize=10)
        ax.grid(which="major", color="0.92", lw=0.6)
    axes[0].set_ylabel(r"$\omega_w^+ = \omega_w \nu / u_\tau^2$")
    axes[0].legend(frameon=False, fontsize=9)
    fig.savefig(os.path.join(HERE, "omegaWall.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def figure_k_d0(ksp):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    ax1.semilogx(ksp, k_knopp(ksp), label="Knopp", **STYLE["Knopp"])
    ax1.semilogx(ksp, k_aupoix(ksp), label="Aupoix (Nikuradse)",
                 **STYLE["Aupoix"])
    ax1.semilogx(ksp, k_aupoix(ksp, "Colebrook"), label="Aupoix (Colebrook)",
                 **STYLE["Aupoix-Cole"])
    ax1.set_xlabel(r"$k_s^+$")
    ax1.set_ylabel(r"$k_w^+ = k_w / u_\tau^2$")
    ax1.set_title("wall value of $k$", fontsize=10)
    ax1.legend(frameon=False, fontsize=8)
    ax1.grid(color="0.92", lw=0.6)

    ax2.semilogx(ksp, d0_plus(ksp) / ksp, color="0.2")
    ax2.set_xlabel(r"$k_s^+$")
    ax2.set_ylabel(r"$\tilde d_0 / k_s$")
    ax2.set_title("modified hydrodynamic roughness", fontsize=10)
    ax2.grid(color="0.92", lw=0.6)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "kWallAndRoughness.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def limiter_threshold(ksp, model):
    """First-cell distance y_c+ above which the viscous limiter is active."""
    yc = np.empty_like(ksp)
    for i, k in enumerate(ksp):
        # bisection on log(y1+): the rough/viscous ratio grows with y1+
        lo, hi = 1e-4, 1e4
        rough = omega_knopp if model == "Knopp" else omega_lee
        for _ in range(200):
            mid = np.sqrt(lo * hi)
            if rough(np.array([k]), mid)[0] < omega_viscous(mid):
                lo = mid
            else:
                hi = mid
        yc[i] = np.sqrt(lo * hi)
    return yc


def figure_threshold(ksp):
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    for model in ("Knopp", "Lee"):
        ax.loglog(ksp, limiter_threshold(ksp, model), label=model,
                  **STYLE[model])
    ax.loglog(ksp, 0.5433 * np.sqrt(ksp), color="0.5", lw=0.8,
              ls=(0, (1, 2)), label=r"$0.54\sqrt{k_s^+}$")
    for ks_lim in (5.0, 70.0):
        ax.axvline(ks_lim, color="0.85", lw=0.8, zorder=0)
    ax.set_xlabel(r"$k_s^+$")
    ax.set_ylabel(r"$y_c^+$")
    ax.text(0.97, 0.06, "rough term active below the curves",
            transform=ax.transAxes, ha="right", fontsize=8, color="0.3")
    ax.grid(which="major", color="0.92", lw=0.6)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(os.path.join(HERE, "limiterThreshold.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    ksp = np.logspace(-1, 3, 600)
    figure_omega(ksp)
    figure_k_d0(ksp)
    figure_threshold(np.logspace(0, 3, 200))
