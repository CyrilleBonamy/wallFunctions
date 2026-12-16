# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Conceptual sketches of the two validation cases (not to scale).

    python3 make_sketches.py

Writes sketchChannel.pdf (rough open channel of Fuhrman et al. 2010) and
sketchGeorge.pdf (rough-wall boundary layers of George 2005). Each figure
shows the experiment (left) and the model (right).
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import patches  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

WATER = "#DCEBF7"
AIR = "#F2F2F2"
SOLID = "#B0B0B0"
STONE = "#8C7B6B"
ELEMENT = "#6E6E6E"
WALL = "#C0392B"
FLOW = "#1F4E79"

# Drawn at the printed width (text width of the OpenFOAM Journal class,
# 455 pt = 6.3 in): no text below 80 % of the 10 pt body text once included
TEXTWIDTH = 6.3  # in
SMALL = 8.5  # annotations (pt)

plt.rcParams.update({"font.size": 9, "savefig.bbox": "tight"})


def arrow(ax, x0, y0, x1, y1, color="k", lw=0.8, style="-|>", ms=6):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=color, lw=lw,
                                mutation_scale=ms, shrinkA=0, shrinkB=0))


def dimension(ax, x, y0, y1, label, side="left", color="k"):
    """Vertical dimension line with a label."""
    arrow(ax, x, y0, x, y1, color=color, style="<|-|>", ms=5)
    dx = -0.015 if side == "left" else 0.015
    ax.text(x + dx, 0.5 * (y0 + y1), label, ha="right" if side == "left"
            else "left", va="center", color=color)


def log_profile(ax, x0, y0, y1, scale, n=7, rough=0.02):
    """Velocity arrows following a logarithmic profile."""
    ys = np.linspace(y0 + 0.04 * (y1 - y0), y1 - 0.03 * (y1 - y0), n)
    us = np.log((ys - y0) / (rough * (y1 - y0)) + 1)
    us = scale * us / us.max()
    for y, u in zip(ys, us):
        arrow(ax, x0, y, x0 + u, y, color=FLOW, lw=0.7, ms=4)
    yy = np.linspace(y0, y1, 100)
    uu = np.log((yy - y0) / (rough * (y1 - y0)) + 1)
    ax.plot(x0 + scale * uu / uu.max(), yy, color=FLOW, lw=0.9)
    ax.plot([x0, x0], [y0, y1], color=FLOW, lw=0.6)


def model_column(ax, x0, width, y0, y1, n=14, top="symmetryPlane",
                 top_note="", wall_note="", force="", ratio=1.25):
    """Graded one-dimensional column of cells with its boundary conditions."""
    h = y1 - y0
    dz = h * (ratio - 1) / (ratio**n - 1)
    y = y0
    for i in range(n):
        ax.add_patch(patches.Rectangle((x0, y), width, dz, fc="white",
                                       ec="0.35", lw=0.5))
        y += dz
        dz *= ratio
    ax.plot([x0 - 0.02, x0 + width + 0.02], [y0, y0], color=WALL, lw=2.2)
    ax.plot([x0 - 0.02, x0 + width + 0.02], [y1, y1], color="0.2", lw=1.0,
            ls=(0, (4, 2)))
    first = y0 + 0.5 * h * (ratio - 1) / (ratio**n - 1)
    ax.plot(x0 + 0.5 * width, first, "o", ms=2.5, color=WALL)
    arrow(ax, x0 + width + 0.11, first + 0.09, x0 + width + 0.01, first,
          color=WALL, ms=4)
    ax.text(x0 + width + 0.12, first + 0.09, r"$y_1$, $y_1^+$",
            va="bottom", color=WALL)
    ax.text(x0 + 0.5 * width, y0 - 0.035, wall_note, ha="center", va="top",
            color=WALL)
    ax.text(x0 + 0.5 * width, y1 + 0.03, top + top_note, ha="center",
            va="bottom")
    # cyclic in x (left and right), empty in the third direction
    for xs, sgn in ((x0, -1), (x0 + width, 1)):
        ax.plot([xs, xs], [y0, y1], color="0.35", lw=0.5)
    ax.text(x0 - 0.03, 0.5 * (y0 + y1), "cyclic", rotation=90,
            ha="right", va="center", color="0.3")
    ax.text(x0 + width + 0.03, 0.5 * (y0 + y1), "cyclic", rotation=90,
            ha="left", va="center", color="0.3")
    if force:
        ax.text(x0 + 0.5 * width, y0 + 0.62 * h, force, ha="center",
                va="center", fontsize=SMALL,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))


def panel_title(ax, text):
    ax.text(0.0, 1.06, text, transform=ax.transAxes, fontweight="bold",
            va="bottom")


def channel():
    fig, (ax_e, ax_m) = plt.subplots(
        1, 2, figsize=(TEXTWIDTH, 2.9),
        gridspec_kw=dict(width_ratios=[1.45, 1]))
    for ax in (ax_e, ax_m):
        ax.set_aspect("equal")
        ax.axis("off")

    # (a) experiment: flume, stone bed, theoretical bottom, free surface
    ax = ax_e
    panel_title(ax, "(a) Flume (Fuhrman et al. 2010)")
    x0, x1 = 0.0, 1.5
    floor, top = 0.0, 0.67
    d = 0.07
    ax.add_patch(patches.Rectangle((x0, floor - 0.05), x1 - x0, 0.05,
                                   fc=SOLID, ec="none"))
    ax.add_patch(patches.Rectangle((x0, floor), x1 - x0, top - floor,
                                   fc=WATER, ec="none"))
    for i, x in enumerate(np.arange(x0 + d / 2, x1, d)):
        r = 0.5 * d * (0.9 + 0.1 * np.sin(3 * i))
        ax.add_patch(patches.Circle((x, floor + r), r, fc=STONE, ec="0.25",
                                    lw=0.4))
    crest = floor + d
    bottom = crest - 0.29 * d
    ax.plot([x0, x1], [top, top], color=FLOW, lw=1.0)
    ax.plot([x0, x1], [bottom, bottom], color="k", lw=0.7, ls=(0, (4, 2)))
    ax.text(x1 + 0.02, bottom, "theoretical\nbottom", va="center",
            fontsize=SMALL)
    ax.text(x1 + 0.02, top, "free surface", va="center", fontsize=SMALL)
    ax.plot([1.30, 1.36, 1.42], [top + 0.035, top, top + 0.035],
            color=FLOW, lw=0.8)
    log_profile(ax, 0.32, bottom, top, 0.55)
    ax.text(1.0, top - 0.04,
            r"$U_b = 0.22$ m/s" "\n" r"$u_\tau^{\mathrm{exp}} = 0.021$ m/s",
            color=FLOW, va="top")
    dimension(ax, 0.16, bottom, top, r"$h = 62$ mm")
    arrow(ax, 1.22, crest + 0.12, 1.22, crest, ms=4)
    ax.text(1.0, crest + 0.13, r"stones $d = 7$ mm" "\n"
            r"$k_s = 9.9$ mm, $k_s^+ \approx 210$",
            ha="left", va="bottom", fontsize=SMALL)
    ax.text(0.75, floor - 0.1, r"water, $\nu = 9.6\times10^{-7}$ m$^2$/s",
            ha="center", va="top")
    ax.set_xlim(-0.05, 1.85)
    ax.set_ylim(-0.25, 0.8)

    # (b) model
    ax = ax_m
    panel_title(ax, "(b) One-dimensional model")
    ax.add_patch(patches.Rectangle((0.3, 0.0), 0.16, 0.67, fc=WATER,
                                   ec="none"))
    model_column(ax, 0.3, 0.16, 0.0, 0.67, top_note="\n(rigid lid)",
                 wall_note=r"rough wall: $k_w$, $\omega_w(k_s^+)$, "
                           r"$\nu_{t,w}$", force="")
    log_profile(ax, 0.95, 0.0, 0.67, 0.3)
    ax.text(1.28, 0.42, r"$U_b$ imposed" "\n(meanVelocity-\nForce)",
            fontsize=SMALL, color=FLOW)
    dimension(ax, 0.12, 0.0, 0.67, r"$h$")
    ax.text(0.38, -0.2, r"$y$ only: $U(y)$, $k(y)$, $\omega(y)$",
            ha="center", va="top")
    ax.set_xlim(-0.05, 1.65)
    ax.set_ylim(-0.25, 0.95)
    fig.savefig(os.path.join(HERE, "sketchChannel.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def george():
    fig = plt.figure(figsize=(TEXTWIDTH, 3.3))
    ax_e = fig.add_axes([0.0, 0.32, 0.62, 0.6])
    ax_t = fig.add_axes([0.0, 0.0, 0.3, 0.3])
    ax_s = fig.add_axes([0.32, 0.0, 0.3, 0.3])
    ax_m = fig.add_axes([0.66, 0.02, 0.34, 0.9])
    for ax in (ax_e, ax_t, ax_s, ax_m):
        ax.set_aspect("equal")
        ax.axis("off")

    # (a) wind tunnel floor with the rough fetch and the boundary layer
    ax = ax_e
    panel_title(ax, "(a) Wind-tunnel boundary layer (George 2005)")
    ax.add_patch(patches.Rectangle((0, 0), 3.4, 0.6, fc=AIR, ec="none"))
    ax.add_patch(patches.Rectangle((0, -0.06), 3.4, 0.06, fc=SOLID,
                                   ec="none"))
    x_r0, x_r1 = 0.6, 3.04
    for x in np.arange(x_r0, x_r1, 0.06):
        ax.add_patch(patches.Rectangle((x, 0), 0.025, 0.035, fc=ELEMENT,
                                       ec="none"))
    xs = np.linspace(0.0, 3.4, 200)
    delta = 0.06 + 0.11 * xs ** 0.8
    delta += 0.06 * np.clip(xs - x_r0, 0.0, None) ** 0.8
    ax.plot(xs, delta, color=FLOW, lw=0.9, ls=(0, (4, 2)))
    ax.text(0.15, 0.13, r"$\delta(x)$", color=FLOW)
    for y in (0.3, 0.42, 0.54):
        arrow(ax, 0.02, y, 0.25, y, color=FLOW, ms=5)
    ax.text(0.03, 0.57, r"$U_e \approx 27$ m/s", color=FLOW, va="bottom")
    xm = 2.9
    dm = np.interp(xm, xs, delta)
    log_profile(ax, xm, 0.0, dm, 0.32, n=6, rough=0.08)
    arrow(ax, xm, -0.17, xm, -0.065, ms=4)
    ax.text(xm, -0.18, "LDV, 2.9 m", ha="center", va="top")
    dimension(ax, xm - 0.08, 0.0, dm, r"$\delta$")
    ax.annotate("", xy=(x_r1, -0.1), xytext=(x_r0, -0.1),
                arrowprops=dict(arrowstyle="<|-|>", lw=0.6,
                                mutation_scale=5))
    ax.text(1.6, -0.12, "rough fetch, 2.44 m", ha="center", va="top")
    ax.text(0.3, -0.12, "smooth", ha="center", va="top")
    ax.text(3.38, 0.62, r"air, $\nu = 1.66\times10^{-5}$ m$^2$/s",
            ha="right", va="bottom")
    ax.set_xlim(-0.05, 3.45)
    ax.set_ylim(-0.3, 0.75)

    # top view of the staggered pattern
    ax = ax_t
    D, dd = 1.0, 0.36
    rot = np.radians(45)
    for i in range(-3, 4):
        for j in range(-3, 4):
            p = np.array([i * D, j * D])
            x, y = (np.cos(rot) * p[0] - np.sin(rot) * p[1],
                    np.sin(rot) * p[0] + np.cos(rot) * p[1])
            if abs(x) < 2.2 and abs(y) < 1.05:
                ax.add_patch(patches.Circle((x, y), dd / 2, fc=ELEMENT,
                                            ec="none"))
    arrow(ax, -2.35, 1.1, -1.55, 1.1, color=FLOW, ms=5)
    ax.text(-2.35, 1.2, "flow", color=FLOW, va="bottom")
    pa = np.array([0.0, 0.0])
    pb = np.array([np.cos(rot), np.sin(rot)]) * D
    arrow(ax, *pa, *pb, style="<|-|>", ms=4, lw=0.6)
    ax.text(0.5 * pb[0] + 0.25, 0.5 * pb[1] - 0.1, r"$D$", va="center")
    ax.text(-2.3, -1.25, r"top view, staggered ($45^\circ$):" "\n"
            r"$d = 1.98$ mm, $D = 5.49$ mm", va="top", fontsize=SMALL)
    ax.set_xlim(-2.4, 2.3)
    ax.set_ylim(-1.9, 1.5)

    # side view of an element: h_e, displaced origin, measurement location
    ax = ax_s
    ax.add_patch(patches.Rectangle((-1.2, -0.12), 3.6, 0.12, fc=SOLID,
                                   ec="none"))
    ax.add_patch(patches.Rectangle((-0.18, 0), 0.36, 0.5, fc=ELEMENT,
                                   ec="none"))
    ax.add_patch(patches.Rectangle((1.82, 0), 0.36, 0.5, fc=ELEMENT,
                                   ec="none"))
    ax.plot([-0.3, 2.4], [0.18, 0.18], color="k", lw=0.6, ls=(0, (3, 2)))
    ax.text(2.45, 0.18, r"$\varepsilon$", va="center")
    dimension(ax, -0.45, 0.0, 0.5, r"$h_e$")
    ax.plot([0.5, 0.5], [0.0, 1.35], color=FLOW, lw=0.8)
    ax.text(0.55, 1.35, r"profile at $x/D = 0.5$", color=FLOW, va="top",
            fontsize=SMALL)
    ax.text(-1.15, -0.2, "side view:\n" r"$h_e = 0.38$, 0.76, 1.52 mm",
            va="top", fontsize=SMALL)
    ax.set_xlim(-1.3, 2.7)
    ax.set_ylim(-0.75, 1.5)

    # (b) two-dimensional model of the plate (not to scale)
    ax = ax_m
    panel_title(ax, "(b) Two-dimensional model")
    x0, xs0, xr0, x1, top = 0.0, 0.12, 0.38, 1.6, 0.9
    ax.add_patch(patches.Rectangle((x0, 0.0), x1 - x0, top, fc=AIR,
                                   ec="0.35", lw=0.5))
    ax.plot([x0, xs0], [0, 0], color="0.2", lw=1.0, ls=(0, (4, 2)))
    ax.plot([xs0, xr0], [0, 0], color="0.2", lw=2.2)
    ax.plot([xr0, x1], [0, 0], color=WALL, lw=2.2)
    for y in (0.25, 0.45, 0.65):
        arrow(ax, x0 + 0.01, y, x0 + 0.16, y, color=FLOW, ms=4)
    ax.text(x0 - 0.03, 0.5 * top, r"inlet: $U_e$, $Tu = 0.5\,\%$",
            rotation=90, ha="right", va="center", fontsize=SMALL)
    ax.text(x1 + 0.03, 0.5 * top, "outlet", rotation=90, ha="left",
            va="center", fontsize=SMALL)
    ax.text(0.5 * (x0 + x1), top + 0.03, "slip", ha="center",
            va="bottom", fontsize=SMALL)
    xs = np.linspace(xs0, x1, 100)
    dl = 0.05 + 0.12 * (xs - xs0) ** 0.8
    dl += 0.05 * np.clip(xs - xr0, 0.0, None) ** 0.8
    ax.plot(xs, dl, color=FLOW, lw=0.9, ls=(0, (4, 2)))
    xm = 1.4
    dm = np.interp(xm, xs, dl)
    log_profile(ax, xm, 0.0, dm, 0.14, n=4, rough=0.08)
    arrow(ax, xm, -0.2, xm, -0.04, ms=4)
    ax.text(xm, -0.21, "2.90 m", ha="center", va="top", fontsize=SMALL)
    ax.text(0.5 * (xs0 + xr0), -0.05, "smooth", ha="center", va="top",
            fontsize=SMALL)
    ax.text(0.5 * (xr0 + xm) - 0.05, -0.05, r"rough, $k_s$" "\n"
            r"from $\Delta U^+$", ha="center", va="top", color=WALL,
            fontsize=SMALL)
    ax.text(0.5 * (x0 + x1), -0.5, "inner region compared:\n"
            r"$3h_e \leq y \leq 0.2\,\delta$",
            ha="center", va="top")
    ax.set_xlim(-0.2, 1.75)
    ax.set_ylim(-0.85, 1.1)
    fig.savefig(os.path.join(HERE, "sketchGeorge.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    channel()
    george()
