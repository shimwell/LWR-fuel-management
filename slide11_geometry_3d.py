# Deck slide 11 -> geometry_3d.png  |  see README_SIMULATIONS.md
"""3D rendered view of the LWR fuel geometry: fuel rods in transparent water.

A representative 5x5 block of fuel pins (fuel pellet + cladding) drawn as 3D
cylinders inside a semi-transparent water box, so the rods are visible through
the moderator. This is an illustration of the pin geometry used in the models
(see lwr_model.py / lwr_assembly_mesh.py), not a simulation result.

(OpenMC's own 3D output is a voxel plot that needs VTK/ParaView to render, which
is not available in this environment, so this uses matplotlib's 3D toolkit.)
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402
import numpy as np  # noqa: E402

from lwr_model import R_FUEL, R_CLAD, PITCH  # noqa: E402

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
OUT_PNG = os.path.join(REPO_ROOT, "geometry_3d.png")

NP3 = 15         # 15 x 15 block of rods (matches the slide-12 assembly)
# Representative rod height [cm] (not the full 365 cm). Kept taller than the
# ~19 cm assembly footprint so the render reads as tall rods, not a flat slab.
HEIGHT = 34.0


def cylinder(ax, cx, cy, radius, height, color, alpha=1.0, ntheta=32, cap=True):
    theta = np.linspace(0, 2 * np.pi, ntheta)
    z = np.array([0.0, height])
    tt, zz = np.meshgrid(theta, z)
    x = cx + radius * np.cos(tt)
    y = cy + radius * np.sin(tt)
    ax.plot_surface(x, y, zz, color=color, alpha=alpha, linewidth=0,
                    antialiased=True, shade=True)
    if cap:
        rr = np.linspace(0, radius, 2)
        tt2, rrr = np.meshgrid(theta, rr)
        xc = cx + rrr * np.cos(tt2)
        yc = cy + rrr * np.sin(tt2)
        ax.plot_surface(xc, yc, np.full_like(xc, height), color=color,
                        alpha=alpha, linewidth=0, antialiased=True, shade=True)


def main():
    hw = NP3 * PITCH / 2.0
    offs = (np.arange(NP3) - (NP3 - 1) / 2) * PITCH

    fig = plt.figure(figsize=(8.5, 9.5))
    ax = fig.add_subplot(111, projection="3d")

    # fuel rods: opaque UO2 pellet + a translucent Zircaloy clad
    for cx in offs:
        for cy in offs:
            cylinder(ax, cx, cy, R_CLAD, HEIGHT, "#9aa0a6", alpha=0.35, cap=False)
            cylinder(ax, cx, cy, R_FUEL, HEIGHT, "#c0392b", alpha=1.0, cap=True)

    # water box, drawn last and semi-transparent so the rods show through
    x0, x1, y0, y1, z0, z1 = -hw, hw, -hw, hw, 0.0, HEIGHT
    V = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
         (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    faces = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
             [2, 3, 7, 6], [1, 2, 6, 5], [0, 3, 7, 4]]
    box = Poly3DCollection([[V[i] for i in f] for f in faces],
                           facecolor="#5dade2", alpha=0.11,
                           edgecolor="#2e86c1", linewidths=0.8)
    ax.add_collection3d(box)

    ax.set_box_aspect((2 * hw, 2 * hw, HEIGHT))
    ax.view_init(elev=18, azim=-55)
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("y [cm]")
    ax.set_zlabel("z [cm]")
    ax.set_title(f"LWR fuel rods in (transparent) water\n{NP3}x{NP3} pins, "
                 "UO$_2$ pellet (red) + Zircaloy clad (grey)")
    ax.set_xlim(-hw, hw); ax.set_ylim(-hw, hw); ax.set_zlim(0, HEIGHT)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
