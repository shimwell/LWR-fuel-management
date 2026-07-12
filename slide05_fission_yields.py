# Deck slide 5  -> fission_yields_poisons.png  |  see README_SIMULATIONS.md
"""U-235 fission products and the decay routes that make the poisons.

Top: a nuclide chart (proton number Z vs neutron number N) coloured by the
INDEPENDENT fission yield of each individual nuclide, from the depletion chain
data. This avoids collapsing isobars onto a single mass number: you see every
nuclide fission actually makes. Beta-minus decay moves a nuclide up-left along a
constant-mass (A = N+Z) diagonal (N-1, Z+1); the mass-135 and mass-149 decay
chains are drawn as arrows ending at Xe-135 and Sm-149.

Bottom: the same decay routes as boxes with half-lives:
  fission -> ... -> I-135  -> Xe-135 (strong poison)
  fission -> ... -> Pm-149 -> Sm-149 (stable poison)
So the poisons are not made directly; fission makes many precursors that
beta-decay into them, which is why the poisons take hours/days to build up.
"""

import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_style import use_presentation_style  # noqa: E402
use_presentation_style()
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch  # noqa: E402
import numpy as np  # noqa: E402
import openmc.data  # noqa: E402
import openmc.deplete as dep  # noqa: E402

from lwr_model import XE135_COLOR as XE_C, SM149_COLOR as SM_C  # noqa: E402

CHAIN = "/home/jon/openmc_data/src/openmc_data/depletion/chain_endfb71_pwr.xml"
OUT_PNG = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "fission_yields_poisons.png")


def hl_str(seconds):
    if seconds is None:
        return "stable"
    for div, unit in [(31.5576e6, "yr"), (86400, "d"), (3600, "h"),
                      (60, "min"), (1, "s")]:
        if seconds >= div:
            return f"{seconds / div:.1f} {unit}"
    return f"{seconds:.2g} s"


def main():
    chain = dep.Chain.from_xml(CHAIN)
    names = {n.name: n for n in chain.nuclides}
    u5 = names["U235"]
    E = min(u5.yield_data.energies)          # thermal (0.0253 eV)
    y = u5.yield_data[E]

    # independent yield per nuclide, aggregated onto the (N, Z) grid
    yield_nz = defaultdict(float)          # (N, Z) -> yield (fraction/fission)
    bymass = defaultdict(float)            # A -> chain yield (for the printout)
    for nuc, val in y.items():
        if val <= 0:
            continue
        Z, A, _m = openmc.data.zam(nuc)    # metastable states fold onto (N, Z)
        yield_nz[(A - Z, Z)] += val
        bymass[A] += val

    Ns = np.array([nz[0] for nz in yield_nz])
    Zs = np.array([nz[1] for nz in yield_nz])
    Ys = np.array([yield_nz[nz] * 100.0 for nz in yield_nz])  # % per fission

    fig = plt.figure(figsize=(9.5, 8.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.9, 1.0], hspace=0.30)

    # --- Top: nuclide chart coloured by independent fission yield ---
    ax = fig.add_subplot(gs[0])
    sc = ax.scatter(Ns, Zs, c=Ys, marker="s", s=26, cmap="viridis",
                    norm=LogNorm(vmin=1e-3, vmax=Ys.max()))
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("independent fission yield  [% per fission]")

    def zn(name):
        Z, A, _ = openmc.data.zam(name)
        return A - Z, Z

    # beta- decay chains: each step is (N-1, Z+1) along a constant-mass diagonal
    # Circle the PRECURSOR that fission actually makes (the immediate feeder of
    # the poison); the arrows then show it beta-decaying on to the poison.
    # label offsets put the text up-and-left, in the empty region off the data.
    chains = [
        (["Te135", "I135", "Xe135"], "I-135 -> Xe-135", XE_C, (-16, 8)),
        (["Nd149", "Pm149", "Sm149"], "Pm-149 -> Sm-149", SM_C, (-13, 7)),
    ]
    for members, label, col, (dx, dy) in chains:
        pts = [zn(n) for n in members]
        prec = len(pts) - 2                      # precursor = feeder of poison
        for i, ((n0, z0), (n1, z1)) in enumerate(zip(pts[:-1], pts[1:])):
            head = (n1, z1)
            if i + 1 == prec:
                # stop the arrow entering the precursor at the circle edge
                d = np.array([n0 - n1, z0 - z1], float)
                d /= np.hypot(*d)
                head = (n1 + 0.85 * d[0], z1 + 0.85 * d[1])
            ax.annotate("", xy=head, xytext=(n0, z0),
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=2.4))
        pN, pZ = pts[prec]
        ax.scatter([pN], [pZ], s=110, facecolors="none", edgecolors=col,
                   lw=2.4, zorder=6)
        ax.annotate(label, xy=(pN, pZ), xytext=(pN + dx, pZ + dy),
                    color=col, fontweight="bold", fontsize=14, zorder=7,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col,
                              alpha=0.9),
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.4))

    ax.set_xlabel("Neutron number  N")
    ax.set_ylabel("Proton number  Z")
    ax.set_title("U-235 thermal fission products (independent yield per nuclide)")
    ax.set_xlim(Ns.min() - 2, Ns.max() + 2)
    ax.set_ylim(Zs.min() - 2, Zs.max() + 7)
    ax.grid(alpha=0.2)

    # --- Bottom: decay routes ---
    axd = fig.add_subplot(gs[1])
    axd.axis("off")
    axd.set_xlim(-0.3, 10.5)
    axd.set_ylim(0, 10)

    def box(x, y, label, sub, color, poison=False):
        w, h = 1.7, 1.5
        axd.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                      boxstyle="round,pad=0.06", linewidth=2,
                      edgecolor=color, facecolor=color if poison else "white",
                      alpha=0.9 if poison else 1.0))
        axd.text(x, y + 0.22, label, ha="center", va="center", fontsize=14,
                 fontweight="bold", color="white" if poison else "black")
        axd.text(x, y - 0.35, sub, ha="center", va="center", fontsize=12,
                 color="white" if poison else "0.35")

    def arrow(x0, x1, y, txt):
        axd.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>",
                      mutation_scale=16, lw=1.6, color="0.3"))
        axd.text((x0 + x1) / 2, y + 0.55, txt, ha="center", fontsize=12,
                 color="0.3", style="italic")

    def chain_row(y, spec):
        # spec entries: (label, subtitle, color, poison, half_life_seconds)
        # the arrow INTO box i is the decay of box i-1, labelled with its
        # half-life ("fission" for the first, prompt-production arrow).
        xs = [1.2, 4.0, 6.7, 9.2]
        for i, (label, sub, col, pois, _) in enumerate(spec):
            box(xs[i], y, label, sub, col, pois)
            if i:
                src_hl = spec[i - 1][4]
                txt = "fission" if src_hl is None else f"β⁻  {hl_str(src_hl)}"
                arrow(xs[i - 1] + 0.9, xs[i] - 0.9, y, txt)

    Nd = names["Nd149"]; Pm = names["Pm149"]
    I5 = names["I135"]; Xe = names["Xe135"]
    chain_row(7.3, [
        ("fission", "", "0.5", False, None),
        ("I-135", "precursor", "0.5", False, I5.half_life),
        ("Xe-135", "strong poison", XE_C, True, Xe.half_life),
        ("Cs-135", "~stable", "0.5", False, None),
    ])
    chain_row(2.5, [
        ("fission", "", "0.5", False, None),
        ("Nd-149", "precursor", "0.5", False, Nd.half_life),
        ("Pm-149", "precursor", "0.5", False, Pm.half_life),
        ("Sm-149", "stable poison", SM_C, True, None),
    ])
    axd.set_title("Decay routes: fission makes the precursors, they decay into "
                  "the poisons", fontsize=15)

    fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
    print(f"A=135 chain yield {bymass[135]*100:.2f}% ; "
          f"A=149 chain yield {bymass[149]*100:.2f}%")
    print(f"Saved {OUT_PNG}")


if __name__ == "__main__":
    main()
