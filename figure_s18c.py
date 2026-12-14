"""SI Figure S18C, JACS format.

Energy change when the superlattice and its nanocubes are tilted together by
theta about an axis perpendicular to B, with the moment direction
re-minimised (0.5 T, K1 = -2.0e4 J/m3, 26-neighbour dipole, psi = 30 deg,
the direction of the observed tilt), from outputs/cotilt_landscape.csv
(cotilt_landscape.py).  The star marks B // g(1,1.4,1) of the superlattice.

JACS artwork: Arial, white legend box, 600 dpi RGB TIFF (LZW) + vector PDF
with embedded TrueType fonts + PNG.

    python cotilt_landscape.py   # data, ~6 min
    python figure_s18c.py        # writes outputs/Figure_S18C.pdf/.png/.tif
"""
import csv

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from cotilt_landscape import A_NM, ALPHA_DEG, OUTPUT_DIR, basis, theta_observed

JACS_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 7.0,
    "axes.titlesize": 7.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "grid.linewidth": 0.5,
    "lines.linewidth": 1.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
}
LEG = dict(frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
PANEL_IN = (2.4, 2.4)
MINUS = mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−"))


def cotilt_curve():
    with (OUTPUT_DIR / "cotilt_landscape.csv").open(encoding="utf-8") as handle:
        rows = [r for r in csv.DictReader(handle)
                if float(r["B_T"]) == 0.5 and float(r["K1_Jpm3"]) == -2.0e4
                and r["dipole"] == "26-neighbour" and float(r["psi_deg"]) == 30.0]
    rows.sort(key=lambda r: float(r["theta_deg"]))
    return np.array([float(r["theta_deg"]) for r in rows]), np.array([float(r["dE_kBT"]) for r in rows])


def save(fig, stem):
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), bbox_inches="tight", dpi=600)
    fig.savefig(stem.with_suffix(".tif"), bbox_inches="tight", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    with Image.open(stem.with_suffix(".tif")) as image:
        flat = Image.new("RGB", image.size, "white")
        flat.paste(image, mask=image.getchannel("A") if "A" in image.getbands() else None)
    flat.save(stem.with_suffix(".tif"), compression="tiff_lzw", dpi=(600, 600))
    print(f"wrote {stem.name}.pdf/.png/.tif")


def main():
    t, e = cotilt_curve()
    theta_obs = theta_observed(basis(A_NM, ALPHA_DEG))
    print(f"theta_obs = {theta_obs:.3f} deg, dE there = {np.interp(theta_obs, t, e):.3f} kBT per particle")
    with mpl.rc_context(JACS_RC):
        fig, ax = plt.subplots(figsize=PANEL_IN)
        ax.plot(t, e, color="black", lw=1.3)
        ax.plot([theta_obs], [np.interp(theta_obs, t, e)], "*", ms=8, mfc="white", mec="black", mew=0.9,
                label=r"$\mathbf{B}$ // $\mathbf{g}_{1,1.4,1}^{\mathrm{SL}}$")
        ax.set_xlim(0.0, 30.0); ax.set_ylim(-0.1, 4.2)
        ax.set_xlabel(r"Superlattice tilt $\theta$ (°)"); ax.set_ylabel(r"$\Delta E$ per particle ($k_BT$)")
        ax.legend(loc="upper left", **LEG)
        ax.grid(alpha=0.25)
        ax.yaxis.set_major_formatter(MINUS)
        save(fig, OUTPUT_DIR / "Figure_S18C")


if __name__ == "__main__":
    main()
