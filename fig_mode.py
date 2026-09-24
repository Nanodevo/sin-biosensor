"""Fig. 2: the TE mode of the 300 x 950 nm strip at 1310 nm with water above; how much of it lives in the water."""
import os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes
from common import water, n_sin, n_ox, grid, T_SIN
H = os.path.dirname(os.path.abspath(__file__))
LAM, W = 1.31, 0.95; NW, NC, NB = water(LAM)[0], n_sin(LAM), n_ox(LAM)
def solve(w, ntop, tag):
    half = 3.0
    mesh = MeshTri.init_tensor(grid([-w/2, w/2], -half, half, n_out=30), grid([0.0, T_SIN], -half, half, n_out=30)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= w/2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0,
        "top": lambda x: (x[1] > T_SIN) + ((x[1] >= 0) * (np.abs(x[0]) > w/2)) > 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = ntop**2
    eps[b.get_dofs(elements="box")] = NB**2; eps[b.get_dofs(elements="core")] = NC**2
    m = max([m for m in compute_modes(b, eps, wavelength=LAM, num_modes=3, order=1) if m.te_fraction > 0.5], key=lambda m: np.real(m.n_eff))
    P = np.real(m.calculate_power()); fr = {k: float(np.real(m.calculate_power(elements=k)) / P) for k in ("core", "box", "top")}
    print(tag, "n_eff", round(float(np.real(m.n_eff)), 4), "fractions", {k: round(v, 3) for k, v in fr.items()}, flush=True)
    return m, fr
m, fr = solve(W, NW, "1310 nm, water")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.3, 1]})
m.plot_intensity(ax=ax[0], colorbar=False)
ax[0].set(xlim=(-1.6, 1.6), ylim=(-1.2, 1.4), xlabel="x (µm)", ylabel="y (µm)", title="(a) TE mode intensity, 300 × 950 nm SiN, water above, 1310 nm")
for (x0, y0, w_, h_, c, t) in ((-W/2, 0, W, T_SIN, "w", "SiN"), (-1.6, -1.2, 3.2, 1.2, "none", ""), (-1.6, T_SIN, 3.2, 1.1, "none", "")):
    ax[0].add_patch(plt.Rectangle((x0, y0), w_, h_, fill=False, ec=c, lw=1.2)); 
ax[0].text(0, 0.15, "SiN", color="w", ha="center", fontsize=9); ax[0].text(-1.5, -1.05, "SiO₂ (buried oxide)", color="w", fontsize=9); ax[0].text(-1.5, 1.2, "water", color="w", fontsize=9)
labels = ["nitride core", "oxide below", "water (and sides)"]; vals = [fr["core"], fr["box"], fr["top"]]
ax[1].barh(labels, [100 * v for v in vals], color=["#d9731f", "#8a93a3", "#0f5e6e"])
for i, v in enumerate(vals): ax[1].text(100 * v + 1, i, f"{100*v:.0f} %", va="center", fontsize=10)
ax[1].set(xlim=(0, 100), xlabel="share of the mode power", title="(b) where the light is")
fig.tight_layout(); fig.savefig(os.path.join(H, "img/fig1_mode.png"), dpi=170); print("fig1 ok")
