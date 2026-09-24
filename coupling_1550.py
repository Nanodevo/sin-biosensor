"""Step 3 at 1550 nm (C-band, 300 x 1200 nm strip): supermode coupling fit + bend check at R 40, for the C-band bank."""
import os, numpy as np
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes
from common import water, n_sin, n_ox, grid, T_SIN
LAM, W = 1.55, 1.20
NW, NC, NB = water(LAM)[0], n_sin(LAM), n_ox(LAM)
H = os.path.dirname(os.path.abspath(__file__))
def split(gap, half=8.0):
    x1, x2 = gap/2, gap/2 + W
    mesh = MeshTri.init_tensor(grid([-x2, -x1, x1, x2], -half, half), grid([0.0, T_SIN], -half, half)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) >= x1) * (np.abs(x[0]) <= x2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = NW**2
    eps[b.get_dofs(elements="box")] = NB**2; eps[b.get_dofs(elements="core")] = NC**2
    ms = sorted([m for m in compute_modes(b, eps, wavelength=LAM, num_modes=6, order=1) if m.te_fraction > 0.5], key=lambda m: -np.real(m.n_eff))
    return float(np.real(ms[0].n_eff - ms[1].n_eff))
def bend(R, pml=4.0):
    half = max(10.0, 0.30 * R + 8.0)
    mesh = MeshTri.init_tensor(grid([-W/2, W/2], -half, half, n_out=40), grid([0.0, T_SIN], -8.0, 8.0)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= W/2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); n = np.full(b.N, NW, dtype=complex)
    n[b.get_dofs(elements="box")] = NB; n[b.get_dofs(elements="core")] = NC
    xc, yc = b.doflocs; n = n * (1 + xc / R)
    dx = np.maximum(np.abs(xc) - (half - pml), 0) / pml; dy = np.maximum(np.abs(yc) - 6.0, 0) / 2.0
    n = n + 1j * 0.15 * (dx**2 + dy**2)
    best = max(((float(np.real(m.calculate_power(elements="core")) / np.real(m.calculate_power())), m)
                for m in compute_modes(b, n**2, wavelength=LAM, num_modes=40, order=1, n_guess=1.575) if m.te_fraction > 0.5), key=lambda t: t[0])
    return 4.343 * 4 * np.pi * np.imag(best[1].n_eff) / (LAM * 1e-4)
if __name__ == "__main__":
    gaps = [0.4, 0.5, 0.6, 0.8, 1.0, 1.2]
    rows = [(g, split(g)) for g in gaps]
    np.savetxt(os.path.join(H, "data/coupling_1550.csv"), rows, delimiter=",", header="gap_um,dn_split", comments="")
    for g, d in rows: print(f"gap {g:.1f}  split {d:.2e}", flush=True)
    for R in (40, 60):
        L = bend(R); print(f"bend R {R}: {L:.3g} dB/cm", flush=True)
        with open(os.path.join(H, "data/bends_1550.csv"), "a") as f: f.write(f"{R},{L}\n")
