"""Step 3a: bend radiation loss of the 300 x 950 nm SiN strip in water at 1310 nm (femwell).

Conformal map: a bend of radius R becomes a straight guide with n(x) -> n(x) (1 + x/R). Light escapes
where the mapped cladding index exceeds n_eff: first into the oxide below (x_c ~ 0.12 R), then the
water (x_c ~ 0.23 R). The window must reach past that point, so it grows with R; an absorbing frame
at its edge takes the escaping light, and Im(n_eff) gives the loss. The mode is chosen as the one
with most power in the nitride core (frame-trapped modes are rejected).
"""
import os, numpy as np
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes
from common import water, n_sin, n_ox, grid, T_SIN

LAM, W = 1.31, 0.95
NW, NC, NB = water(LAM)[0], n_sin(LAM), n_ox(LAM)

def bend_loss(R, pml=4.0):
    half = max(10.0, 0.30 * R + 8.0)
    xs = grid([-W/2, W/2], -half, half, n_out=40); ys = grid([0.0, T_SIN], -8.0, 8.0)
    mesh = MeshTri.init_tensor(xs, ys).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= W/2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0())
    n = np.full(b.N, NW, dtype=complex)
    n[b.get_dofs(elements="box")] = NB; n[b.get_dofs(elements="core")] = NC
    xc, yc = b.doflocs
    n = n * (1 + xc / R)
    dx = np.maximum(np.abs(xc) - (half - pml), 0) / pml; dy = np.maximum(np.abs(yc) - (8.0 - 2.0), 0) / 2.0
    n = n + 1j * 0.15 * (dx**2 + dy**2)
    best = None
    for m in compute_modes(b, n**2, wavelength=LAM, num_modes=6, order=1, n_guess=1.62):
        if m.te_fraction < 0.5: continue
        f = float(np.real(m.calculate_power(elements="core")) / np.real(m.calculate_power()))
        if best is None or f > best[0]: best = (f, m)
    f, m = best
    return 4.343 * 4 * np.pi * np.imag(m.n_eff) / (LAM * 1e-4), f, float(np.real(m.n_eff))

if __name__ == "__main__":
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data/bends.csv")
    rows = []
    for R in (25, 40, 60, 80, 100, 150):
        L, f, ne = bend_loss(R); rows.append((R, L, f, ne)); print(f"R {R:4d} um  loss {L:10.3g} dB/cm  core power {f:.2f}  n_eff {ne:.4f}", flush=True)
    np.savetxt(out, rows, delimiter=",", header="R_um,bend_loss_dB_cm,core_fraction,n_eff", comments="")
