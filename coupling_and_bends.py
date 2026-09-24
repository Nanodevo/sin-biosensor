"""Step 3: ring radius (bend loss in water) and bus-ring gap (critical coupling), 1310 nm, 300 x 950 nm SiN.

Bend loss: conformal transformation n(x) -> n(x) (1 + x/R) for a bend of radius R, with an absorbing
region at the outer edges; the imaginary part of n_eff gives the radiation loss (femwell).
Coupling: two parallel strips in water; the even/odd supermode split gives kappa = pi dn / lambda
(per um), fitted to kappa0 exp(-gamma (gap - g0)). A ring beside a straight bus sees a gap that
opens as g0 + z^2 / 2R, so the power coupled per pass is K = sin^2(kappa0 sqrt(2 pi R / gamma)).
Critical coupling (deepest notch): K equals the round-trip power loss of the ring.
Run with the cpo-pic venv. Cached in data/bends.csv and data/coupling.csv.
"""
import os, numpy as np
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes
from common import water, n_sin, n_ox, grid, T_SIN, WG_LOSS_DB

LAM, W = 1.31, 0.95
NW, KW = water(LAM); NC, NB = n_sin(LAM), n_ox(LAM)
HERE = os.path.dirname(os.path.abspath(__file__))

def bend_loss_db_per_cm(R, half=8.0, pml=2.0):
    xs = grid([-W/2, W/2], -half, half, n_out=30); ys = grid([0.0, T_SIN], -half, half)
    mesh = MeshTri.init_tensor(xs, ys).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= W/2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0())
    n = np.full(b.N, NW, dtype=complex)
    n[b.get_dofs(elements="box")] = NB; n[b.get_dofs(elements="core")] = NC
    xc = b.doflocs[0]; yc = b.doflocs[1]
    n = n * (1 + xc / R)                                          # conformal map of the bend
    edge = np.maximum(np.maximum(np.abs(xc), np.abs(yc)) - (half - pml), 0) / pml
    n = n + 1j * 0.3 * edge**2                                    # absorbing frame
    ms = [m for m in compute_modes(b, n**2, wavelength=LAM, num_modes=4, order=1) if m.te_fraction > 0.5]
    m = max(ms, key=lambda m: np.real(m.n_eff))
    alpha = 4 * np.pi * np.imag(m.n_eff) / (LAM * 1e-4)          # 1/cm (power)
    return 4.343 * alpha

def supermode_split(gap, half=8.0):
    x1, x2 = gap/2, gap/2 + W
    xs = grid([-x2, -x1, x1, x2], -half, half); ys = grid([0.0, T_SIN], -half, half)
    mesh = MeshTri.init_tensor(xs, ys).with_subdomains({
        "core": lambda x: (np.abs(x[0]) >= x1) * (np.abs(x[0]) <= x2) * (x[1] >= 0) * (x[1] <= T_SIN), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = NW**2
    eps[b.get_dofs(elements="box")] = NB**2; eps[b.get_dofs(elements="core")] = NC**2
    ms = sorted([m for m in compute_modes(b, eps, wavelength=LAM, num_modes=6, order=1) if m.te_fraction > 0.5],
                key=lambda m: -np.real(m.n_eff))
    return float(np.real(ms[0].n_eff - ms[1].n_eff))

if __name__ == "__main__":
    fb = os.path.join(HERE, "data/bends.csv")
    if not os.path.exists(fb):
        rows = [(R, bend_loss_db_per_cm(R)) for R in (20, 30, 40, 60, 80, 120)]
        np.savetxt(fb, rows, delimiter=",", header="R_um,bend_loss_dB_cm", comments="")
    bends = np.loadtxt(fb, delimiter=",", skiprows=1)
    print("radius um   bend loss dB/cm (radiation only)")
    for R, L in bends: print(f"{R:9.0f} {L:12.3g}")
    fc = os.path.join(HERE, "data/coupling.csv")
    if not os.path.exists(fc):
        gaps = np.array([0.3, 0.4, 0.5, 0.6, 0.8, 1.0])
        np.savetxt(fc, [(g, supermode_split(g)) for g in gaps], delimiter=",", header="gap_um,dn_split", comments="")
    cp = np.loadtxt(fc, delimiter=",", skiprows=1)
    kap = np.pi * cp[:, 1] / LAM
    gamma, lnk0 = np.polyfit(cp[:, 0] - 0.3, np.log(kap), 1); gamma = -gamma; k0 = np.exp(lnk0)
    print(f"kappa(gap) = {k0:.4f} exp(-{gamma:.2f} (gap - 0.30 um)) rad/um")
    print("gap um  split")
    for g, dn in cp: print(f"{g:6.2f} {dn:.2e}")
