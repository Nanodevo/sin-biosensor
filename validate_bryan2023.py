"""Check the model against a measured chip: Bryan et al., ACS Sensors 8, 739 (2023), doi 10.1021/acssensors.2c02276.
AIM Photonics 300 mm SiN: 220 nm thick x 1.5 um wide strip, water cladding on the sensing ring, 1550 nm TE,
ring diameter 197.27 um, gap 650 nm. Measured: Q 1.3e4 in water, 179.7 +- 36 nm/RIU (152 devices),
< 2 pm/C drift, FSR 2.2 nm. This script predicts the same quantities with the same method as the study.
"""
import os, numpy as np
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes
import common
from common import water, n_ox, grid, DNDT
LAM, W, T = 1.55, 1.50, 0.220
R, GAP, Q_MEAS, S_MEAS = 197.27 / 2, 0.65, 1.3e4, 179.7
N_SIN = 1.98                         # the paper's value
NW, KW = water(LAM); NB = n_ox(LAM)

def neff(n_top, n_core, n_box, lam=LAM, half=5.0):
    mesh = MeshTri.init_tensor(grid([-W/2, W/2], -half, half), grid([0.0, T], -half, half)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= W/2) * (x[1] >= 0) * (x[1] <= T), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = n_top**2
    eps[b.get_dofs(elements="box")] = n_box**2; eps[b.get_dofs(elements="core")] = n_core**2
    ms = [m for m in compute_modes(b, eps, wavelength=lam, num_modes=4, order=1) if m.te_fraction > 0.5]
    return float(np.real(max(ms, key=lambda m: np.real(m.n_eff)).n_eff))

def split(gap, half=6.0):
    x1, x2 = gap/2, gap/2 + W
    mesh = MeshTri.init_tensor(grid([-x2, -x1, x1, x2], -half, half), grid([0.0, T], -half, half)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) >= x1) * (np.abs(x[0]) <= x2) * (x[1] >= 0) * (x[1] <= T), "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = NW**2
    eps[b.get_dofs(elements="box")] = NB**2; eps[b.get_dofs(elements="core")] = N_SIN**2
    ms = sorted([m for m in compute_modes(b, eps, wavelength=LAM, num_modes=6, order=1) if m.te_fraction > 0.5], key=lambda m: -np.real(m.n_eff))
    return float(np.real(ms[0].n_eff - ms[1].n_eff))

n0 = neff(NW, N_SIN, NB); d = 0.002
Sw = (neff(NW + d, N_SIN, NB) - neff(NW - d, N_SIN, NB)) / (2 * d)
dl = 0.005
ng = n0 - LAM * (neff(water(LAM + dl)[0], N_SIN, n_ox(LAM + dl), LAM + dl) - neff(water(LAM - dl)[0], N_SIN, n_ox(LAM - dl), LAM - dl)) / (2 * dl)
dT = neff(NW + DNDT["water"], N_SIN + DNDT["sin"], NB + DNDT["ox"]) - n0
L = 2 * np.pi * R
S = LAM * 1e3 * Sw / ng; FSR = LAM**2 / (ng * L) * 1e3; drift = LAM * 1e3 * dT / ng * 1e3
a_w = 4 * np.pi * KW / (LAM * 1e-4); a_mode_w = Sw * a_w
Qi_water_only = 2 * np.pi * ng / (LAM * 1e-4 * a_mode_w)
# what extra loss (dB/cm) explains the measured loaded Q if critically coupled (Q_i = 2 Q_L) or weakly coupled (Q_i ~ Q_L)?
for label, Qi in (("critically coupled, Q_i = 2 Q_meas", 2 * Q_MEAS), ("weakly coupled, Q_i = Q_meas", Q_MEAS)):
    a_tot = 2 * np.pi * ng / (LAM * 1e-4 * Qi); extra = (a_tot - a_mode_w) * 4.343
    print(f"{label}: total loss {a_tot*4.343:.1f} dB/cm, of which water {a_mode_w*4.343:.1f}, other {extra:.1f} dB/cm")
dn = split(GAP); kap = np.pi * dn / LAM
gamma = (2 * np.pi / LAM) * np.sqrt(n0**2 - NW**2)
K = np.sin(kap * np.sqrt(2 * np.pi * R / gamma))**2
print(f"n_eff {n0:.4f}  n_g {ng:.3f}  dneff/dnw {Sw:.3f}")
print(f"S predicted {S:.0f} nm/RIU   measured {S_MEAS} +- 36")
print(f"FSR predicted {FSR:.2f} nm   measured 2.2 (2.183)")
print(f"drift predicted {drift:.1f} pm/K   measured < 2 pm/C")
print(f"Q_i from water alone {Qi_water_only:.0f}   measured Q 13000")
print(f"coupling at gap {GAP} um: split {dn:.2e}, kappa {kap:.4f}/um, gamma {gamma:.2f}/um, K per pass {K:.3f}; round-trip water loss {1-np.exp(-a_mode_w*L*1e-4):.3f}")
