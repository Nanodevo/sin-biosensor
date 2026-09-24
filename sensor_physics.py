"""Step 1 + 2: what a 300 nm silicon-nitride ring in water can sense, at 850, 1310 and 1550 nm.

For each wavelength (strip width chosen for single-mode TE on 300 nm SiN), femwell solves the TE mode
of the nitride strip on oxide with water above (cladding opened), then re-solves after small changes:
  - water index +-0.002        -> bulk sensitivity dn_eff/dn_water
  - wavelength +-5 nm          -> group index n_g
  - a thin molecular layer     -> surface sensitivity dn_eff per nm of bound layer (n = 1.45, conformal)
  - +1 K (water, SiN, oxide)   -> thermal drift of the resonance
Losses: water absorption (Segelstein 1981) enters the mode through dn_eff/dn_water (first-order
perturbation), plus an assumed 1 dB/cm waveguide loss (roughness etc.; the foundry qualifies < 0.6 dB/cm
for clad C-band waveguides). Detection limit: resonance tracked by Lorentzian fitting with
sigma_lambda = FWHM / (4.7 SNR^0.25) (White & Fan 2008), SNR 60 dB, LOD = 3 sigma / sensitivity.
Run with the cpo-pic venv (femwell). Results are cached in data/physics.csv.
"""
import os, numpy as np
from skfem import Basis, ElementTriP0, MeshTri
from femwell.maxwell.waveguide import compute_modes

T_SIN = 0.300
N_ADL, T_ADL = 1.45, 0.005            # molecular layer: index and thickness used for the derivative
DNDT = dict(water=-1.0e-4, sin=2.45e-5, ox=0.95e-5)   # thermo-optic coefficients, 1/K (typical values)
WG_LOSS_DB = 1.0                      # dB/cm, assumed
SNR_DB = 60.0
CASES = [(0.85, 0.70), (1.31, 0.95), (1.55, 1.20)]   # (wavelength um, strip width um); 0.95/1.2 = CORNERSTONE kit widths

wat = np.loadtxt(os.path.join(os.path.dirname(__file__), "data/water_segelstein.csv"), delimiter=",", skiprows=1)
def water(lam):
    return float(np.interp(lam, wat[:, 0], wat[:, 1])), float(np.exp(np.interp(lam, wat[:, 0], np.log(wat[:, 2]))))

def n_sin(lam):   # LPCVD SiN, simple Cauchy fit through ~2.02 @ 0.85 and ~1.996 @ 1.55 (approximate)
    return 1.9855 + 0.0253 / lam**2

def n_ox(lam):    # thermal SiO2, Sellmeier (Malitson 1965)
    l2 = lam**2
    return np.sqrt(1 + 0.6961663*l2/(l2-0.0684043**2) + 0.4079426*l2/(l2-0.1162414**2) + 0.8974794*l2/(l2-9.896161**2))

def grid(anchors, lo, hi, d0=0.004, n_out=26, n_in=10):
    anchors = sorted(set(anchors))
    pts = [np.array([lo, hi]), np.asarray(anchors, float)]
    for a, b in zip(anchors[:-1], anchors[1:]): pts.append(np.linspace(a, b, n_in))
    for a in anchors:
        for s, span in ((-1, a - lo), (1, hi - a)):
            if span > d0: pts.append(a + s * np.geomspace(d0, span, n_out))
    g = np.unique(np.concatenate(pts)); return g[(g >= lo) & (g <= hi)]

def neff(lam, w, n_top, n_core, n_box, t_adl=0.0, half=6.0):
    xa = [-w/2, w/2]; ya = [0.0, T_SIN]
    if t_adl: xa += [-w/2 - t_adl, w/2 + t_adl]; ya += [T_SIN + t_adl]
    mesh = MeshTri.init_tensor(grid(xa, -half, half), grid(ya, -half, half)).with_subdomains({
        "core": lambda x: (np.abs(x[0]) <= w/2) * (x[1] >= 0) * (x[1] <= T_SIN),
        "adl": lambda x: (np.abs(x[0]) <= w/2 + t_adl) * (x[1] >= 0) * (x[1] <= T_SIN + t_adl) * ((np.abs(x[0]) > w/2) + (x[1] > T_SIN) > 0),
        "box": lambda x: x[1] < 0})
    b = Basis(mesh, ElementTriP0()); eps = b.zeros(dtype=complex); eps[:] = n_top**2
    eps[b.get_dofs(elements="box")] = n_box**2
    if t_adl: eps[b.get_dofs(elements="adl")] = N_ADL**2
    eps[b.get_dofs(elements="core")] = n_core**2
    ms = [m for m in compute_modes(b, eps, wavelength=lam, num_modes=3, order=1) if m.te_fraction > 0.5]
    return float(np.real(max(ms, key=lambda m: np.real(m.n_eff)).n_eff))

CSV = os.path.join(os.path.dirname(__file__), "data/physics.csv")
if os.path.exists(CSV):
    rows = np.loadtxt(CSV, delimiter=",", skiprows=1, ndmin=2)
else:
    rows = []
    for lam, w in CASES:
        nw, kw = water(lam); nc, nb = n_sin(lam), n_ox(lam)
        n0 = neff(lam, w, nw, nc, nb)
        d = 0.002; S_w = (neff(lam, w, nw + d, nc, nb) - neff(lam, w, nw - d, nc, nb)) / (2 * d)
        dl = 0.005; ng = n0 - lam * (neff(lam + dl, w, water(lam + dl)[0], n_sin(lam + dl), n_ox(lam + dl))
                                   - neff(lam - dl, w, water(lam - dl)[0], n_sin(lam - dl), n_ox(lam - dl))) / (2 * dl)
        S_s = (neff(lam, w, nw, nc, nb, t_adl=T_ADL) - n0) / (T_ADL * 1e3)          # dn_eff per nm of layer
        dT = neff(lam, w, nw + DNDT["water"], nc + DNDT["sin"], nb + DNDT["ox"]) - n0  # per kelvin
        rows.append((lam, w, nw, kw, n0, ng, S_w, S_s, dT))
        print(f"solved {lam} um")
    rows = np.array(rows)
    np.savetxt(CSV, rows, delimiter=",", header="lam_um,w_um,n_water,k_water,n_eff,n_g,dneff_dnw,dneff_per_nm_layer,dneff_per_K", comments="")

print(f"{'lam':>5} {'w':>5} {'n_eff':>7} {'n_g':>6} {'dn/dnw':>7} {'S nm/RIU':>9} {'water dB/cm':>11} {'Q_i':>8} {'FWHM pm':>8} "
      f"{'LOD RIU':>9} {'pm/nm layer':>11} {'pm/K':>6} {'K per LOD':>9}")
out = []
for lam, w, nw, kw, n0, ng, S_w, S_s, dT in rows:
    a_w = 4 * np.pi * kw / (lam * 1e-4)                   # bulk water, 1/cm
    a = S_w * a_w + WG_LOSS_DB / 4.343                    # mode power loss, 1/cm
    Qi = 2 * np.pi * ng / (lam * 1e-4 * a)
    fwhm = lam * 1e3 / (Qi / 2)                           # nm, loaded Q at critical coupling = Qi/2
    S = lam * 1e3 * S_w / ng                              # nm/RIU
    sig = fwhm / (4.7 * (10 ** (SNR_DB / 10)) ** 0.25)
    lod = 3 * sig / S
    s_surf = lam * 1e3 * S_s / ng * 1e3                   # pm per nm of layer
    s_T = lam * 1e3 * dT / ng * 1e3                       # pm per K
    out.append((lam, S, a_w * 4.343, Qi, fwhm * 1e3, lod, s_surf, s_T, lod * S / abs(dT * lam * 1e3 / ng)))
    print(f"{lam:5.2f} {w:5.2f} {n0:7.4f} {ng:6.3f} {S_w:7.3f} {S:9.1f} {a_w*4.343:11.1f} {Qi:8.0f} {fwhm*1e3:8.1f} "
          f"{lod:9.1e} {s_surf:11.2f} {s_T:6.1f} {out[-1][-1]:9.1e}")
np.savetxt(os.path.join(os.path.dirname(__file__), "data/figures_of_merit.csv"), np.array(out), delimiter=",",
           header="lam_um,S_nm_per_RIU,water_dB_cm,Q_intrinsic,FWHM_pm_loaded,LOD_RIU,pm_per_nm_layer,pm_per_K,K_equal_to_LOD", comments="")
