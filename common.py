"""Shared materials and mesh helpers (water from Segelstein 1981, SiN Cauchy, SiO2 Malitson)."""
import os, numpy as np
T_SIN = 0.300
N_ADL, T_ADL = 1.45, 0.005            # molecular layer: index and thickness used for the derivative
DNDT = dict(water=-1.0e-4, sin=2.45e-5, ox=0.95e-5)   # thermo-optic coefficients, 1/K (typical values)
WG_LOSS_DB = 1.0                      # dB/cm, assumed
SNR_DB = 60.0
CASES = [(0.85, 0.70), (1.31, 0.95), (1.55, 1.20)]   # (wavelength um, strip width um); 0.95/1.2 = CORNERSTONE kit widths

wat = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data/water_segelstein.csv"), delimiter=",", skiprows=1)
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

