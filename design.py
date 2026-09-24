"""Step 4: fix the design at 1310 nm from the solver results, and draw the figures.

Inputs (data/): physics.csv (sensor_physics.py), bends.csv (bends.py), coupling.csv (coupling_and_bends.py).
Radius: smallest radius whose bend radiation is below 0.1 dB/cm, rounded up to 5 um (and >= the kit's 25 um).
Gap: critical coupling, K(gap) = round-trip power loss of the ring (deepest notch, loaded Q = Q_i / 2).
Ring transmission: T = (a^2 - 2 a r cos phi + r^2) / (1 - 2 a r cos phi + (a r)^2), r = sqrt(1 - K),
a = exp(-alpha L / 2) the round-trip field amplitude.
"""
import json, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__))
ld = lambda f: np.loadtxt(os.path.join(H, "data", f), delimiter=",", skiprows=1, ndmin=2)
phys, fom, bends, cp = ld("physics.csv"), ld("figures_of_merit.csv"), ld("bends.csv"), ld("coupling.csv")
LAM = 1.31
p = phys[np.argmin(abs(phys[:, 0] - LAM))]; f = fom[np.argmin(abs(fom[:, 0] - LAM))]
_, W, NW, KW, NEFF, NG, SW, SS, DT = p
WG_DB, SNR_DB = 1.0, 60.0

# radius: bend radiation is negligible from the kit minimum (25 um) up (bends.csv), so the radius is
# chosen for the free spectral range (> 3 nm, room to track shifts without wrapping) and footprint
R = 40.0
bend_db = float(np.interp(R, bends[:, 0], bends[:, 1]))
# losses
a_w = 4 * np.pi * KW / (LAM * 1e-4)
alpha = SW * a_w + (WG_DB + bend_db) / 4.343                  # 1/cm, power
L = 2 * np.pi * R                                             # um
loss_rt = 1 - np.exp(-alpha * L * 1e-4)
# coupling fit
kap = np.pi * cp[:, 1] / LAM
m, b0 = np.polyfit(cp[:, 0] - 0.3, np.log(kap), 1); gamma, k0 = -m, np.exp(b0)
K = lambda g: np.sin(k0 * np.exp(-gamma * (g - 0.3)) * np.sqrt(2 * np.pi * R / gamma)) ** 2
gg = np.linspace(0.3, 1.6, 2000); g_c = float(gg[np.argmin(abs(K(gg) - loss_rt))])
Qi = 2 * np.pi * NG / (LAM * 1e-4 * alpha); FSR = LAM**2 / (NG * L) * 1e3   # nm
S = LAM * 1e3 * SW / NG
design = dict(wavelength_um=LAM, width_um=W, radius_um=R, bend_loss_dB_cm=bend_db, gap_critical_um=round(g_c, 3),
              roundtrip_loss=loss_rt, Q_intrinsic=Qi, Q_loaded=Qi / 2, FSR_nm=FSR, S_nm_per_RIU=S,
              kappa0_per_um=k0, gamma_per_um=gamma, pm_per_K=float(f[7]), pm_per_nm_layer=float(f[6]), LOD_RIU=float(f[5]))
json.dump(design, open(os.path.join(H, "data/design.json"), "w"), indent=1)
for k, v in design.items(): print(f"{k:18s} {v:.4g}" if isinstance(v, float) else f"{k:18s} {v}")

def T(dl_nm, g, dn_eff=0.0):
    r, a = np.sqrt(1 - K(g)), np.exp(-alpha * L * 1e-4 / 2)
    phi = 2 * np.pi * (dl_nm * 1e-3) * NG * L / LAM**2 - 2 * np.pi * dn_eff * L / LAM
    return (a*a - 2*a*r*np.cos(phi) + r*r) / (1 - 2*a*r*np.cos(phi) + (a*r)**2)

C = dict(navy="#1d2b4f", amber="#d9731f", teal="#0f5e6e", grey="#8a93a3")
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
lam = fom[:, 0]; lbl = [f"{int(x*1000)} nm" for x in lam]
ax[0].bar(lbl, fom[:, 2], color=[C["grey"], C["amber"], C["grey"]]); ax[0].set_yscale("log")
ax[0].set(ylabel="water absorption (dB/cm)", title="(a) what the water costs")
ax[1].bar(lbl, fom[:, 3] / 1e3, color=[C["grey"], C["amber"], C["grey"]]); ax[1].set(ylabel="intrinsic Q (thousands)", title="(b) resonance sharpness")
ax[2].bar(lbl, fom[:, 5] * 1e6, color=[C["grey"], C["amber"], C["grey"]]); ax[2].set(ylabel="detection limit (10$^{-6}$ RIU)", title="(c) smallest detectable change")
for a in ax: a.grid(alpha=0.3, axis="y")
fig.suptitle("300 nm SiN ring in water: wavelength choice (femwell modes + Segelstein water data)", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(H, "img/fig1_wavelength.png"), dpi=170); plt.close(fig)

fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
ax[0].semilogy(bends[:, 0], np.maximum(bends[:, 1], 1e-12), "o-", color=C["navy"]); 
ax[0].axvline(R, color=C["amber"]); ax[0].set(xlabel="ring radius (µm)", ylabel="bend radiation (dB/cm)", title=f"(a) bend radiation: negligible; R = {R:.0f} µm")
ax[1].semilogy(gg, K(gg), color=C["navy"]); ax[1].axhline(loss_rt, color=C["amber"], ls="--", label="round-trip loss")
ax[1].axvline(g_c, color=C["amber"]); ax[1].plot(cp[:, 0], np.sin(kap * np.sqrt(2*np.pi*R/gamma))**2, "o", color=C["teal"], label="mode-solver points")
ax[1].set(xlabel="bus-ring gap (µm)", ylabel="power coupled per pass", title=f"(b) critical gap: {g_c:.2f} µm", ylim=(1e-4, 1)); ax[1].legend(fontsize=8, loc="lower left")
dl = np.linspace(-0.08, 0.08, 3000)
for g, col in zip((g_c - 0.1, g_c, g_c + 0.1), (C["teal"], C["amber"], C["navy"])):
    ax[2].plot(dl * 1e3, 10 * np.log10(T(dl, g)), color=col, label=f"gap {g:.2f} µm")
ax[2].set(xlabel="detuning (pm)", ylabel="through transmission (dB)", title="(c) the three gaps on the chip"); ax[2].legend(fontsize=8)
for a in ax: a.grid(alpha=0.3)
fig.suptitle("Radius and gap at 1310 nm, 300 × 950 nm SiN in water", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(H, "img/fig2_radius_gap.png"), dpi=170); plt.close(fig)

# sensing: bulk change of 1e-4 RIU plus 0.5 K drift; reference ring removes the drift
dl = np.linspace(-0.03, 0.06, 3000)
dn_b = SW * 1e-4; dn_T = DT * 0.5
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
ax[0].plot(dl * 1e3, 10*np.log10(T(dl, g_c)), color=C["grey"], label="sensor, start")
ax[0].plot(dl * 1e3, 10*np.log10(T(dl, g_c, dn_b + dn_T)), color=C["amber"], label="sensor: sample + 0.5 K")
ax[0].plot(dl * 1e3, 10*np.log10(T(dl, g_c, dn_T)), color=C["navy"], ls="--", label="open reference, no capture layer: 0.5 K only")
ax[0].set(xlabel="detuning (pm)", ylabel="transmission (dB)", title="(a) a 10$^{-4}$ RIU sample and a 0.5 K drift"); ax[0].legend(fontsize=8)
temps = np.linspace(0, 1, 50)
ax[1].plot(temps, f[7] * temps, color=C["navy"], label="drift of one ring (pm)")
ax[1].axhline(f[5] * S * 1e3, color=C["amber"], ls="--", label="shift at the detection limit (pm)")
ax[1].set(xlabel="temperature change (K)", ylabel="resonance shift (pm)", title=f"(b) {f[8]*1000:.0f} mK already equals the detection limit"); ax[1].legend(fontsize=8)
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(H, "img/fig3_sensing.png"), dpi=170); plt.close(fig)
print("figures written")
