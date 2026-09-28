"""Fig. 1: what water does to light between 600 nm and 1800 nm (Segelstein 1981), with the three bands marked."""
import os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__))
w = np.loadtxt(os.path.join(H, "data/water_segelstein.csv"), delimiter=",", skiprows=1)
lam, n, k = w[:, 0], w[:, 1], w[:, 2]
alpha_db = 4 * np.pi * k / (lam * 1e-4) * 4.343
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
ax[0].semilogy(lam * 1e3, alpha_db, color="#1d2b4f"); ax[0].set(xlabel="wavelength (nm)", ylabel="absorption of bulk water (dB/cm)", title="(a) water absorption: two orders of magnitude between 850 and 1550 nm")
# labels sit in empty parts of the axes (left of 850 and 1310 above the curve, right of 1550 above it), never on a line
for x, c, (tx, ty, ha) in ((850, "#8a93a3", (835, 2.0, "right")), (1310, "#d9731f", (1295, 40.0, "right")), (1550, "#8a93a3", (1565, 90.0, "left"))):
    a = float(np.interp(x / 1e3, lam, alpha_db)); ax[0].axvline(x, color=c, ls="--"); ax[0].plot(x, a, "o", color=c, ms=4)
    ax[0].text(tx, ty, f"{x} nm\n{a:.2g} dB/cm", fontsize=8.5, color=c, ha=ha, va="center")
ax[1].plot(lam * 1e3, n, color="#0f5e6e"); ax[1].set(xlabel="wavelength (nm)", ylabel="refractive index of water", title="(b) the index the sensor measures changes in")
for x in (850, 1310, 1550): ax[1].axvline(x, color="#bbb", ls="--")
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(H, "img/fig0_water.png"), dpi=170); print("fig0 ok")
