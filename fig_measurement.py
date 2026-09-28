"""Fig. 7: how the chip would be measured, in the order it is done. (a) the set-up, (b) the loopback first:
the couplers' envelope every ring spectrum is divided by, (c) one normalised sweep with its Lorentzian fit,
(d) the sensorgram of a sensor ring and the open reference, (e) their difference, the binding curve.
The assay is invented for illustration; every conversion uses the design numbers in data/design.json."""
import os, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle
from scipy.optimize import curve_fit
H = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(H, "data/design.json")))
C = dict(navy="#1d2b4f", amber="#d9731f", teal="#0f5e6e", grey="#8a93a3", water="#4fa3c7")
S = d["S_nm_per_RIU"] * 1e3            # pm per RIU
sT = d["pm_per_K"]                      # pm per K
sL = d["pm_per_nm_layer"]               # pm per nm of bound layer
FW = d["wavelength_um"] * 1e6 / d["Q_loaded"]   # loaded linewidth, pm
SIG = FW / (4.7 * (1e6) ** 0.25)        # centre noise per sweep, equation (6), SNR 60 dB
rng = np.random.default_rng(3)

# ---- the assay (illustrative): buffer 0-5 min, sample 5-20 min, buffer rinse 20-35 min
T_IN, T_OUT, T_END = 5.0, 20.0, 35.0
t = np.arange(0, T_END + 1e-9, 0.1)     # one sweep every 6 s
def front(t0, tau=0.15):                # liquid exchange in the cell takes a few seconds
    return np.where(t > t0, 1 - np.exp(-(t - t0) / tau), 0.0)
DN = 4e-4                               # sample index minus running-buffer index (diluted serum)
bulk = S * DN * (front(T_IN) - front(T_OUT))
temp = sT * (0.03 * t + 0.1 * np.sin(2 * np.pi * t / 12))           # the liquid warms by 1 K over the run (the chuck holds the chip, not the liquid), plus a slow ripple
nsb = 3.0 * (1 - np.exp(-1.5 * np.clip(t - T_IN, 0, None))) * (t > T_IN)
nsb = np.where(t > T_OUT, nsb * (0.4 + 0.6 * np.exp(-1.5 * (t - T_OUT))), nsb)   # loosely stuck molecules, mostly rinsed off
R_EQ, K_OBS, K_OFF = 20.0, 0.25, 0.03   # pm at equilibrium, per minute, per minute
spec = np.where(t > T_IN, R_EQ * (1 - np.exp(-K_OBS * (t - T_IN))), 0.0)
spec = np.where(t > T_OUT, R_EQ * (1 - np.exp(-K_OBS * (T_OUT - T_IN))) * np.exp(-K_OFF * (t - T_OUT)), spec)
ref = bulk + temp + nsb + rng.normal(0, SIG, t.size)
sen = bulk + temp + nsb + spec + rng.normal(0, SIG, t.size)
diff = sen - ref

fig = plt.figure(figsize=(12.5, 12.6))
gs = fig.add_gridspec(3, 2, height_ratios=[0.85, 1, 1], hspace=0.27, wspace=0.2)

# ---- (a) the set-up, top view, schematic
a = fig.add_subplot(gs[0, :]); a.set_xlim(0, 100); a.set_ylim(0, 31); a.axis("off")
a.set_title("(a) the set-up, seen from above (schematic, not to scale)", loc="left", fontsize=11)
def box(x, y, w, h, txt, fc="#f4f1ea", ec=C["navy"], fs=9):
    a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=0.8", fc=fc, ec=ec, lw=1.2))
    a.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color=C["navy"])
box(1, 17, 14, 7, "tunable laser\nO-band, 1 pm steps")
for x in (21.5, 25, 28.5):              # three fibre paddles
    a.add_patch(Circle((x, 20.5), 1.6, fc="none", ec=C["teal"], lw=1.4))
a.text(25, 16.2, "polarisation\ncontroller", ha="center", va="top", fontsize=8.5, color=C["teal"])
a.text(25, 12.4, "(the grating couplers\ntake TE only)", ha="center", va="top", fontsize=7.5, color=C["grey"])
a.plot([15.3, 19.9], [20.5, 20.5], color=C["teal"], lw=1.4); a.plot([30.1, 47], [20.5, 20.5], color=C["teal"], lw=1.4)
# stage, chip, fibre array, flow cell, rings
a.add_patch(Rectangle((36, 1), 32, 21, fc="#eef0f3", ec=C["grey"], lw=1, ls="--"))
a.text(52, 1.6, "temperature-controlled chuck", ha="center", va="bottom", fontsize=8, color=C["grey"])
a.add_patch(Rectangle((39, 4.5), 26, 15.5, fc="#dcdfe5", ec=C["navy"], lw=1.2))
a.text(64.3, 5.0, "chip", ha="right", va="bottom", fontsize=8.5, color=C["navy"])
for k in range(8):                      # grating-coupler row
    a.add_patch(Rectangle((44 + 2.2 * k, 17.4), 1.2, 1.3, fc=C["amber"], ec="none"))
a.add_patch(Rectangle((43, 17.0), 18.5, 5.5, fc=C["navy"], alpha=0.25, ec=C["navy"], lw=1.2))
a.text(52.2, 23.3, "fibre array over the coupler row", ha="center", va="bottom", fontsize=8.5, color=C["navy"])
a.plot([47, 47], [20.5, 22.5], color=C["teal"], lw=1.4)
a.plot([57, 57, 72.5], [22.5, 20.5, 20.5], color=C["teal"], lw=1.4)
a.plot([57, 57], [20.5, 22.5], color=C["teal"], lw=1.4)
a.add_patch(FancyBboxPatch((42.5, 6.6), 20, 7.4, boxstyle="round,pad=0.2,rounding_size=1.2", fc=C["water"], alpha=0.3, ec=C["water"], lw=1.4))
for k, lab in enumerate(("S1", "S2", "S3", "REF_O", "REF_C")):
    a.add_patch(Circle((45.5 + 3.6 * k, 11.3), 1.1, fc="none", ec=C["amber"] if k < 4 else C["grey"], lw=1.6))
    a.text(45.5 + 3.6 * k, 9.4, lab, ha="center", va="top", fontsize=6.5, color=C["navy"])
a.text(52.5, 14.4, "flow cell over the openings", ha="center", va="bottom", fontsize=8, color=C["teal"])
box(1, 3, 17, 7, "syringe pump + valve\nbuffer  |  sample")
a.plot([18.3, 42.3], [8.2, 8.2], color=C["water"], lw=2.2)
a.text(35, 8.8, "in", ha="center", va="bottom", fontsize=8, color=C["teal"])
a.plot([62.7, 74], [8.2, 8.2], color=C["water"], lw=2.2); box(74, 5.2, 9, 6, "waste")
a.text(68.5, 8.8, "out", ha="center", va="bottom", fontsize=8, color=C["teal"])
box(72.8, 17, 11, 7, "photodiode,\npower meter")
a.plot([84.1, 87.2], [20.5, 20.5], color=C["navy"], lw=1.2)
box(87.5, 15.5, 11.5, 10, "computer:\nnormalise,\nfit each dip,\nsensorgram")
a.plot([8, 8, 93.2, 93.2], [24.3, 29.2, 29.2, 25.8], color=C["grey"], lw=1, ls="--")
a.text(50, 29.6, "trigger: each sweep point is tagged with its wavelength", ha="center", va="bottom", fontsize=8, color=C["grey"])

# ---- (b) the loopback first: align, set TE, record the couplers' envelope (kit model: 6 dB per coupler, 35 nm 3 dB band)
lb = fig.add_subplot(gs[1, 0])
wl = np.arange(1290.0, 1330.0005, 0.001)             # nm, 1 pm steps
def gc(x): return 10 ** (-6 / 10) * np.exp(-4 * np.log(2) * ((x - 1310.0) / 35.0) ** 2)
loopb = gc(wl) ** 2                                   # in through one coupler, out through the other
FSR = d["FSR_nm"]; res = 1309.2 + FSR * np.arange(-7, 8)
ring = np.ones_like(wl)
for r0 in res: ring *= 1 - 0.99 * (FW * 1e-3 / 2) ** 2 / ((wl - r0) ** 2 + (FW * 1e-3 / 2) ** 2)
lb.plot(wl, 10 * np.log10(loopb * ring), color=C["amber"], lw=0.8, label="sensor ring, as measured")
lb.plot(wl, 10 * np.log10(loopb), color=C["navy"], lw=1.6, label="loopback: the two couplers only")
lb.annotate("", xy=(res[7] + FSR, -45), xytext=(res[7], -45), arrowprops=dict(arrowstyle="<->", color=C["navy"], lw=0.9))
lb.text(res[7] + FSR / 2, -46.5, f"FSR {FSR:.2f} nm", ha="center", va="top", fontsize=8, color=C["navy"])
lb.text(1329.5, -1.2, "−12 dB at the peak: 6 dB per coupler\n(kit model), 35 nm band each", ha="right", va="top", fontsize=8, color=C["navy"])
lb.set(xlabel="wavelength (nm)", ylabel="transmission (dB)", xlim=(1290, 1330), ylim=(-52, 0),
       title="(b) first the loopback: the couplers' envelope")
lb.legend(loc="upper left", fontsize=7.5, frameon=False)

# ---- (c) one sweep at the start and one at the end of the sample, with Lorentzian fits
b = fig.add_subplot(gs[1, 1])
lam = np.arange(-40, 140.5, 1.0)        # pm around the starting resonance, 1 pm laser steps
def lor(x, x0, w, depth, base): return base * (1 - depth * (w / 2) ** 2 / ((x - x0) ** 2 + (w / 2) ** 2))
fits = []
for ti, col, lab in ((2.0, C["grey"], "2 min, buffer"), (19.0, C["amber"], "19 min, sample")):
    x0 = float(np.interp(ti, t, sen))
    y = lor(lam, x0, FW, 0.99, 1.0) + rng.normal(0, 1e-3, lam.size)
    p, _ = curve_fit(lor, lam, y, p0=(lam[np.argmin(y)], 15, 0.9, 1.0)); fits.append(p[0])
    b.plot(lam, y, "o", ms=2.6, color=col, alpha=0.8, label=lab)
    xx = np.linspace(lam[0], lam[-1], 2000); b.plot(xx, lor(xx, *p), color=col, lw=1.1)
    b.vlines(p[0], -0.05, 1.02, color=col, ls=":", lw=1)
b.annotate("", xy=(fits[1], 0.45), xytext=(fits[0], 0.45), arrowprops=dict(arrowstyle="->", color=C["navy"]))
b.text((fits[0] + fits[1]) / 2, 0.49, f"{fits[1] - fits[0]:.0f} pm", ha="center", va="bottom", fontsize=9, color=C["navy"])
b.text(138, 0.45, f"linewidth\n{FW:.0f} pm; fit\nfinds the\ncentre to\n{SIG:.2f} pm", ha="right", va="bottom", fontsize=8, color=C["navy"])
b.set(xlabel="wavelength − starting resonance (pm)", ylabel="ring ÷ loopback", ylim=(-0.05, 1.18), title="(c) then each sweep: normalised, fitted, one number")
b.legend(loc="upper center", fontsize=7.5, ncol=2, frameon=False, handletextpad=0.2, columnspacing=0.8)

# ---- (d) the sensorgram of both rings
c = fig.add_subplot(gs[2, 0])
for c0, c1, lab in ((0, T_IN, "buffer"), (T_IN, T_OUT, "sample"), (T_OUT, T_END, "buffer (rinse)")):
    if lab == "sample": c.axvspan(c0, c1, color=C["water"], alpha=0.15, lw=0)
    c.text((c0 + c1) / 2, 88, lab, ha="center", va="top", fontsize=8.5, color=C["teal"])
c.plot(t, sen, color=C["amber"], lw=1.3, label="sensor (probes)")
c.plot(t, ref, color=C["navy"], lw=1.3, ls="--", label="open reference")
c.set(xlabel="time (min)", ylabel="resonance shift (pm)", xlim=(0, T_END), ylim=(-15, 92), title="(d) the sensorgram: both rings")
c.annotate("bulk step:\n" + r"$4\times10^{-4}$ RIU" + f"\n× {S / 1e3:.0f} nm/RIU", xy=(T_IN + 0.4, 30), xytext=(T_IN + 2.0, 4), fontsize=8, color=C["navy"],
           arrowprops=dict(arrowstyle="->", color=C["navy"], lw=0.8))
c.annotate("temperature drift,\nboth rings", xy=(31, float(np.interp(31, t, ref)) - 0.6), xytext=(21.5, -13), fontsize=8, color=C["navy"],
           arrowprops=dict(arrowstyle="->", color=C["navy"], lw=0.8))
c.legend(loc="upper right", bbox_to_anchor=(1.0, 0.64), fontsize=7.5, frameon=False)

# ---- (e) the difference: the binding curve
e = fig.add_subplot(gs[2, 1])
e.axvspan(T_IN, T_OUT, color=C["water"], alpha=0.15, lw=0)
e.plot(t, diff, color=C["teal"], lw=1.3)
plat = R_EQ * (1 - np.exp(-K_OBS * (T_OUT - T_IN)))
e.axhline(plat, color=C["grey"], ls=":", lw=1)
e.set(xlabel="time (min)", ylabel="sensor − reference (pm)", xlim=(0, T_END), ylim=(-3, 30), title="(e) the difference: the binding curve")
e.annotate("initial slope:\nhow fast the\ntarget binds", xy=(T_IN + 1.5, float(np.interp(T_IN + 1.5, t, diff))), xytext=(0.6, 22.5), fontsize=8, color=C["navy"],
           arrowprops=dict(arrowstyle="->", color=C["navy"], lw=0.8))
e.text(27, plat + 2.2, f"height {plat:.0f} pm\n≈ {plat / sL:.2f} nm of layer:\nhow much has bound", ha="center", va="bottom", fontsize=8, color=C["navy"])
e.annotate("slow decay in buffer:\nhow fast it lets go", xy=(29, float(np.interp(29, t, diff))), xytext=(20.5, 5), fontsize=8, color=C["navy"],
           arrowprops=dict(arrowstyle="->", color=C["navy"], lw=0.8))
for ax in (lb, b, c, e): ax.grid(alpha=0.3)
fig.savefig(os.path.join(H, "img/fig5_measurement.png"), dpi=170, bbox_inches="tight")
print(f"FW {FW:.2f} pm  sigma {SIG:.3f} pm  bulk {S*DN:.1f} pm  plateau {plat:.1f} pm = {plat/sL:.3f} nm  shift(b) {fits[1]-fits[0]:.1f} pm")
