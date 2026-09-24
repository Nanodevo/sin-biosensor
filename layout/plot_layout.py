"""Plot the chip's structures (not the whole 11.5 x 15.5 mm cell) by layer, for the report."""
import os, klayout.db as db, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
H = os.path.dirname(os.path.abspath(__file__))
ly = db.Layout(); ly.read(os.path.join(H, "sin_biosensor_chip.gds"))
top = [c for c in ly.top_cells() if c.name.startswith("Cell0")][0]
style = {(203, 0): ("#d9731f", 1.0, "SiN waveguide"), (204, 0): ("#8a4a12", 1.0, "SiN grating etch"),
         (22, 0): ("#4fa3c7", 0.35, "cladding opening"), (100, 0): ("#1d2b4f", 1.0, "label")}
fig, axes = plt.subplots(1, 2, figsize=(14, 6.0), gridspec_kw={"width_ratios": [2.2, 1]})
for li, (col, al, name) in style.items():
    idx = ly.find_layer(*li)
    if idx is None: continue
    for ax in axes:
        it = top.begin_shapes_rec(idx)
        while not it.at_end():
            poly = it.shape().polygon.transformed(it.trans()).to_dtype(ly.dbu)
            ax.add_patch(Polygon([(p.x, p.y) for p in poly.each_point_hull()], closed=True, fc=col, ec="none", alpha=al))
            it.next()
    axes[0].plot([], [], color=col, lw=6, alpha=al, label=name)
bb = top.dbbox_per_layer(ly.find_layer(203, 0))
axes[0].set_xlim(bb.left - 60, bb.right + 60); axes[0].set_ylim(bb.bottom - 150, bb.top + 40)
axes[0].set_aspect("equal"); axes[0].legend(loc="lower right", fontsize=8); axes[0].set(xlabel="x (µm)", ylabel="y (µm)", title="(a) two rows: O-band 1310 nm (bottom) and C-band 1550 nm (top); each S1-S3, REF_O, REF_C, loopback")
x0 = bb.left + 254 - 60   # first ring
axes[1].set_xlim(bb.left + 70, bb.left + 190); axes[1].set_ylim(bb.bottom - 20, bb.bottom + 110); axes[1].set_aspect("equal")
axes[1].set(xlabel="x (µm)", title="(b) one sensor ring under its opening")
fig.tight_layout(); fig.savefig(os.path.join(H, "../img/fig4_layout.png"), dpi=170)
