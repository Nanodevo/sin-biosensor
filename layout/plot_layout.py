"""Plot the chip's structures (not the whole 11.5 x 15.5 mm cell) by layer, for the report."""
import os, klayout.db as db, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
H = os.path.dirname(os.path.abspath(__file__))
ly = db.Layout(); ly.read(os.path.join(H, "sin_biosensor_chip.gds"))
top = [c for c in ly.top_cells() if c.name.startswith("Cell0")][0]
style = {(203, 0): ("#d9731f", 1.0, "SiN waveguide"), (204, 0): ("#8a4a12", 1.0, "SiN grating etch"),
         (22, 0): ("#4fa3c7", 0.35, "cladding opening"), (100, 0): ("#1d2b4f", 1.0, "label")}
# waveguides are 0.95 um wide, below one pixel at this scale: without an edge stroke and with snapping,
# matplotlib collapses some straight (axis-aligned) segments to zero width and they vanish from the picture
EDGE = {li: (dict(ec=c, lw=0.6, snap=False) if li in ((203, 0), (204, 0)) else dict(ec="none", snap=False)) for li, (c, a, n) in style.items()}
fig, axes = plt.subplots(1, 2, figsize=(14, 6.0), gridspec_kw={"width_ratios": [2.2, 1]})
for li, (col, al, name) in style.items():
    idx = ly.find_layer(*li)
    if idx is None: continue
    for ax in axes:
        it = top.begin_shapes_rec(idx)
        while not it.at_end():
            poly = it.shape().polygon.transformed(it.trans()).to_dtype(ly.dbu)
            ax.add_patch(Polygon([(p.x, p.y) for p in poly.each_point_hull()], closed=True, fc=col, alpha=al, **EDGE[li]))
            it.next()
    axes[0].plot([], [], color=col, lw=6, alpha=al, label=name)
bb = top.dbbox_per_layer(ly.find_layer(203, 0))
lb = top.dbbox_per_layer(ly.find_layer(100, 0))   # the chip label sits below the lowest waveguide; keep it inside the axes
y_lo = min(bb.bottom, lb.bottom) - 30
axes[0].set_xlim(bb.left - 60, bb.right + 60); axes[0].set_ylim(y_lo, bb.top + 40)
# legend in the empty band between the two rows, never on a structure
axes[0].set_aspect("equal"); axes[0].legend(loc="center", ncol=4, fontsize=8); axes[0].set(xlabel="x (µm)", ylabel="y (µm)", title="(a) two rows: O-band 1310 nm (bottom) and C-band 1550 nm (top); each S1-S3, REF_O, REF_C, loopback")
x0 = bb.left + 254 - 60   # first ring
axes[1].set_xlim(bb.left + 70, bb.left + 190); axes[1].set_ylim(bb.bottom - 20, bb.bottom + 110); axes[1].set_aspect("equal")
axes[1].set(xlabel="x (µm)", title="(b) one sensor ring under its opening")
fig.tight_layout(); fig.savefig(os.path.join(H, "../img/fig4_layout.png"), dpi=170)
# the two panels as separate images for slides
for k, (xl, yl, name, size) in enumerate([(axes[0].get_xlim(), axes[0].get_ylim(), "layout_overview", (9.5, 4.0)), (axes[1].get_xlim(), axes[1].get_ylim(), "layout_zoom", (4.2, 4.2))]):
    f2, a2 = plt.subplots(figsize=size)
    for li, (col, al, nm) in style.items():
        idx = ly.find_layer(*li)
        if idx is None: continue
        it = top.begin_shapes_rec(idx)
        while not it.at_end():
            poly = it.shape().polygon.transformed(it.trans()).to_dtype(ly.dbu)
            a2.add_patch(Polygon([(p.x, p.y) for p in poly.each_point_hull()], closed=True, fc=col, alpha=al, **EDGE[li])); it.next()
        if k == 0: a2.plot([], [], color=col, lw=6, alpha=al, label=nm)
    a2.set_xlim(xl); a2.set_ylim(yl); a2.set_aspect("equal"); a2.set(xlabel="x (µm)", ylabel="y (µm)")
    if k == 0: a2.legend(loc="center", ncol=4, fontsize=7); a2.set_title("O-band row (bottom) and C-band row (top): S1–S3, REF_O, REF_C, loopback", fontsize=10)
    else: a2.set_title("one sensor ring under its cladding opening", fontsize=10)
    f2.tight_layout(); f2.savefig(os.path.join(H, f"../img/{name}.png"), dpi=170)
