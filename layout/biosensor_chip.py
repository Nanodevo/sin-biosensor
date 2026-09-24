"""Step 5: SiN ring biosensor test chip on the CORNERSTONE silicon-nitride kit (cspdk.sin300), O-band.

Two rows, one per band (O-band 1310 nm on top of the list, C-band 1550 nm above it on the chip), so the
measurement itself can settle the wavelength question. In each row, left to right, a ring beside a
straight bus between two grating couplers (127 um pitch):
  S1, S2, S3  sensor rings under a cladding opening (layer 22): gap below / at / above the
              predicted critical-coupling gap, so the chip measures the coupling it really has
  REF_O       the same ring and gap, open to the liquid but left without the capture chemistry:
              sees temperature and bulk liquid changes, not binding; subtracting it isolates binding
  REF_C       the same ring and gap under the cladding: temperature only (its thermal coefficient
              differs from an open ring, so it is used for calibration, not direct subtraction)
  LOOP        loopback: grating-coupler reference
Cladding openings: min 20 x 20 um, 20 um apart (MPW #9 guidelines). The cell outline is the guidelines'
11.47 x 15.45 mm user cell (layer 99); structures sit 100 um from its lower-left corner.
Run with the cornerstone-pic venv:  ../../cornerstone-pic/.venv/bin/python biosensor_chip.py
"""
import json, os, sys
import gdsfactory as gf
from cspdk.sin300 import PDK
from cspdk.sin300.tech import LAYER, xs_no, xs_nc

PDK.activate()
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "../data/design.json")))      # written by design.py
R = D["radius_um"]
BANDS = {"O": (xs_no, "grating_coupler_rectangular_no", round(D["gap_critical_um"], 2))}
if D.get("c_band"):
    BANDS["C"] = (xs_nc, "grating_coupler_rectangular_nc", round(D["c_band"]["gap_critical_um"], 2))
CLAD_OPEN = (22, 0)
PITCH, MARGIN, WIN_MARGIN = 127.0, 100.0, 15.0
CELL = (11470.0, 15450.0)


def unit(gap, name, window, xs, gcname):
    c = gf.Component(name)
    from functools import partial
    cr = partial(gf.components.coupler_ring, bend=gf.components.bend_circular, straight=gf.components.straight)
    ring = c << gf.components.ring_single(gap=gap, radius=R, length_x=0.0, length_y=0.0, cross_section=xs(),
                                          bend=gf.components.bend_circular, straight=gf.components.straight, coupler_ring=cr)
    gc = PDK.get_component(gcname)
    span = 2 * PITCH if 2 * R + 60 < 2 * PITCH else 3 * PITCH
    left = c << gc; right = c << gc
    left.rotate(-90); right.rotate(-90)                     # couplers face down, fiber above
    left.move((0, 0)); right.move((span, 0))
    ring.move((span / 2 - ring.ports["o1"].x - (ring.ports["o2"].x - ring.ports["o1"].x) / 2, -2 * R - 260))
    gf.routing.route_single(c, left.ports["o1"], ring.ports["o1"], cross_section=xs())
    gf.routing.route_single(c, right.ports["o1"], ring.ports["o2"], cross_section=xs())
    if window:
        bb = ring.dbbox()
        c.add_polygon([(bb.left - WIN_MARGIN, bb.bottom - WIN_MARGIN), (bb.right + WIN_MARGIN, bb.bottom - WIN_MARGIN),
                       (bb.right + WIN_MARGIN, bb.top + WIN_MARGIN), (bb.left - WIN_MARGIN, bb.top + WIN_MARGIN)], layer=CLAD_OPEN)
    t = c << gf.components.text(f"{name} g{int(round(gap*1000))}", size=12, layer=LAYER.LBL)
    t.move((span / 2 - 40, -2 * R - 330))
    return c, span


def loopback(band, xs, gcname):
    c = gf.Component(f"LOOP_{band}")
    gc = PDK.get_component(gcname)
    a = c << gc; b = c << gc
    a.rotate(-90); b.rotate(-90); b.move((PITCH, 0))
    gf.routing.route_single(c, a.ports["o1"], b.ports["o1"], cross_section=xs())
    return c, PITCH


def chip():
    c = gf.Component()
    y = 0.0
    for band, (xs, gcname, g_c) in BANDS.items():
        gaps = [round(g_c - 0.10, 2), g_c, round(g_c + 0.10, 2)]
        parts = [unit(g, f"{band}_S{i+1}", True, xs, gcname) for i, g in enumerate(gaps)] + \
                [unit(g_c, f"{band}_REF_O", True, xs, gcname), unit(g_c, f"{band}_REF_C", False, xs, gcname), loopback(band, xs, gcname)]
        x = 0.0
        for comp, span in parts:
            r = c << comp; r.move((x, y)); x += span + 2 * PITCH
        y += 700.0
    lbl = c << gf.components.text("EMRE ACAR SIN BIOSENSOR V1 2026", size=20, layer=LAYER.LBL)
    lbl.move((0, -2 * R - 420))
    bb = c.dbbox()
    c2 = gf.Component("Cell0_EmreAcar_SiN_biosensor")
    ref = c2 << c; ref.move((MARGIN - bb.left, MARGIN - bb.bottom))
    c2.add_polygon([(0, 0), (CELL[0], 0), (CELL[0], CELL[1]), (0, CELL[1])], layer=LAYER.FLOORPLAN)
    return c2


if __name__ == "__main__":
    c = chip()
    out = os.path.join(HERE, "sin_biosensor_chip.gds")
    c.write_gds(out); print("wrote", out, "bands", {b: v[2] for b, v in BANDS.items()}, "R", R)
    if "--show" in sys.argv: c.show()
