"""Step 5: SiN ring biosensor test chip on the CORNERSTONE silicon-nitride kit (cspdk.sin300), O-band.

Units, left to right, each a ring beside a straight bus between two grating couplers (127 um pitch):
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
from cspdk.sin300.tech import LAYER, xs_no

PDK.activate()
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "../data/design.json")))      # written by design.py
R, G_C = D["radius_um"], D["gap_critical_um"]
G_C = round(G_C, 2)
GAPS = [round(G_C - 0.10, 2), G_C, round(G_C + 0.10, 2)]
CLAD_OPEN = (22, 0)
PITCH, MARGIN, WIN_MARGIN = 127.0, 100.0, 15.0
CELL = (11470.0, 15450.0)


def unit(gap, name, window):
    c = gf.Component(name)
    from functools import partial
    cr = partial(gf.components.coupler_ring, bend=gf.components.bend_circular, straight=gf.components.straight)
    ring = c << gf.components.ring_single(gap=gap, radius=R, length_x=0.0, length_y=0.0, cross_section=xs_no(),
                                          bend=gf.components.bend_circular, straight=gf.components.straight, coupler_ring=cr)
    gc = PDK.get_component("grating_coupler_rectangular_no")
    span = 2 * PITCH if 2 * R + 60 < 2 * PITCH else 3 * PITCH
    left = c << gc; right = c << gc
    left.rotate(-90); right.rotate(-90)                     # couplers face down, fiber above
    left.move((0, 0)); right.move((span, 0))
    ring.move((span / 2 - ring.ports["o1"].x - (ring.ports["o2"].x - ring.ports["o1"].x) / 2, -2 * R - 260))
    gf.routing.route_single(c, left.ports["o1"], ring.ports["o1"], cross_section=xs_no())
    gf.routing.route_single(c, right.ports["o1"], ring.ports["o2"], cross_section=xs_no())
    if window:
        bb = ring.dbbox()
        c.add_polygon([(bb.left - WIN_MARGIN, bb.bottom - WIN_MARGIN), (bb.right + WIN_MARGIN, bb.bottom - WIN_MARGIN),
                       (bb.right + WIN_MARGIN, bb.top + WIN_MARGIN), (bb.left - WIN_MARGIN, bb.top + WIN_MARGIN)], layer=CLAD_OPEN)
    t = c << gf.components.text(f"{name} g{int(round(gap*1000))}", size=12, layer=LAYER.LBL)
    t.move((span / 2 - 40, -2 * R - 330))
    return c, span


def loopback():
    c = gf.Component("LOOP")
    gc = PDK.get_component("grating_coupler_rectangular_no")
    a = c << gc; b = c << gc
    a.rotate(-90); b.rotate(-90); b.move((PITCH, 0))
    gf.routing.route_single(c, a.ports["o1"], b.ports["o1"], cross_section=xs_no())
    return c, PITCH


def chip():
    c = gf.Component()
    x = 0.0
    parts = [unit(g, f"S{i+1}", True) for i, g in enumerate(GAPS)] + [unit(G_C, "REF_O", True), unit(G_C, "REF_C", False), loopback()]
    for comp, span in parts:
        r = c << comp; r.move((x, 0)); x += span + 2 * PITCH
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
    c.write_gds(out); print("wrote", out, "gaps", GAPS, "R", R)
    if "--show" in sys.argv: c.show()
