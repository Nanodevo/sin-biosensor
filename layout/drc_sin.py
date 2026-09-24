"""Rule check against CORNERSTONE Silicon Nitride MPW #9 design guidelines (the rules this chip touches).
  SiN (203/0): width >= 0.35 um (0.25 um allowed only for features <= 20 um long: reported, not failed);
               space >= 0.25 um
  Cladding opening (22/0): width >= 20 um, space >= 20 um
  Everything inside the user cell (99/0); no routing-error markers (1000/0).
Grating couplers are the kit's own cells (layer 204) and are not re-checked here.
"""
import os, klayout.db as db
H = os.path.dirname(os.path.abspath(__file__))
ly = db.Layout(); ly.read(os.path.join(H, "sin_biosensor_chip.gds"))
top = [c for c in ly.top_cells() if c.name.startswith("Cell0")][0]
um = lambda v: int(round(v / ly.dbu))
def R(l, d=0):
    i = ly.find_layer(l, d); return db.Region(top.begin_shapes_rec(i)).merged() if i is not None else db.Region()
sin, win, cell, err = R(203), R(22), R(99), R(1000)
res = {
 "SiN width < 0.35 um": sin.width_check(um(0.35)).count(),
 "SiN space < 0.25 um": sin.space_check(um(0.25)).count(),
 "opening width < 20 um": win.width_check(um(20)).count(),
 "opening space < 20 um": win.space_check(um(20)).count(),
 "outside the user cell": (sin + win - cell).count(),
 "routing-error markers": err.count(),
}
for k, v in res.items(): print(f"{k:24s} {v}")
print("CLEAN" if not any(res.values()) else "VIOLATIONS")
