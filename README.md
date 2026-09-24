# SiN ring biosensor: from physics to a foundry layout

A label-free refractive-index biosensor on a 300 nm silicon-nitride platform (CORNERSTONE SiN, O-band):
choice of wavelength, sensitivity, detection limit, temperature, ring radius, coupling gap, and a test chip
that passes the foundry's rules. Everything is simulated; nothing has been fabricated or measured.

| Step | Script | Question | Answer |
|---|---|---|---|
| 1 | `sensor_physics.py` | Which wavelength? | 1310 nm: water absorbs 6.9 dB/cm there vs 47 dB/cm at 1550 nm. The ring gets 5x sharper and detects 5x smaller changes (2.5e-6 vs 1.2e-5 RIU), although it is less sensitive (109 vs 146 nm/RIU). |
| 2 | `sensor_physics.py` | How sensitive, how noisy? | 109 nm/RIU bulk, 0.15 nm shift per nm of bound molecular layer, 2.2 pm per kelvin. 0.12 K of drift equals the detection limit. |
| 3 | `bends.py`, `coupling_and_bends.py` | Radius and gap? | Bend radiation is negligible even at the kit's 25 um minimum; R = 40 um for a 3.3 nm free spectral range. Coupling falls as exp(-4.4 per um of gap); critical coupling at 0.50 um. |
| 4 | `design.py` | What does the chip look like in the spectrum? | Loaded Q about 98,000, 13 pm linewidth, notch below -40 dB at the critical gap. |
| 4b | `coupling_1550.py`, `design.py` | And at 1550 nm, where published SiN biosensors run? | Same ring: critical gap 0.38 um (the lossy ring needs 5.5 % coupling per pass), loaded Q about 18,000, 87 pm linewidth, FSR 4.8 nm; bend loss at R 40 still only 0.008 dB/cm. |
| 5 | `layout/biosensor_chip.py`, `layout/drc_sin.py` | Layout that a foundry accepts? | Two rows, O-band and C-band, so the measurement can settle the wavelength question. Each row: three sensor rings (gaps 0.40/0.50/0.60 um at 1310; 0.28/0.38/0.48 um at 1550), an open reference without capture chemistry, a clad reference, a loopback; 20 x 20 um cladding-opening rule respected; rule check clean. |

## The five sentences to know by heart

1. **Water decides the wavelength.** At 1550 nm the water absorbs so much that the resonance is broad; at 1310 nm it is five times sharper, and a sharp resonance is what lets you see small shifts.
2. **Sensitivity and sharpness trade off.** Putting more light into the water makes the ring more sensitive but also more lossy; the product that matters is linewidth divided by sensitivity.
3. **Once water is tamed, the process decides.** At 1310 nm the waveguide's own loss (sidewall roughness) is as large as the water's, so the detection limit becomes a process number.
4. **Temperature is the enemy.** A tenth of a kelvin moves the resonance as much as the smallest signal, so the chip carries reference rings: one open but without capture chemistry (cancels temperature and the bulk liquid), one clad.
5. **The chip measures its own uncertainty.** The gap is the least certain number, so three gaps around the prediction show where critical coupling really lies; and both bands are on the chip, so the wavelength question is answered by measurement, not by my model.

## Methods and assumptions
- Modes: femwell (finite elements), TE, strip 300 nm thick on thermal oxide, water above (cladding opened).
- Water: Segelstein 1981 (refractiveindex.info); SiN: Cauchy fit (approx.); SiO2: Malitson 1965.
- Loss: water absorption through dn_eff/dn_water (first-order perturbation) + 1 dB/cm assumed waveguide loss.
- Detection limit: Lorentzian fitting, sigma = FWHM / (4.7 SNR^0.25) (White & Fan 2008), SNR 60 dB, 3 sigma.
- Thermo-optic coefficients: water -1e-4/K, SiN 2.45e-5/K, SiO2 0.95e-5/K (typical literature values).
- Bend loss: conformal transformation with an absorbing frame; mode chosen by power in the core.
- Coupling: supermode splitting of two strips in water, fitted exponential, integrated over the ring's curvature.
- Why not 850 nm, where water absorbs least: the kit's grating couplers exist only for the O- and C-band, the sensitivity is three times lower there (35 nm/RIU), so the detection limit improves only 1.7x, and at 850 nm the process loss dominates completely.
- The 2.2 pm/K thermal drift at 1310 nm is small because water's negative thermo-optic coefficient nearly cancels the nitride's positive one (-1.7e-5 vs +1.5e-5 in n_eff per K); it is therefore sensitive to the assumed coefficients. A clad ring drifts about five times more. That is one more reason for reference rings on the chip.
- Not modelled: surface chemistry, microfluidics, the loss where the bus crosses the opening edge, fabrication tolerances.

Environments: physics with the cpo-pic venv (femwell); layout with the cornerstone-pic venv (cspdk 1.4.2).
