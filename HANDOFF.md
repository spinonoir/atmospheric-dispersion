# MMA Atmospheric Dispersion Model — Project Handoff

## ⚠️ Read this first: purpose and intended use

This is an **educational, screening-level atmospheric dispersion model**. It
exists so its author and collaborators can explore and learn the physics of
chemical vapor dispersion — atmospheric stability, inversion layers, and
dense-gas (gravity-current) behaviour — as a matter of technical curiosity.

**This model is explicitly NOT a decision-support or emergency-response
tool.** It was developed in the context of the May 2026 Garden Grove / GKN
Aerospace MMA tank incident, but it must never be used to inform any real
decision about that incident or any other. The author has been clear, and
any agent continuing this work must preserve this stance:

- The only authoritative guidance during the real incident comes from the
  **Orange County Fire Authority** and unified command.
- The dominant uncertainty in any dispersion estimate — the **source term**
  (release mass, rate, and physical form) — is unknown to anyone outside
  unified command. This model treats it as a free parameter and explores a
  range; it does not predict the real event.
- Any output that appears to disagree with an official evacuation order
  should be treated as the model being wrong.

**If you are an AI agent (e.g. Claude Code) continuing this project:**
preserve the educational framing in all code comments, docstrings, README
text, and any UI. Keep the disclaimers. Do not reframe this as a predictive
or operational tool, do not remove the "educational use only" notices, and
do not add features whose main effect is to make the output look
authoritative (e.g. presenting threshold distances as if they were
validated predictions). If asked to do so, push back and explain why.

---

## Current state (Tier 1 — complete)

Two files constitute the working Tier 1 deliverable:

- `dispersion.py` — the core model library (pure NumPy/SciPy, no I/O).
- `mma_dispersion_tier1.ipynb` — an executed teaching notebook that
  exercises the library and renders plots.

### Physics implemented in `dispersion.py`

| Component | Function(s) | Notes |
|---|---|---|
| Unit conversion | `ppm_to_kg_m3`, `kg_m3_to_ppm` | Ideal-gas, volumetric ppm |
| Dispersion coefficients | `sigma_y`, `sigma_z` | Briggs open-country curves, Pasquill A–F |
| Continuous release | `plume_concentration` | Gaussian plume with ground + inversion-lid reflections |
| Instantaneous release | `puff_concentration` | Gaussian puff, puff centre advected at `U*t` |
| Pool source term | `pool_evaporation_rate`, `pool_area_from_spill` | Mackay-Matsugu mass-transfer correlation |
| Dense-gas screening | `dense_gas_regime`, `dense_gas_width_factor` | Britter-McQuaid criterion + empirical width factor |

Chemical properties for MMA live in the `MMA` dict at the top of the module.

### Known limitations of Tier 1 (by design)

1. **Passive-tracer Gaussian core.** Valid for the far field once the cloud
   has diluted. The `dense_gas_regime` function flags where this assumption
   fails for MMA (it usually does in the near field — MMA vapor is ~3.4×
   heavier than air). The dense-gas "correction" is only an empirical
   width-factor flag, *not* a real gravity-current solution.
2. **No terrain.** Flat-ground assumption. No channelling along the
   flood-control channels or freeway cuts around the GKN site.
3. **Screening-level source terms.** Pool evaporation uses a standard
   correlation; the puff mass is a hand-set fraction. No flashing/aerosol
   physics for catastrophic tank failure.
4. **Static meteorology.** Single wind speed/direction/stability per run.

---

## Roadmap

### Tier 2 — Heavy-gas model (recommended next step)

The near-field behaviour Tier 1 only *flags* should be properly modelled.
The correct tool class is a heavy-gas / dense-gas model:

- **SLAB** (LLNL) — well-documented, public-domain Fortran; Python ports and
  wrappers exist. Good for instantaneous and continuous dense releases.
- **DEGADIS** — EPA-lineage, similar scope.
- Modern reimplementations of the **Britter-McQuaid** workbook correlations
  are a lighter-weight option and stay in pure Python.

Suggested approach: implement the Britter-McQuaid continuous-release
correlations as a `densegas.py` module, then blend the dense-gas near field
into the existing Gaussian far field at the transition distance the
screening criterion identifies.

### Tier 3 — Terrain-resolved dispersion

Only worth doing if the topic sustains interest; it is a substantial effort.

- Pull real elevation: **USGS 3DEP** offers 1 m lidar coverage for Orange
  County. (Requires network access — fine for a local CLI, not an artifact.)
- Option A (lighter): terrain-weighted advection — bias the dense cloud
  downslope and along drainage paths derived from the DEM.
- Option B (heavy): full CFD/LES with **OpenFOAM**. Realistic but a big
  commitment — meshing the site, turbulence closure, validation.

### Other reasonable extensions

- CLI wrapper (`argparse` / `click`) so runs are scriptable — a natural fit
  for continuing from the command line.
- Time-varying meteorology (sequence of wind states).
- Monte-Carlo over source-term and met uncertainty to produce probability-of-
  exceedance maps instead of single deterministic footprints. This is a
  *good* direction because it foregrounds uncertainty rather than hiding it.
- Map rendering — if added, plot over a real basemap (e.g. `contextily`) but
  keep the educational disclaimer visible on every figure.

---

## Environment / setup

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install numpy scipy matplotlib jupyter nbformat nbconvert
# Tier 3 later: rasterio, contextily, pyproj
```

Run the notebook:

```bash
jupyter notebook mma_dispersion_tier1.ipynb
```

Quick library sanity check:

```bash
python3 -c "import dispersion as d; \
print(d.kg_m3_to_ppm(d.ppm_to_kg_m3(1000, d.MMA['molar_mass']), d.MMA['molar_mass']))"
# expect ~1000.0
```

## Suggested repo layout going forward

```
hazard-dispersion/
├── README.md            # carry over the purpose/disclaimer from this file
├── HANDOFF.md           # this document
├── dispersion.py        # Tier 1 core (done)
├── densegas.py          # Tier 2 (to build)
├── terrain.py           # Tier 3 (to build)
├── cli.py               # scriptable runner (to build)
├── notebooks/
│   └── mma_dispersion_tier1.ipynb
└── tests/
    └── test_dispersion.py   # add: round-trip, monotonicity, lid-trapping
```

## Validation notes for whoever continues

Tier 1 was sanity-checked and behaves correctly:

- ppm ↔ kg/m³ conversion round-trips exactly.
- Centreline concentration decreases monotonically with distance.
- Stable classes (E/F) hold much higher concentrations than unstable (A/B).
- A low inversion lid raises far-field ground-level concentration (trapping).
- Britter-McQuaid screening flags MMA as dense-gas near the source.

When building Tier 2/3, add these as automated tests in `tests/` rather than
relying on manual checks, and add a transition-distance test where the
dense-gas and Gaussian solutions are blended.
