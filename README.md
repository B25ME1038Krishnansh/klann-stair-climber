# Klann Linkage Stair Climber

Kinematics & Dynamics of Machines (KDM) project: kinematic synthesis, clash analysis, parametric 3D-printable CAD generation, and browser-based visualization for a Klann-linkage stair-climbing leg.

The originally specified linkage ratios are non-Grashof and lock during crank rotation. This project re-synthesizes the linkage so the crank completes a full 360° revolution while lifting over and traversing a **35 mm riser × 60 mm tread** staircase tilted 20° nose-up toward the direction of travel.

![Foot locus and mechanism pose at 45°](results/klann_locus.png)

## Key results

Verified with `src/klann_stair_climber.py` (`N = 3600` crank samples per revolution, 0.1° step; crank length `L_CRANK = 22 mm`):

| Metric | Original spec | Corrected design |
|---|---:|---:|
| Grashof crank-rocker check (loop 1) | Non-Grashof (`s+l = 3.150 > p+q = 2.723`) | **Grashof crank-rocker** (`s+l = 2.993 ≤ p+q = 3.180`) |
| Locked crank positions | 1061 / 3600 (**106.1°** locked) | **0 / 3600** (full rotation) |
| Loop 1 lock intervals | Loop 1: 142.5°–214.4°; Loop 2: 108.4°–142.4° | None |
| Transmission angle, loop 1 (`μ₁` at B) | — | **32.1° – 140.1°** (limit 30°–150°) |
| Transmission angle, loop 2 (`μ₂` at C) | — | **32.1° – 144.2°** |
| Stride `dX` (chassis frame) | — | **99.26 mm** (`4.512 × L_crank`) |
| Step height `dY` (chassis frame) | — | **65.48 mm** (`2.976 × L_crank`, required > 39.6 mm) |
| Foot lift normal to stance (tilt removed) | — | **49.41 mm** vs. 35 mm riser (**+14.41 mm margin**) |
| Flat stance stroke (within 2.2 mm band) | — | **64.87 mm** vs. 60 mm tread (**84.3°** of crank) |
| Stance incline | — | **20.7°** nose-up toward travel (target 20°) |
| Foot-locus self-intersections | — | **0** |
| Branch continuity | — | Continuous, no branch switching |

**Driving direction:** turn the crank **clockwise viewed from +Z** to climb toward **−X**. Reversing the motor makes the mechanism a stair descender.

### Corrected linkage dimensions

All lengths below are for the untilted synthesis frame. Fixed pivots `O2` and `O3` are rotated by −20° about `O1` to apply the stair-climbing stance angle.

| Parameter | Meaning | Ratio (× crank) | Length / angle (mm or deg) | Original spec |
|---|---|---:|---:|---:|
| `L1` | Crank `O1–A` | 1.00 | 22.00 mm | 1.00 |
| `L2` | Coupler proximal segment `A–B` | 1.83 | 40.26 mm | 2.15 |
| `L3` | Coupler distal segment `B–W` | 1.80 | 39.60 mm | 1.80 |
| `L4` | Lower rocker `O2–B` | 1.35 | 29.70 mm | 1.30 |
| `L5` | Upper rocker `O3–C` | 1.75 | 38.50 mm | 1.75 |
| `L6` | Upper leg `C–W` | 2.20 | 48.40 mm | 2.20 |
| `L7` | Leg / foot segment `W–F` | 3.60 | 79.20 mm | 3.60 |
| `beta` | Interior angle `A–B–W` | — | 167.0° | 165.0° |
| `knee` | Interior angle `C–W–F` | — | 144.5° | unspecified |
| `O2` | Lower-rocker pivot, untilted | — | (−1.87, −0.69) × 22 mm | (−1.35, −0.45) × 22 mm |
| `O3` | Upper-rocker pivot, untilted | — | (−0.85, 1.45) × 22 mm | unchanged |

Joint labels: `O1` crank pivot (origin), `O2` lower-rocker pivot, `O3` upper-rocker pivot, `A` crank pin, `B` lower-rocker pin, `W` wrist/knee pin, `C` upper-rocker pin, `F` foot tip (centre of the R6 toe radius).

## Repository structure

```text
.
├── README.md                         # Project overview, results, and usage
├── requirements.txt                  # Minimal Python dependencies
├── .gitignore                        # Ignores fresh klann_out/ runs, caches, venvs
├── .gitattributes                    # LF normalization and binary CAD rules
├── src/
│   └── klann_stair_climber.py        # Kinematics, clash/layer solver, STL & plot generator
├── cad/
│   └── stl/                          # Pre-generated printable meshes (verified outputs)
│       ├── klann_stair_climber_assembled.stl   # One leg at θ = 45°, Z-layered
│       ├── klann_stair_climber_print_plate.stl # All parts laid flat for 220 × 220 mm bed
│       └── parts/                    # Individual parts in print orientation
│           ├── frame.stl             # 8 mm thick
│           ├── crank.stl             # 6 mm thick
│           ├── lower_rocker.stl      # 6 mm thick
│           ├── upper_rocker.stl      # 6 mm thick
│           ├── coupler.stl           # 6 mm thick, ternary (A, B, W)
│           ├── leg.stl               # 6 mm thick, curved shin + R6 toe (C and W holes)
│           └── spacer_C.stl          # Spacer at joint C between layers 1 and 3
├── results/
│   ├── foot_locus.csv                # theta_deg, x_mm, y_mm over 3600 samples
│   └── klann_locus.png               # Locus plot with mechanism pose and stair reference
└── tools/
    ├── kinematic_verifier.html       # Interactive animation + mobility/clash/layer dashboard
    └── exploration/                  # Earlier design-search tools (historical, CPU-heavy)
        ├── optimizer.html            # Evolution-strategy synthesis search (formerly verify.html)
        └── initial_search.html       # Initial branch/minimal-repair/random search (formerly klann_check1.html)
```

## Quickstart (Python generator)

Tested on Python 3.12. Dependencies are `numpy`, `shapely`, `trimesh`, `mapbox-earcut` (triangulation engine for extrusions), and `matplotlib` (plot export).

```bash
python -m venv .venv
```

Activate the environment:

- **Windows PowerShell:** `.venv\Scripts\Activate.ps1`
- **Windows Git Bash:** `source .venv/Scripts/activate`
- **macOS / Linux:** `source .venv/bin/activate`

Install and run:

```bash
pip install -r requirements.txt
python src/klann_stair_climber.py
```

By default, outputs are written to `klann_out/`, which is listed in `.gitignore` so fresh runs do not modify tracked deliverables. You can choose another folder or sampling density:

```bash
python src/klann_stair_climber.py --out build/experiment --n 3600
```

A fresh run into `klann_out/` produces:

| Generated path in `klann_out/` | Tracked pre-generated counterpart |
|---|---|
| `klann_stair_climber_assembled.stl` | `cad/stl/klann_stair_climber_assembled.stl` |
| `klann_stair_climber_print_plate.stl` | `cad/stl/klann_stair_climber_print_plate.stl` |
| `parts/*.stl` | `cad/stl/parts/*.stl` |
| `foot_locus.csv` | `results/foot_locus.csv` |
| `klann_locus.png` | `results/klann_locus.png` |

All 9 STLs, the CSV, and the PNG currently stored under `cad/stl/` and `results/` were regenerated from `src/klann_stair_climber.py` with `requirements.txt` and matched **byte-for-byte**.

## Manufacturing and assembly notes

- **Printer bed assumed:** 220 × 220 mm. The single print plate has a bounding box of X: 6.0–206.9 mm and Y: 6.0–101.5 mm (occupied span: 200.9 × 95.5 mm), so all parts fit in one batch.
- **Fasteners / pins:** 4.2 mm through-holes (M4 with clearance). Moving links are 6 mm thick and 12 mm wide; the frame is 8 mm thick.
- **Z-layer stack (assembled model):**

  | Layer | Z range (mm) | Parts |
  |---|---|---|
  | 0 | 0.0 – 8.0 | `frame` |
  | 1 | 8.5 – 14.5 | `crank`, `lower_rocker`, `upper_rocker` |
  | 2 | 15.0 – 21.0 | `coupler` |
  | 3 | 21.5 – 27.5 | `leg` |

  Layers are separated by 0.5 mm washer gaps. A 6 mm `spacer_C` bridges joint C between layers 1 and 3.
- **Flush pin ends (checked by the script):**
  - Pin `O1`: coupler in layer 2 sweeps over it, so end pin `O1` flush with the top of layer 1 (`Z = 14.5 mm`).
  - Pins `A` and `B`: lower ends pass over the frame plate and must end flush at `Z = 8.5 mm`.
  - Avoid lengthening pins into neighbouring sweep zones where the script reports interference.
- The assembled STL and print-plate STL are concatenations of individual closed solids. For 3D printing, use `parts/*.stl` or `klann_stair_climber_print_plate.stl` rather than `klann_stair_climber_assembled.stl`.

## Browser tools

Open any HTML file directly in a modern browser—there is no build step or external JavaScript dependency.

- **`tools/kinematic_verifier.html` (recommended for demos/reports):** matches the final `DESIGN` parameters in `src/klann_stair_climber.py`. Includes an animated mechanism view, crank-angle slider, original-vs-corrected Grashof comparison, stride/lift metrics, design table, clash gaps, and Z-layer stack.
- **`tools/exploration/optimizer.html`:** evolutionary-strategy parameter search used during exploration. It includes historical reference parameter sets (`KLV`, `SEEDR`, `FULL12`) and evaluates several candidates; those candidates are separate from the final `DESIGN` set used in the generator.
- **`tools/exploration/initial_search.html`:** early synthesis search over linkage branches, minimal `L4` repair, and 120,000 random candidates (joint labels `A, B, C, D, F` and bend angle `phi` belong to this early formulation). Because it samples 120,000 candidates synchronously on page load, it can freeze the browser tab for several seconds.

## Third-party reference assets

An external Klann-linkage FBX/SolidWorks model and wood texture were used locally during early exploration for reference and comparison only. They are **intentionally excluded from this repository** because their redistribution licences and texture rights could not be verified. If placed in `cad/reference_model/` for local use, that folder is ignored by `.gitignore`.

Everything published here—the kinematic synthesis, Python generator, generated STL models, numerical results, and browser tools—is part of this project.

## Copyright

Copyright © 2026 Krishnansh Pangare. All rights reserved.
