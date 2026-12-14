# Patellofemoral joint contact area from CT and optical tracking

MATLAB code for my MEng dissertation at Imperial College London (2025–26, awarded 71%, First), supervised by Prof. Richard van Arkel, Dr Maria Moralidou and Jonathan Holt.

The project estimates **patellofemoral joint (PFJ) contact area through the flexion arc** by combining CT-derived bone and cartilage surfaces with optical tracking kinematics. Applications include pre-surgical planning and implant design.

## Overview

1. **Geometry.** Femur, tibia and patella were segmented from CT in Simpleware. Cartilage was approximated by dilating the bone masks.
2. **Kinematics.** Bone poses through flexion were recorded with an NDI Polaris Vega optical tracking system and mapped onto the CT surfaces through digitised landmarks.
3. **Contact algorithm.** A two-stage, surface-to-surface method on triangle meshes:
   - triangles that fully penetrate the opposing surface are counted directly;
   - the remaining triangles are classified by the distance from their centroid to the nearest face of the opposing surface, within a tolerance band.
4. **Verification.** The algorithm was tested on shapes with analytical contact areas (cube, sphere, cylinder, sphere in groove), with mesh-convergence and tolerance-sensitivity studies.
5. **Error study.** A 3D-printed knee analogue, built as a single merged body so that no true relative motion exists, was used to separate digitisation error from camera-motion error.
6. **Application.** The validated pipeline was applied to three cadaveric specimens, with a 300-trial Monte Carlo analysis propagating pose uncertainty across five degrees of freedom.

## Key results

| Result | Value |
|---|---|
| Agreement with analytical contact areas | within 1.3% |
| Digitisation error contribution | 3.4% |
| Camera-motion error contribution (pooled over four conditions) | 10.7% |
| Contact area variation from digitisation noise (Monte Carlo SD) | ±100–200 mm², about 10× smaller than between-specimen variation |
| Lateral-to-medial contact ratio at 0° flexion | 2.48 |
| Contact patch migration with flexion | superior, consistent with in-vivo literature |

**Main limitation.** Cartilage approximated by dilating CT bone masks under-represented the trochlear groove at high flexion. This is the motivation for my proposed PhD research.

<!-- Add 1–2 figures here, e.g. results/figures/sphere_in_groove_contact.png and a contact-area-vs-flexion plot -->

## Repository structure

Laid out like the lab's optical tracking code: one entry point, settings in one file, and everything else in its own function or script.

```
main.m              Single entry point: runs each stage in turn
defaults.m          Paths and run flags (choose which stages run here)
lib/
  contact/          Contact-area algorithm (computeContactArea_STS*, penetration + tolerance method)
  mesh/             STL loading and mesh structs
  transforms/       Rigid-body transforms, shape placement, knee contact from tracking transforms
  visualise/        Plotting helpers
experiments/
  verification/     Analytical shapes: cube, sphere, cylinder, sphere in groove
  convergence/      Mesh convergence and tolerance sweeps
  cylinder/         3D-printed cylinder rig with optical tracking
  tracking_error/   Digitisation and camera-motion error budget
  knee/             Knee contact through the flexion arc
    patellofemoral/   Cadaver PF contact pipeline (per-specimen, binned by flexion, heatmaps, medial/lateral split)
      montecarlo/     Monte Carlo pose-uncertainty analysis
      figures/        Dissertation figures and interactive viewers
      poster/         Poster versions of the main figures
      diagnostics/    One-off checks on flexion and native-motion alignment
model/              STL geometries
data/               Tracking data from the 3D-printed rigs
results/            Figures, tables, animations and saved .mat results
archive/            Earlier exploratory scripts, kept for reference
```

## Branches

Each phase of the project has its own branch:

| Branch | What it holds |
|---|---|
| `main` | The final pipeline: contact algorithm, verification used in the dissertation, and the patellofemoral knee analysis with the Monte Carlo study |
| `simple-shapes` | `main` plus the extra analytical-shape work that led to the algorithm: cube-cube, sphere-sphere and sphere-into-cube checks, the three-pair mesh convergence, and the earliest cube/pyramid prototypes |
| `optical-tracking-error` | `main` plus the full optical tracking and digitisation error study: tolerance sweeps, run-1 exclusion, error budget and rig mesh convergence |

## Getting started

Requirements: MATLAB with the Statistics and Machine Learning Toolbox (`knnsearch`) and the PDE Toolbox (remeshing in the convergence studies).

1. Open `defaults.m` and set the `config.run.*` flags for the stages you want.
2. Run `main.m`.

The verification stage runs with only the files in this repository. The cylinder and tracking-error stages also need the lab's OpticalTracking library in `external/OpticalTracking/`, which is not redistributed here. The patellofemoral scripts in `experiments/knee/patellofemoral/` run on their own (add `lib/` to the path first) and also need that library plus the cadaveric CT surfaces and tracking data, which are not included.

## Contact method in brief

For each triangle on one surface, the nearest face of the opposing surface is found with a k-d tree and the signed distance along that face's normal is computed. Triangles that fully penetrate the opposing surface are counted directly. The remaining triangles are classified by the distance of their centroid from the opposing surface: those within a tolerance `tol` count as in contact. Contact area is the summed area of the counted triangles. The tolerance and mesh density were chosen from the convergence studies in `experiments/convergence/`.

## Author

Dohoo Kim, MEng Mechanical Engineering, Imperial College London.
