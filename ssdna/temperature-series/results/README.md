# Poly(dA)40/poly(dT)40 temperature analysis in 3 M KCl

The comparison uses 500 frames from 45.01–50.00 ns for each sequence at 15,
20 and 25 °C. Coordinates are reconstructed through PSF covalent bonds before
any molecular geometry is measured. Values below are the mean ± frame-to-frame
standard deviation within each 5 ns window.

## Main structural results

| Sequence | Temperature | Rg, Å | 5′–3′ distance, Å | Shape anisotropy | Adjacent stacks | Unstacked-neighbor fraction | Nonlocal contacts | Outward projection |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| dA40 | 15 °C | 15.65 ± 0.36 | 33.22 ± 6.06 | 0.156 ± 0.026 | 12.50 ± 2.21 | 0.446 ± 0.090 | 32.33 ± 3.55 | −0.304 ± 0.024 |
| dA40 | 20 °C | 25.13 ± 0.80 | 53.57 ± 2.66 | 0.537 ± 0.034 | 11.84 ± 1.83 | 0.509 ± 0.064 | 30.19 ± 1.80 | 0.221 ± 0.039 |
| dA40 | 25 °C | 15.17 ± 0.28 | 18.06 ± 2.42 | 0.118 ± 0.019 | 6.87 ± 1.61 | 0.667 ± 0.076 | 45.02 ± 3.15 | −0.151 ± 0.054 |
| dT40 | 15 °C | 18.32 ± 0.36 | 47.98 ± 3.51 | 0.413 ± 0.046 | 2.46 ± 0.73 | 0.878 ± 0.036 | 40.81 ± 2.08 | 0.005 ± 0.041 |
| dT40 | 20 °C | 17.13 ± 1.23 | 37.44 ± 6.96 | 0.235 ± 0.047 | 0.19 ± 0.41 | 0.990 ± 0.020 | 38.96 ± 4.12 | −0.067 ± 0.028 |
| dT40 | 25 °C | 21.43 ± 0.51 | 57.07 ± 2.19 | 0.623 ± 0.042 | 2.40 ± 0.69 | 0.880 ± 0.035 | 39.77 ± 2.34 | 0.110 ± 0.035 |

## Conclusions

1. **The sequence-dependent local organization persists across temperature.**
   dA40 contains 6.87–12.50 adjacent stacked pairs, compared with only
   0.19–2.46 for dT40. Its unstacked-neighbor fraction is correspondingly lower
   at every temperature. The syn fraction is also consistently larger for dA40
   (0.61–0.65) than for dT40 (0.30–0.33).

2. **Global compaction changes non-monotonically over 15–25 °C.** dA40 is most
   extended and anisotropic at 20 °C, while its 15 and 25 °C windows are more
   compact. dT40 is most compact at 20 °C and most extended at 25 °C. The data
   therefore describe temperature-associated transitions among distinct
   conformational states rather than a single monotonic expansion or collapse.

3. **Local stacking and global size are separate observables.** At 15 °C dA40
   is globally more compact than dT40 while retaining about five times as many
   adjacent stacks. At 25 °C dA40 also remains more stacked even though dT40 is
   substantially more extended. A compact chain is therefore not necessarily
   an unstacked chain.

4. **Base orientation is strongly state dependent for dA40.** Its mean outward
   projection changes from −0.304 at 15 °C to +0.221 at 20 °C and −0.151 at
   25 °C. dT40 shows smaller orientation shifts and remains broadly unstacked.

5. **Compaction at 25 °C produces more dA40 nonlocal contacts.** The mean rises
   to 45.02 contacts, compared with 30.19–32.33 at the lower temperatures.
   dT40 remains near 39–41 contacts across all three windows.

## Figures

![Temperature response of global and local metrics](01_temperature_response.png)

![Distributions in the six matched windows](02_temperature_distributions.png)

![Residue-level stacking, orientation, syn state and flexibility](03_residue_profiles.png)

![Periodic-image validation](04_periodic_image_audit.png)

![Representative structures](05_representative_structures.png)

## Input systems and validation

All simulations use the same minimization, heating and 9.5 ns staged
equilibration schedule followed by 50 ns production with a 2 fs timestep.
The 15 and 25 °C targets are 288.15 and 298.15 K; the 20 °C reference uses
293 K. Poly(dA)40 uses a 72 × 72 × 178 Å³ periodic system. The validated
20 °C dT40 production uses a 180 Å cubic system, while its 15 and 25 °C
trajectories use the 72 × 72 × 178 Å³ system.

Every selected window passes the nonzero periodic-image check. The minimum
distances range from 17.41 to 125.53 Å; no audited frame enters either the
12 Å nonbonded cutoff or the 4.5 Å contact cutoff. Exact input hashes, selected
frames, reconstructed-bond checks and representative-frame indices are stored
in [`validation.json`](validation.json).

## Data files

- [`summary.csv`](summary.csv): condition-level means and standard deviations.
- [`timeseries.csv`](timeseries.csv): all 3,000 analyzed frames.
- [`per_residue_summary.csv`](per_residue_summary.csv): residue-level stacking,
  orientation, syn occupancy and C1′ RMSF.
- [`environment_timeseries.csv`](environment_timeseries.csv): K+, Cl− and water
  contacts with DNA.
- [`periodic_image_summary.csv`](periodic_image_summary.csv) and
  [`periodic_image_timeseries.csv`](periodic_image_timeseries.csv): periodic
  validation data.
- `dA40_*_representative.pdb` and `dT40_*_representative.pdb`: real sampled
  structures nearest each window's mean C1′ internal-distance matrix.

PDF versions of all figures are included for manuscript and SI preparation.

