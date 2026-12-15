# Temperature-series analysis

`analyze_temperature_series.py` performs a matched analysis of poly(dA)40 and
poly(dT)40 at 15, 20 and 25 °C in nominal 3 M KCl. Every condition uses 500
frames from 45.01–50.00 ns at 10 ps intervals. DNA coordinates are reconstructed
through PSF covalent bonds before measuring molecular geometry.

The script reports global size and shape, adjacent-base stacking, nonlocal
contacts, χ/syn state, outward-base orientation, residue profiles, local ion and
hydration counts, representative structures and nonzero periodic-image
distances. It reuses the metric definitions in
`ssdna/comparison/scripts/analyze_equal_window.py` so the temperature results
remain directly comparable with the 20 °C sequence analysis.

Example:

```bash
python3 analyze_temperature_series.py \
  --workspace /path/to/source-workspace \
  --manifest source_manifest.json \
  --output ../results
```

Copy `source_manifest.example.json` to `source_manifest.json` and replace its
PSF/DCD paths with the local raw-trajectory locations. Relative paths are
resolved from `--workspace`; absolute paths may be used without it.

Raw DCD trajectories are intentionally omitted from Git.


