# Carbon balance bounds for flare combustion and species destruction

Habib Hamam · v1.0.0 · MIT

Exact elemental balances, sharp component bounds, an enumeration over 526,680 carbon allocations and an interactive calculator. All outlet examples are constructed. No field data are inferred.

[Open the calculator](https://hamamh66.github.io/flare-carbon-bounds/) or download index.html and open it in a browser. All calculations run locally.

Run python3 verify.py with assertions enabled or run all cells in [Hamam_Flare_Bounds.ipynb](Hamam_Flare_Bounds.ipynb) in Python 3.9 or later. Compare with results.txt. No external packages or downloads are needed for the checks.

## Inputs and scope

[Review under discussion](https://doi.org/10.1016/j.pecs.2025.101235). Choose the methane preset to recover 97.5% to 100% destruction at 98% CE. The loss fraction excludes all inlet species and carbon dioxide. The results are flux bounds. Grid counts carry no probabilistic meaning. Plume proxy comparison from [Shaw et al.](https://doi.org/10.5194/acp-23-1491-2023), Eq. 3.

The license applies to the original software. Source publications are excluded.
