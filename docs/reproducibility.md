# Reproducibility record

All runs were repeated from their case lines with the released solver, one thread each (g++, x86-64, flags of the `Makefile`), and compared with the results behind the proposal.

| Group | Runs | Compared | Outcome |
|---|---|---|---|
| `dmr` | 12 | final field, bytes | 12 identical |
| `inlet` | 2 | final field, bytes | 2 identical |
| `sbli` | 16 | final field and 6 intermediate fields, bytes | 22 identical |
| `vortex` | 28 | printed errors against the table of the proposal | all listed values equal |
| one-dimensional tests | | `data/tables/schemes_1d.txt` | identical text |
| figures | 16 of 17 | redrawn from this repository, images at 90 dpi | no visible difference; `sblicost` was extended with the finer grids |

The vortex runs with WENO5-JS and those with ε = h⁴ on 20², 40² and 80² are not in the proposal's table. The seven runs of `sbli_added` were made once, after this comparison, with the same binary.

The solver source was reformatted for this repository and two earlier variants (restart, WENO-Z constant) were merged into it. The comparison above was made with the merged source.
