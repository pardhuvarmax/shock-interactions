# Data formats

## `cases/cases.txt`

One line per run: `name | group | arguments of bin/hoss | run to continue from`. The arguments are explained at the top of `src/hoss.cpp`.

Names are `case_scheme_grid`, with `muscl`, `wenojs`, `wenoz` or `teno` for the scheme. Boundary-layer runs end in the time reached: `sbli_teno_200_t20` continues `sbli_teno_200_t9` from t = 9 to 20. In the vortex group, `corr` means the transverse flux correction and `eps` a WENO-Z constant of h⁴.

## Fields: `data/fields/*.bin.xz`

Little-endian binary:

| Bytes | Type | Contents |
|---|---|---|
| 8 | 2 x int32 | ni, nj |
| 8 (ni+1)(nj+1) | float64 | x of the grid nodes, `[nj+1][ni+1]` |
| 8 (ni+1)(nj+1) | float64 | y of the grid nodes |
| 32 ni nj | float64 | density, u, v, pressure at cell centres, `[nj][ni][4]` |

`fields.load("sbli_teno_200_t20")` in `python/` returns x, y and the values. Files ending in `_s0`, `_s1`, `_s2` are intermediate fields: t = 20, 25, 30 for `sbli_*_100_t35`; t = 25, 30 for `sbli_*_200_t35`; t = 5, 10, 15 for the 280 and 400 grids that have them.

| Case | Length | Density | Velocity | Pressure |
|---|---|---|---|---|
| `dmr` | wall height | 1.4 ahead of the shock | sound speed ahead of the shock | 1 ahead of the shock |
| `inlet` | isolator height H | free stream | free-stream sound speed | p / (ρ a²), so p / p∞ = 1.4 p |
| `sbli` | leading edge to inviscid impingement | free stream | free-stream sound speed | as `inlet` |

The inlet grid has 48 cells between ramp and cowl and 16 above the cowl.

## Logs: `data/logs/`

- `*.txt`: the solver's summary. `it` is the number of steps, `Mcellstage/s` the speed during that run (other jobs were running, so do not use it for cost), `fallbacks` the number of faces that reverted to first order.
- `*.log`: every 200 steps: step, time, time step, density residual, fallbacks so far.

## Tables: `data/tables/`

What the Python scripts print. `make figures` writes them again.
