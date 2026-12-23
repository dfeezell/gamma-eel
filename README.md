# Edge-emitter simulator (starter code)

Engine for an edge-emitting laser design tool, ported from [GAMMA-VCSEL](https://github.com/dfeezell/GAMMA-VCSEL)
(commit 4796410). There is no user interface yet. The package name `eel_sim` is a placeholder until the tool has a name.

| Module | What it is |
|---|---|
| `materials.py`, `_tables.py` | Refractive-index database with references. Copied, with a few VCSEL remarks reworded |
| `fca.py` | Doping-induced absorption. Copied |
| `gain.py` | Gain curves, threshold current, modulation. Copied without the two VCSEL-only functions; area is stripe width × length; TE/TM check added |
| `structure.py` | Layer stack, groups, graded layers, file format. Copied without the aperture, roughness, tuning and external-cavity fields; thickness defaults to nm |
| `slab.py` | **New.** TE and TM modes of the stack with loss, gain and substrate leakage |
| `fabry_perot.py` | **New.** Mirror loss, threshold gain, efficiency, photon lifetime, mode spacing |

Run the checks: `pip install -e .[test]` then `pytest`.

Read `HANDOFF.md` before building on this.
