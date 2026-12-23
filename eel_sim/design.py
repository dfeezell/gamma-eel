"""The saved design file (.eel.json, format "gamma-eel", version 2).

    cross_sections: [{name, substrate, regions: [{name, width_um, top, stack}]}]     regions from left to right
    sections:       [{name, role, length_um, cross_section}]                          along the laser axis
    facets:         {R1, R2}                    null = plane-wave reflectance of the mode index
    laser:          {eta_i, polarization, mode, alpha_extra_cm}
    active_region:  gain curve settings (gain.report)

A broad-area Fabry-Perot laser is one region in one section, which is all that is solved today. A ridge will have three
regions (etched, ridge, etched) and an SGDBR several sections. Such files are refused, not misread.
"""
from __future__ import annotations

import copy

ROLES = ["gain", "passive", "phase", "modulator", "grating"]
_TOP = ("name", "design_wavelength", "temperature", "notes")


def to_file(d):
    c = dict(d.get("cavity") or {})
    out = {"format": "gamma-eel", "version": 2}
    out.update({k: d[k] for k in _TOP if k in d})
    out["cross_sections"] = [{"name": "Cross-section 1", "substrate": d["substrate"],
                              "regions": [{"name": "Stripe", "width_um": c.get("width_um"), "top": d["top"], "stack": d["stack"]}]}]
    out["sections"] = [{"name": "Gain section", "role": "gain", "length_um": c.get("length_um"), "cross_section": 0}]
    out["facets"] = {"R1": c.get("R1"), "R2": c.get("R2")}
    out["laser"] = {k: c[k] for k in ("eta_i", "polarization", "mode", "alpha_extra_cm") if k in c}
    out["active_region"] = d.get("active_region") or {}
    return out


def from_file(f):
    if not isinstance(f, dict):
        raise ValueError("This is not a laser design file.")
    f = copy.deepcopy(f)
    if f.get("format") == "eel-sim" and "stack" in f:                 # version 1, the starter code's format
        return {k: v for k, v in f.items() if k not in ("format", "version")}
    if f.get("format") != "gamma-eel":
        raise ValueError("This is not a GAMMA-EEL design file.")
    if int(f.get("version", 0)) != 2:
        raise ValueError(f"This file is version {f.get('version')}; this program reads version 2. Update the program to open it.")
    xs, secs = f.get("cross_sections") or [], f.get("sections") or []
    if len(xs) != 1 or len(secs) != 1 or len(xs[0].get("regions") or []) != 1 or secs[0].get("role") != "gain":
        raise ValueError("This design has several lateral regions or sections along the axis. This version solves one stack in one gain section.")
    r, cav = xs[0]["regions"][0], dict(f.get("laser") or {})
    cav.update(f.get("facets") or {}, width_um=r.get("width_um"), length_um=secs[0].get("length_um"))
    out = {k: f[k] for k in _TOP if k in f}
    out.update(top=r["top"], stack=r["stack"], substrate=xs[0]["substrate"], cavity=cav, active_region=f.get("active_region") or {})
    return out
