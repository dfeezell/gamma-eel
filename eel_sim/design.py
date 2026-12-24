"""The saved design file (.eel.json, format "gamma-eel", version 2; 3 with a ridge; 4 with absorption by the wells' carriers;
5 with heat flow; 6 with a DFB grating; 7 with DBR sections; 8 with sampled gratings; 9 with a modulator; 10 with a circuit).

    cross_sections: [{name, substrate, regions: [{name, width_um, top, stack}], ridge}]     regions from left to right
                    ridge (version 3): etch, wall, insulator and metal settings, see ridge.py; its "heat": heat.py
    sections:       [{name, role, length_um, cross_section}]                          along the laser axis
    facets:         {R1, R2}                    null = plane-wave reflectance of the mode index
    laser:          {eta_i, polarization, mode, lateral_mode, alpha_extra_cm, carrier_loss, grating, dbr, eam, pic}
    active_region:  gain curve settings (gain.report)

A Fabry-Perot laser is one region in one section, and so is a DFB laser, whose grating (grating.py) fills that section. The passive
sections and gratings of a DBR or SGDBR laser are settings next to the gain section (dbr.py). A ridge is that region, etched. Files with
several regions or sections are refused, not misread, and older programs refuse newer versions.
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
    out["laser"] = {k: c[k] for k in ("eta_i", "polarization", "mode", "lateral_mode", "alpha_extra_cm", "carrier_loss", "grating", "dbr", "eam", "pic") if k in c}
    out["active_region"] = d.get("active_region") or {}
    if d.get("ridge"):
        out["version"] = 3
        out["cross_sections"][0]["ridge"] = d["ridge"]
    if (c.get("carrier_loss") or {}).get("on"):
        out["version"] = 4                                            # older programs would leave this loss out
    if ((d.get("ridge") or {}).get("heat") or {}).get("enabled"):
        out["version"] = 5                                            # older programs would drop the mounting without a word
    if (c.get("grating") or {}).get("enabled"):
        out["version"] = 6
    if (c.get("dbr") or {}).get("enabled"):
        out["version"] = 8 if "sampled" in (c["dbr"].get("front"), c["dbr"].get("rear")) else 7
    if (c.get("eam") or {}).get("enabled"):
        out["version"] = 9
    if (c.get("pic") or {}).get("enabled"):
        out["version"] = 10
    return out


def from_file(f):
    if not isinstance(f, dict):
        raise ValueError("This is not a laser design file.")
    f = copy.deepcopy(f)
    if f.get("format") == "eel-sim" and "stack" in f:                 # version 1, the starter code's format
        return {k: v for k, v in f.items() if k not in ("format", "version")}
    if f.get("format") != "gamma-eel":
        raise ValueError("This is not a GAMMA-EEL design file.")
    if int(f.get("version", 0)) not in (2, 3, 4, 5, 6, 7, 8, 9, 10):
        raise ValueError(f"This file is version {f.get('version')}; this program reads versions 2 to 10. Update the program to open it.")
    xs, secs = f.get("cross_sections") or [], f.get("sections") or []
    if len(xs) != 1 or len(secs) != 1 or len(xs[0].get("regions") or []) != 1 or secs[0].get("role") != "gain":
        raise ValueError("This design has several lateral regions or sections along the axis. This version solves one stack in one gain section.")
    r, cav = xs[0]["regions"][0], dict(f.get("laser") or {})
    cav.update(f.get("facets") or {}, width_um=r.get("width_um"), length_um=secs[0].get("length_um"))
    out = {k: f[k] for k in _TOP if k in f}
    out.update(top=r["top"], stack=r["stack"], substrate=xs[0]["substrate"], cavity=cav, active_region=f.get("active_region") or {})
    if xs[0].get("ridge"):
        out["ridge"] = xs[0]["ridge"]
    return out
