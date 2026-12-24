"""JSON-in / JSON-out entry points used by the browser interface (via Pyodide). Pattern from GAMMA-VCSEL.

Every function takes and returns plain JSON strings, so the JavaScript side never touches Python objects.
"""
from __future__ import annotations

import json
import math

import numpy as np

from . import dbr, design, eam, export, fabry_perot, farfield, fca, gain, grating, heat, materials, pic, ridge
from .structure import Structure


def _clean(o):
    """Make numpy / complex values JSON serializable (NaN/inf -> None)."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, complex) or isinstance(o, np.complexfloating):
        return [_clean(o.real), _clean(o.imag)]
    return o


def _structure(design_json):
    d = json.loads(design_json) if isinstance(design_json, str) else design_json
    s = Structure.from_dict(d)
    materials.set_temperature(s.temperature)
    return s


def check_design(s, lam=None):
    """Input checks. Returns a list of warnings; raises ValueError for inputs that have no physical meaning.
    Errors: negative thickness or repeat count, a material model that is undefined at the wavelength.
    Warnings: a composition outside the material's fitted range, a wavelength outside the model's range."""
    if not (np.isfinite(s.design_wavelength) and s.design_wavelength > 0):
        raise ValueError(f"The design wavelength must be a positive number of nm (got {s.design_wavelength:g}).")
    if not s.temperature > -273.15:
        raise ValueError(f"The temperature must be above absolute zero, -273.15 °C (got {s.temperature:g} °C).")
    lam = float(lam or s.design_wavelength)
    warns, seen = [], set()
    if not 100 <= s.design_wavelength <= 20000:
        warns.append(f"The design wavelength {s.design_wavelength:g} nm is outside 100-20000 nm, beyond every material model.")

    def layer_check(L, where):
        if (L.thickness or 0) < 0:
            raise ValueError(f"{where} '{L.name}' has a negative thickness ({L.thickness:g} {L.thickness_unit}).")
        if L.index_mode == "fixed":
            return
        m = materials.MATERIALS.get(L.material)
        if m is None:
            raise ValueError(f"{where} '{L.name}': unknown material '{L.material}'.")
        key = (L.material, float(L.x or 0), float(L.y or 0))
        if key in seen:
            return
        seen.add(key)
        n = complex(np.atleast_1d(materials.index(L.material, lam, L.x, L.y))[0])
        if not np.isfinite(n.real):
            raise ValueError(f"{where} '{L.name}': the {m['label']} model is undefined at {lam:g} nm "
                             f"(the wavelength is at or above its band gap). Use a model that covers absorption.")
        for v, lab, rng in ((L.x, m.get("x_label"), m.get("x_range")), (L.y, m.get("y_label"), m.get("y_range"))):
            if lab and rng and not (rng[0] - 1e-9 <= float(v or 0) <= rng[1] + 1e-9):
                warns.append(f"{L.name}: {lab.split()[0]} = {float(v or 0):g} is outside the {m['label']} model's range "
                             f"({rng[0]:g}-{rng[1]:g}); the index is extrapolated.")
        vr = m.get("valid_nm")
        if vr and not (vr[0] <= lam <= vr[1]):
            warns.append(f"{L.name}: {lam:g} nm is outside the {m['label']} model's range ({vr[0]:g}-{vr[1]:g} nm); "
                         f"the index is extrapolated.")

    def walk(items):
        for it in items:
            if getattr(it, "kind", "layer") == "group":
                if int(it.repeats) < 0:
                    raise ValueError(f"Group '{it.name}' has a negative repeat count.")
                walk(it.children)
            elif it.is_graded:                      # check both ends of a composition grade (the sub-layers)
                for (Ls, _) in it.sublayers(s.design_wavelength):
                    layer_check(Ls, "Layer")
            else:
                layer_check(it, "Layer")
    layer_check(s.top, "Exit medium")
    layer_check(s.substrate, "Substrate")
    walk(s.stack)
    return warns


def ok(payload):
    return json.dumps({"ok": True, **_clean(payload)})


def fail(e):
    return json.dumps({"ok": False, "error": f"{type(e).__name__}: {e}"})


# ---------------------------------------------------------------------------
def gain_catalog():
    return ok({"curves": gain.catalog()})


def fit_gain_points(points_json):
    """{"x": [...], "g": [...]} -> three- and two-parameter logarithmic fits (gain.fit_points)."""
    try:
        o = json.loads(points_json)
        return ok(gain.fit_points(o["x"], o["g"], three=bool(o.get("three", True))))
    except Exception as e:
        return fail(e)


def material_catalog():
    try:
        return ok({"materials": materials.catalog()})
    except Exception as e:  # pragma: no cover
        return fail(e)


def layer_table(design_json, wavelength=None):
    """Expanded layer list with thickness, index and optical thickness at `wavelength`."""
    try:
        s = _structure(design_json)
        return ok({"layers": export.layer_rows(s, wavelength)})
    except Exception as e:
        return fail(e)


def index_profile(design_json, wavelength=None):
    try:
        s = _structure(design_json)
        return ok(export.index_profile(s, wavelength))
    except Exception as e:
        return fail(e)


def load_file(text):
    """A saved design (any version) -> the one-stack design the interface edits."""
    try:
        return ok({"design": design.from_file(json.loads(text))})
    except Exception as e:
        return fail(e)


def save_file(design_json):
    try:
        return ok({"text": json.dumps(design.to_file(json.loads(design_json)), indent=1, ensure_ascii=False)})
    except Exception as e:
        return fail(e)


def run_analysis(design_json):
    """Field, results and warnings of the chosen mode."""
    try:
        s = _structure(design_json)
        warns = check_design(s)
        r = fabry_perot.analyze(s)
        m = r.pop("mode")
        r["warnings"] = warns + r["warnings"]
        r["n_eff_imag"], r["n_eff"] = r["n_eff"].imag, r["n_eff"].real
        return ok({"results": r, "field": {"z": m.z, "I": np.abs(m.u) ** 2, "n": m.n.real},
                   "far_field": farfield.vertical(m, s.design_wavelength)})
    except Exception as e:
        return fail(e)


def ridge_outline(design_json):
    """The ridge cross-section as polygons, for the drawing."""
    try:
        s = _structure(design_json)
        g = ridge.Ridge(s)
        return ok({"outline": g.outline(), "settings": {k: v for k, v in g.r.items() if k != "enabled"}})
    except Exception as e:
        return fail(e)


def run_ridge(design_json):
    """Every lateral mode of the ridge, with its threshold and |E|^2 on a grid."""
    try:
        s = _structure(design_json)
        warns = check_design(s)
        out = [{"results": {**r, "warnings": warns + r["warnings"]}, "field": {"x": f["x"], "z": f["z"], "I": np.round(f["I"], 5)}}
               for r, f, _ in ridge.analyze(s, every=True)]
        return ok({"modes": out})
    except Exception as e:
        return fail(e)


def run_heat(design_json, laser_json="null"):
    """Thermal resistance, temperature maps and output power with self-heating; laser: see heat.analyze."""
    try:
        r = heat.analyze(_structure(design_json), json.loads(laser_json or "null"))
        for v in r["maps"].values():
            v["T"] = np.round(v["T"], 4)
        return ok({"heat": r})
    except Exception as e:
        return fail(e)


def grating_layers(design_json):
    try:
        return ok(grating.layers(_structure(design_json)))
    except Exception as e:
        return fail(e)


def run_dfb(design_json, base_json="null", phases=0):
    """The DFB laser made from the design; base_json: the finished 2D result to use instead of the stack alone; see grating.analyze."""
    try:
        return ok({"dfb": grating.analyze(_structure(design_json), json.loads(base_json or "null"), int(phases))})
    except Exception as e:
        return fail(e)


def dbr_layers(design_json):
    """Layers of the passive sections that can hold the grating."""
    try:
        return ok(dbr.layers(_structure(design_json)))
    except Exception as e:
        return fail(e)


def run_dbr(design_json, base_json="null", grid=0):
    """The DBR laser with this design as its gain section; arguments as in run_dfb, grid: see dbr.analyze."""
    try:
        return ok({"dbr": dbr.analyze(_structure(design_json), json.loads(base_json or "null"), int(grid))})
    except Exception as e:
        return fail(e)


def run_eam(design_json, base_json="null"):
    """The electroabsorption modulator behind the laser of this design; base_json as in run_dfb."""
    try:
        return ok({"eam": eam.analyze(_structure(design_json), json.loads(base_json or "null"))})
    except Exception as e:
        return fail(e)


def run_pic(design_json, base_json="null"):
    """The photonic circuit of this design; base_json as in run_dfb."""
    try:
        return ok({"pic": pic.analyze(_structure(design_json), json.loads(base_json or "null"))})
    except Exception as e:
        return fail(e)


def pic_parts():
    """What a circuit can be made of: ports, default values and example circuits."""
    return ok({"sides": pic.SIDES, "names": pic.NAMES, "parts": pic.PARTS, "sweeps": pic.SWEEPS, "limits": pic.LIMITS, "guide": pic.lateral.GUIDE,
               "examples": [{"key": k, "name": n, "circuit": c} for k, (n, c) in pic.EXAMPLES.items()]})


def heat_materials():
    """Solders and submounts for the Heat tab."""
    return ok({"mounts": [{"key": k, "label": v[0]} for k, v in heat.MOUNTS.items()]})


def csv_export(design_json, kind, payload_json="{}"):
    try:
        s = _structure(design_json)
        return ok({"csv": export.csv(s, kind, json.loads(payload_json or "{}"))})
    except Exception as e:
        return fail(e)


def material_index(material, x, y, lam_min, lam_max, points=400, temperature=None):
    try:
        if temperature is not None:
            materials.set_temperature(temperature)
        lam = np.linspace(float(lam_min), float(lam_max), int(points))
        n = materials.index(material, lam, x, y)
        return ok({"wavelength": lam, "n": n.real, "k": n.imag, "bandgap": materials.bandgap(material, x, y)})
    except Exception as e:
        return fail(e)


def node_info(design_json):
    """Per-layer values for every layer node of the (unexpanded) tree, in depth-first order,
    plus totals. Used by the GUI's stack view."""
    try:
        s = _structure(design_json)
        lam = s.design_wavelength
        nodes = []

        def walk(items):
            for it in items:
                if getattr(it, "kind", "layer") == "group":
                    walk(it.children)
                else:
                    n = complex(np.atleast_1d(it.index(lam))[0])
                    fam = fca.family(it.material)
                    car = fca.carrier_of(it.layer_type)
                    sg = fca.sigma(it.material, car, lam, it.fca_model, it.x, it.doping) if (fam and car) else None
                    gr = None
                    if it.is_graded:                 # values at the two faces of the grade (first and last sub-layer)
                        subs = it.sublayers(lam)
                        ends = [complex(np.atleast_1d(subs[j][0].index(lam))[0]) for j in (0, -1)]
                        n = complex(sum(complex(np.atleast_1d(Ls.index(lam))[0]) for Ls, _ in subs) / len(subs))
                        gr = {"steps": len(subs), "n_top": ends[0].real, "n_bottom": ends[1].real,
                              "eg_top": materials.bandgap(it.material, it.x, it.y),      # at the two faces
                              "eg_bottom": materials.bandgap(it.material, it.grade.get("x_bottom", it.x),
                                                             it.grade.get("y_bottom", it.y))}
                    nodes.append({"d": it.physical_thickness(lam), "n": n.real, "k": n.imag, "grade": gr,
                                  "alpha": float(np.atleast_1d(it.alpha(lam))[0]),
                                  "fca": {"family": fam, "carrier": car, "ref": fca.reference(it.material, car, it.fca_model) if car else None,
                                          "variants": fca.variants(it.material, car),
                                          "sigma": float(np.atleast_1d(sg)[0]) if sg is not None else None},
                                  "eg": materials.bandgap(it.material, it.x, it.y) if it.index_mode == "model" else None})
        walk(s.stack)
        flat = s.flatten()
        nt = complex(np.atleast_1d(s.top.index(lam))[0])
        nsub = complex(np.atleast_1d(s.substrate.index(lam))[0])
        return ok({"nodes": nodes, "n_layers": len(flat), "total_nm": float(sum(f.thickness_nm for f in flat)),
                   "top": {"n": nt.real, "k": nt.imag}, "substrate": {"n": nsub.real, "k": nsub.imag}})
    except Exception as e:
        return fail(e)
