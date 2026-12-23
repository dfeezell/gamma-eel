"""Tables and CSV export (structure and index profile; the interface writes the others)."""
from __future__ import annotations

import io

import numpy as np

from . import materials
from .structure import Structure


def layer_rows(s: Structure, wavelength=None):
    lam = float(wavelength or s.design_wavelength)
    rows = []
    z = 0.0
    for i, f in enumerate(s.flatten()):
        L = f.layer
        n = complex(L.index(lam)[()] if np.ndim(L.index(lam)) == 0 else L.index(lam))
        d = f.thickness_nm
        rows.append({
            "index": i + 1, "node": f.node, "path": f.path, "name": L.name, "material": L.material, "x": L.x, "y": L.y,
            "type": L.layer_type, "doping_cm3": L.doping, "thickness_nm": d, "z_top_nm": z, "z_bottom_nm": z + d,
            "n": n.real, "k": n.imag, "absorption_cm": float(np.atleast_1d(L.alpha(lam))[0]),
            "optical_thickness_waves": n.real * d / lam, "group_role": f.group_role,
            "bandgap_eV": materials.bandgap(L.material, L.x, L.y) if L.index_mode == "model" else None,
        })
        z += d
    return rows


def index_profile(s: Structure, wavelength=None, outside=300.0):
    """Step profile (z, n) suitable for plotting, plus layer boundaries & labels."""
    lam = float(wavelength or s.design_wavelength)
    rows = layer_rows(s, lam)
    ztop = complex(np.atleast_1d(s.top.index(lam))[0])
    zsub = complex(np.atleast_1d(s.substrate.index(lam))[0])
    zs, ns = [-outside, 0.0], [ztop.real, ztop.real]
    for r in rows:
        zs += [r["z_top_nm"], r["z_bottom_nm"]]
        ns += [r["n"], r["n"]]
    tot = rows[-1]["z_bottom_nm"] if rows else 0.0
    zs += [tot, tot + outside]
    ns += [zsub.real, zsub.real]
    return {"z": zs, "n": ns, "total_thickness": tot, "wavelength": lam,
            "layers": [{"z0": r["z_top_nm"], "z1": r["z_bottom_nm"], "name": r["name"], "type": r["type"],
                        "role": r["group_role"], "n": r["n"], "material": r["material"], "node": r["node"]} for r in rows]}


def _csv(header, rows, comments=()):
    buf = io.StringIO()
    for c in comments:
        buf.write(f"# {c}\n")
    buf.write(",".join(header) + "\n")
    for r in rows:
        buf.write(",".join("" if v is None else (f"{v:.10g}" if isinstance(v, float) else str(v).replace(",", ";"))
                           for v in r) + "\n")
    return buf.getvalue()


def csv(s: Structure, kind, payload=None):
    payload = payload or {}
    if kind == "structure":
        rows = layer_rows(s, payload.get("wavelength"))
        keys = [k for k in rows[0].keys() if k != "node"] if rows else []
        return _csv(keys, [[r[k] for k in keys] for r in rows],
                    [f"{s.name}", f"design wavelength {s.design_wavelength} nm",
                     f"top medium: {s.top.name}; substrate: {s.substrate.name}"])
    if kind == "index_profile":
        p = index_profile(s, payload.get("wavelength"))
        return _csv(["z_nm", "n"], zip(p["z"], p["n"]), [f"{s.name}", f"lambda = {p['wavelength']} nm",
                                                           "z measured from the top surface, positive into the wafer"])
    raise ValueError(f"unknown export kind {kind}")
