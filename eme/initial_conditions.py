"""Physical profiles sampled on the solver's midpoint grid, and modal diagnostics."""
from copy import deepcopy
import csv
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.ndimage import label
from eme.numerics import Basis
from eme.paper_config import INITIAL


def physical(profile, basis, field):
    """Evaluate a geometric description in physical coordinates, in Basis order."""
    coords = np.meshgrid(*basis.axes, indexing="ij", sparse=True)
    def number(value):
        if type(value) not in (int, float) or not np.isfinite(value):
            raise ValueError("expected a finite number")
        return value

    def vector(value):
        if basis.d == 1 and not isinstance(value, list):
            value = [value]
        if not isinstance(value, list) or len(value) != basis.d:
            raise ValueError(f"expected {basis.d} coordinate(s)")
        return [number(v) for v in value]

    def evaluate(node):
        if not isinstance(node, dict):
            raise ValueError("each component must be an object")
        kind = node.get("kind")
        if kind == "constant" and set(node) == {"kind", "value"}:
            return np.full(basis.grid, number(node["value"]), dtype=float)
        if kind == "sum" and set(node) == {"kind", "components"}:
            parts = node["components"]
            if not isinstance(parts, list) or not parts:
                raise ValueError("components must be a nonempty list")
            return sum(evaluate(part) for part in parts)
        expected = {1:"gaussian", 2:"gaussian_ellipse", 3:"gaussian_ellipsoid"}[basis.d]
        keys = {"kind", "amplitude", "center", "sigma"}
        optional = {"rotation_deg"} if basis.d == 2 else set()
        if kind != expected or not keys <= node.keys() <= keys | optional:
            raise ValueError(f"expected constant, sum or {expected} with amplitude, center and sigma")
        widths = vector(node["sigma"])
        if min(widths) <= 0:
            raise ValueError("sigma widths must be positive")
        offsets = [x-c for x,c in zip(coords, vector(node["center"]))]
        if basis.d == 2:
            t = np.deg2rad(number(node.get("rotation_deg", 0)))
            x,y = offsets
            offsets = [x*np.cos(t)+y*np.sin(t), -x*np.sin(t)+y*np.cos(t)]
        return number(node["amplitude"])*np.exp(-0.5*sum((x/s)**2 for x,s in zip(offsets,widths)))

    try:
        values = evaluate(profile).ravel()
        if not np.isfinite(values).all():
            raise ValueError("nonfinite sampled density")
        return values
    except (ValueError, OverflowError, TypeError) as exc:
        raise ValueError(f"Initial field {field}: {exc}") from exc


def terms(basis, coeff):
    return [{"k":k.tolist(), "a":float(a)} for k,a in zip(basis.modes,coeff)]


def coefficients(basis, entries):
    row = np.zeros(len(basis.modes))
    for term in entries:
        row[basis.index(term["k"])] = term["a"]
    return row


def resolve_profiles(cfg, profiles):
    basis = Basis(cfg)
    resolved = {}
    for field, profile in profiles.items():
        if isinstance(profile, list):  # already validated in decode_paper
            resolved[field] = profile
            continue
        a = basis.project(physical(profile,basis,field))
        if not np.isfinite(a).all():
            raise ValueError(f"Initial field {field}: nonfinite projection")
        resolved[field] = terms(basis,a)
    return resolved


def metrics(source, reconstruction):
    error = source-reconstruction
    norm = np.linalg.norm(source)
    return dict(source_min=float(source.min()), projected_min=float(reconstruction.min()),
                max_abs_error=float(np.abs(error).max()),
                relative_l2=float(np.linalg.norm(error)/norm) if norm else None)


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf-8")


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def export_report(cfg, doc, folder, *, png=True, csv_output=True, json_output=True,
                  gallery=True, top=20, levels=(8,12,16,20)):
    """Consume the exact coefficients prepared by load_settings, without integration."""
    if top < 1 or any(type(k) is not int or k < 0 for k in levels):
        raise ValueError("TOP_MODES must be positive and cutoffs must be nonnegative integers")
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    b = Basis(cfg)
    max_k = max([b.K,*levels])
    # One common denser midpoint grid for validation and all cutoff comparisons.
    fine_grid = [max(2*g+1, 2*max_k+3) for g in b.grid]
    fine = Basis(dict(cfg,GRID_POINTS=fine_grid))
    report = dict(working_grid=b.grid, control_grid=fine_grid, cutoff=b.K,
                  threshold=cfg["SPLIT_THRESHOLD"], negative_tolerance=cfg["NEGATIVE_TOL"],
                  significance_rule="energy_fraction > 1e-12", fields={})
    resolved = deepcopy(doc)
    all_terms = {}
    convergence = []
    for name, profile_box in doc[INITIAL].items():
        if name in ("",".","..") or any(c in name for c in "/\\"):
            raise ValueError(f"Invalid output field name: {name!r}")
        dest = folder/name
        dest.mkdir()
        profile = profile_box["value"]
        a = coefficients(b,cfg["INITIAL_MODES"][name])
        all_terms[name] = terms(b,a)
        resolved[INITIAL][name]["value"] = all_terms[name]
        modal = isinstance(profile,list)
        def reference(grid):
            if not modal:
                return physical(profile,grid,name)
            # Evaluate the explicitly supplied series, including its original cutoff.
            return grid.fields(coefficients(grid,profile))
        source = reference(b)
        target = reference(fine)
        projected = fine.fields(a)
        work = b.fields(a)
        energy = a*a*b.volume/(2**np.count_nonzero(b.modes,axis=1))
        fraction = energy/energy.sum() if energy.sum() else np.zeros_like(energy)
        order = np.argsort(-energy,kind="stable")
        best = order[:top]
        stats = dict(working=metrics(source,work), control=metrics(target,projected),
                     source_kind="explicit cosine series" if modal else profile["kind"],
                     mode_count=len(a), significant_modes=int(sum(fraction>1e-12)),
                     top_mode_count=len(best), top_energy_fraction=float(sum(fraction[best])),
                     zero_mode=float(a[0]), working_source_mean=float(source.mean()),
                     working_components=int(label((work>cfg["SPLIT_THRESHOLD"]).reshape(b.grid))[1]))
        low = min(work.min(),projected.min())
        stats["negative_warning"] = bool(low < -cfg["NEGATIVE_TOL"])
        if stats["negative_warning"]:
            warnings.warn(f"Initial field {name}: reconstruction minimum {low:g} below negative tolerance")
        report["fields"][name] = stats
        if csv_output:
            rows = [dict(zip(("kx","ky","kz"),map(int,k)), coefficient=v,abs_coefficient=abs(v),
                         modal_l2_energy=e,energy_fraction=w,laplacian_eigenvalue=nu)
                    for k,v,e,w,nu in zip(b.modes,a,energy,fraction,b.nu)]
            write_csv(dest/f"{name}_modes.csv",rows)
        if png:
            from eme.initial_plots import plot_field
            plot_field(dest,name,fine,target,projected,a,fraction,best,gallery)
        for k in levels:
            # Hold sampling fixed across cutoffs; validate on a different grid.
            sample = Basis(dict(cfg,MODE_RANGE=[0,k],GRID_POINTS=[max(g,3*max_k//2+1) for g in b.grid]))
            if modal:
                subset = [t for t in profile if max(t["k"])<=k]
                ck = coefficients(sample,subset)
            else:
                ck = sample.project(physical(profile,sample,name))
            check = Basis(dict(cfg,MODE_RANGE=[0,k],GRID_POINTS=fine_grid))
            convergence.append(dict(field=name,K=k,**metrics(target,check.fields(ck))))
    if csv_output and convergence:
        write_csv(folder/"projection_convergence.csv",convergence)
    if png and convergence:
        from eme.initial_plots import plot_convergence
        plot_convergence(folder,convergence)
    if json_output:
        for file,value in [("original_config",doc),("resolved_config",resolved),
                           ("resolved_initial_modes",all_terms),("projection_report",report)]:
            save_json(folder/f"{file}.json",value)
    return report
