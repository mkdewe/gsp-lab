#!/usr/bin/env python
"""
Universal wrapper around the reference GSP implementation (src/gsp/compute.py).
Adds output layout <output>/<target>/<model>/, set-wide trimming of constant radii,
set-level summaries and optional heatmaps (plot_gsp.py). See README.md for usage.
"""

import argparse
import csv
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COMPUTE_SCRIPT = ROOT / "src" / "gsp" / "compute.py"
PLOT_SCRIPT = ROOT / "plot_gsp.py"

STRUCTURE_EXTS = (".pdb", ".cif")
DEFAULT_ATOMS = ["CA", "C1'"]
DEFAULT_THRESHOLDS = [5.0]
DEFAULT_TOLERANCE = 1e-6


# --------------------------------------------------------------------------- #
# Helpers mirroring compute.py conventions
# --------------------------------------------------------------------------- #
def threshold_prefix(thresh):
    """File prefix used by compute.py for a given RMSD threshold."""
    if abs(thresh - 5.0) < 1e-9:
        return ""
    if float(thresh).is_integer():
        return f"{int(thresh)}A_"
    return f"{thresh}A_".replace(".", "_")


def fmt_list(values):
    return ",".join(str(v) for v in values)


def stem(path):
    return Path(path).stem


# --------------------------------------------------------------------------- #
# Input resolution
# --------------------------------------------------------------------------- #
def resolve_models(models):
    """
    Accepts: a single file, a directory, a comma-separated string, or a list.
    Returns a sorted list of Paths to .pdb/.cif files.
    """
    if isinstance(models, (str, Path)):
        items = [m.strip() for m in str(models).split(",") if m.strip()]
    else:
        items = [str(m) for m in models]

    paths = []
    for item in items:
        p = Path(item)
        if p.is_dir():
            paths.extend(sorted(f for f in p.iterdir()
                                if f.is_file() and f.suffix.lower() in STRUCTURE_EXTS))
        elif p.is_file():
            paths.append(p)
        else:
            raise FileNotFoundError(f"Model not found: {item}")

    if not paths:
        raise ValueError("No model files (.pdb/.cif) found.")

    stems = [stem(p) for p in paths]
    dups = sorted({s for s in stems if stems.count(s) > 1})
    if dups:
        raise ValueError(f"Duplicate model names (output folders would collide): {dups}")
    return [p.resolve() for p in paths]


# --------------------------------------------------------------------------- #
# details.csv parsing / writing
# --------------------------------------------------------------------------- #
def read_details(path):
    """Parse a compute.py -details.csv file."""
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    res_ids = [x for x in rows[0][1:] if x.strip()]
    n = len(res_ids)
    data_rows = []
    for row in rows[2:]:
        first = row[0].strip().lower() if row else ""
        if first in ("", "mean", "std dev"):
            break
        data_rows.append(row)
    scores = [[float(x) for x in row[1:n + 1]] for row in data_rows]
    return {"header": rows[:2], "data_rows": data_rows, "scores": scores,
            "radii": [float(r[0]) for r in data_rows], "n": n}


def last_varying_radius_idx(scores, tol):
    """Last radius index where per-residue RMSD values are not all equal (-1 if none)."""
    last = -1
    for i, row in enumerate(scores):
        if len(row) > 1 and max(row) - min(row) > tol:
            last = i
    return last


def write_trimmed_details(parsed, keep_idx, out_path):
    """Keep radii rows [0..keep_idx]; recompute the trailing mean / std dev rows."""
    data = parsed["data_rows"][:keep_idx + 1]
    scores = parsed["scores"][:keep_idx + 1]
    means, stds = [], []
    for col in range(parsed["n"]):
        vals = [row[col] for row in scores]
        m = sum(vals) / len(vals)
        means.append(m)
        stds.append(math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerows(parsed["header"] + data)
        w.writerow(["mean"] + [str(round(v, 3)) for v in means])
        w.writerow(["std dev"] + [str(round(v, 3)) for v in stds])


# --------------------------------------------------------------------------- #
# compute.py invocation
# --------------------------------------------------------------------------- #
def run_compute(args, log_path=None, cwd=None):
    cmd = [sys.executable, str(COMPUTE_SCRIPT)] + args
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd)
    if log_path:
        with open(log_path, "a", encoding="utf-8") as f:
            f.write("$ " + " ".join(cmd) + "\n" + proc.stdout + proc.stderr + "\n")
    return proc


def compute_model(target, model, model_dir, target_dir, atoms, radii, thresholds, save_structures):
    """
    Run compute.py for one model in an isolated temp dir (compute.py writes next to the
    model file and, with -s, next to the target file), then move results to model_dir.
    """
    model_dir.mkdir(parents=True, exist_ok=True)
    log_path = model_dir / "compute.log"
    if log_path.exists():
        log_path.unlink()

    with tempfile.TemporaryDirectory(prefix="gsp_") as tmp:
        tmp = Path(tmp)
        tgt_copy = tmp / "target" / target.name
        mdl_copy = tmp / "model" / model.name
        tgt_copy.parent.mkdir()
        mdl_copy.parent.mkdir()
        shutil.copy2(target, tgt_copy)
        shutil.copy2(model, mdl_copy)

        args = ["-t", str(tgt_copy), "-m", str(mdl_copy),
                "-a", fmt_list(atoms), "-d", fmt_list(thresholds)]
        if radii:
            args += ["-r", fmt_list(radii)]
        if save_structures:
            args.append("-s")

        proc = run_compute(args, log_path)
        if proc.returncode != 0:
            return {"model": stem(model), "ok": False,
                    "error": (proc.stdout + proc.stderr).strip().splitlines()[-1:] or ["unknown error"]}

        # Per-model summary files written by compute.py (<prefix><target>_<atom>_gGSP.csv)
        # are redundant for a single model; set-level summaries are written later.
        summary_names = {f"{threshold_prefix(t)}{target.stem}_{a}_{k}GSP.csv"
                         for t in thresholds for a in atoms for k in ("g", "r")}
        for f in mdl_copy.parent.iterdir():
            if f == mdl_copy or f.name in summary_names:
                continue
            dest = model_dir / ("spheres" if f.suffix == ".pdb" else "") / f.name
            dest.parent.mkdir(exist_ok=True)
            shutil.move(str(f), str(dest))

        if save_structures:
            sph = target_dir / "spheres"
            sph.mkdir(exist_ok=True)
            for f in tgt_copy.parent.iterdir():
                if f != tgt_copy and not (sph / f.name).exists():
                    shutil.move(str(f), str(sph / f.name))

    return {"model": stem(model), "ok": True}


def base_details_files(model_dir, thresholds):
    """
    One details file per (central atom, structure model) in model_dir.
    compute.py writes identical details for every threshold; use the first threshold's copy.
    Returns {atom: [Path, ...]}.
    """
    prefix = threshold_prefix(thresholds[0])
    other_prefixes = [threshold_prefix(t) for t in thresholds[1:] if threshold_prefix(t)]
    found = {}
    for f in sorted(model_dir.glob("*-details.csv")):
        name = f.name
        if not name.startswith(prefix):
            continue
        if prefix == "" and any(name.startswith(p) for p in other_prefixes):
            continue
        atom = name[:-len("-details.csv")].rsplit("_", 1)[-1]
        found.setdefault(atom, []).append(f)
    return found


_compute_module = None
_compute_module_lock = threading.Lock()


def compute_module():
    """Import src/gsp/compute.py as a module (to reuse its scoring functions)."""
    global _compute_module
    with _compute_module_lock:
        if _compute_module is None:
            spec = importlib.util.spec_from_file_location("gsp_reference_compute", COMPUTE_SCRIPT)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            _compute_module = module
    return _compute_module


def global_rmsd(target, model):
    """
    Whole-molecule RMSD between target and model: all target atoms matched by atom id,
    optimal superposition (same functions as the sphere RMSD in compute.py).
    Returns {label: rmsd}; label is the model stem, or stem_<n> for multi-model files.
    """
    c = compute_module()
    tstr = c.read_structure(str(target))
    tnums = c.get_list_of_models(tstr)
    if len(tnums) > 1:
        tstr = tstr.get_model(tnums[0])
    istpdb = isinstance(tstr, c.PandasPdb)
    tdf = tstr.df["ATOM"]
    t_ids = [c.get_atom_id(tdf.iloc[i], istpdb) for i in range(len(tdf))]
    mstr = c.read_structure(str(model))
    ismpdb = isinstance(mstr, c.PandasPdb)
    mnums = c.get_list_of_models(mstr)
    out = {}
    for no in mnums:
        mdf = mstr.get_model(no).df["ATOM"]
        m_pos = {c.get_atom_id(mdf.iloc[i], ismpdb): i for i in range(len(mdf))}
        pairs = [(i, m_pos[a]) for i, a in enumerate(t_ids) if a in m_pos]
        if not pairs:
            continue
        rmsd = c.compute_rmsd(tdf.iloc[[a for a, _ in pairs]], mdf.iloc[[b for _, b in pairs]],
                              istpdb, ismpdb)
        out[stem(model) if len(mnums) == 1 else f"{stem(model)}_{no}"] = float(rmsd)
    return out


def rgsp_scores(radii, scores, thresh):
    """
    Per-residue GSP from a (radii x residues) RMSD matrix.
    Same arithmetic as compute.py:compute_residue_scores (which needs structure data
    frames for residue labels, so it cannot be called on a parsed matrix directly).
    """
    out = []
    for i in range(len(scores[0])):
        accept_count = 0
        all_count = 0
        rgsp = 0
        for r in range(len(radii)):
            if not (scores[r][i] > thresh):
                accept_count += 1
            all_count += 1
            rgsp += radii[r] * accept_count / all_count
        rgsp /= sum(radii)
        out.append(round(rgsp * 100.0, 3))
    return out


def write_trimmed_outputs(details_path, parsed, keep_idx, thresholds, model_dir):
    """
    Trim one details matrix to radii [0..keep_idx] and rewrite details / gGSP / rGSP files
    for every threshold (file names and formats as produced by compute.py).
    gGSP uses compute.py:compute_ggsp directly.
    """
    base_name = details_path.name[len(threshold_prefix(thresholds[0])):]
    radii = parsed["radii"][:keep_idx + 1]
    scores = parsed["scores"][:keep_idx + 1]
    res_ids = parsed["header"][0][1:parsed["n"] + 1]
    compute_ggsp = compute_module().compute_ggsp

    for t in thresholds:
        p = threshold_prefix(t)
        write_trimmed_details(parsed, keep_idx, model_dir / f"{p}{base_name}")
        ggsp = compute_ggsp(radii, scores, t)
        write_csv(model_dir / f"{p}{base_name.replace('-details.csv', '-gGSP.csv')}",
                  [["gGSP"], [str(ggsp)]])
        rgsp = rgsp_scores(radii, scores, t)
        write_csv(model_dir / f"{p}{base_name.replace('-details.csv', '-rGSP.csv')}",
                  [["residue", "rGSP"]] + [[rid, str(v)] for rid, v in zip(res_ids, rgsp)])


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f).writerows(rows)


# --------------------------------------------------------------------------- #
# Summaries
# --------------------------------------------------------------------------- #
def read_ggsp(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    return float(rows[1][0])


def read_rgsp(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    return [(r[0], r[1]) for r in rows[1:]]


def write_summaries(target_stem, target_dir, model_dirs, atoms, thresholds):
    """
    Set-level summaries mirroring compute.py names. Multi-model PDB files produce one
    column per structure model (compute.py appends _<model_no> to their file names).
    """
    ggsp = {}
    for atom in atoms:
        for t in thresholds:
            p = threshold_prefix(t)
            g_rows, r_cols, res_order = [["model", "gGSP"]], {}, None
            for mstem, mdir in model_dirs.items():
                pattern = f"{p}{target_stem}_{mstem}*_{atom}-gGSP.csv"
                for gfile in sorted(mdir.glob(pattern)):
                    label = gfile.name[len(p) + len(target_stem) + 1:-len(f"_{atom}-gGSP.csv")]
                    val = read_ggsp(gfile)
                    g_rows.append([label, str(val)])
                    ggsp.setdefault(atom, {}).setdefault(t, {})[label] = val
                    rfile = gfile.with_name(gfile.name.replace("-gGSP.csv", "-rGSP.csv"))
                    if rfile.exists():
                        rg = read_rgsp(rfile)
                        res_order = res_order or [r for r, _ in rg]
                        r_cols[label] = dict(rg)
            if len(g_rows) == 1:
                continue
            with open(target_dir / f"{p}{target_stem}_{atom}_gGSP.csv", "w", newline="") as f:
                csv.writer(f).writerows(g_rows)
            if res_order:
                labels = list(r_cols)
                with open(target_dir / f"{p}{target_stem}_{atom}_rGSP.csv", "w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(["residue"] + labels)
                    for res in res_order:
                        w.writerow([res] + [r_cols[l].get(res, "") for l in labels])
    return ggsp


# --------------------------------------------------------------------------- #
# Main entry point
# --------------------------------------------------------------------------- #
def run_gsp(target, models, output_dir="gsp_output", central_atoms=None, sphere_radii=None,
            thresholds=None, keep_constant_radii=False, radii_tolerance=DEFAULT_TOLERANCE,
            save_structures=False, jobs=1, plots=False, verbose=True):
    """Compute GSP for one target and one or more models (file, dir, comma list or list)."""
    log = print if verbose else (lambda *a, **k: None)
    target = Path(target).resolve()
    if not target.is_file() or target.suffix.lower() not in STRUCTURE_EXTS:
        raise FileNotFoundError(f"Target must be an existing .pdb/.cif file: {target}")
    model_paths = resolve_models(models)
    atoms = list(central_atoms or DEFAULT_ATOMS)
    thresholds = sorted(float(t) for t in (thresholds or DEFAULT_THRESHOLDS))
    radii = sorted(float(r) for r in sphere_radii) if sphere_radii else None

    target_dir = Path(output_dir).resolve() / target.stem
    target_dir.mkdir(parents=True, exist_ok=True)
    model_dirs = {stem(m): target_dir / stem(m) for m in model_paths}

    log(f"Target : {target}")
    log(f"Models : {len(model_paths)}")
    log(f"Output : {target_dir}")

    # 1. Full computation (all radii) -----------------------------------------
    def _one(m):
        r = compute_model(target, m, model_dirs[stem(m)], target_dir, atoms, radii,
                          thresholds, save_structures)
        if r["ok"]:
            try:
                r["global_rmsd"] = global_rmsd(target, m)
            except Exception as e:  # global RMSD is informative only
                log(f"  [WARN] {r['model']}: global RMSD not computed ({e})")
        log(f"  [{'OK' if r['ok'] else 'FAIL'}] {r['model']}" +
            ("" if r["ok"] else f" - {r['error'][0]}"))
        return r

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        statuses = list(ex.map(_one, model_paths))
    ok_models = [s["model"] for s in statuses if s["ok"]]

    # 2. Trimming of constant radii -------------------------------------------
    trim_info = {}
    if not keep_constant_radii and ok_models:
        mode = "single-model" if len(model_paths) == 1 else "set-wide"
        parsed = {}  # atom -> [(model_stem, path, parsed)]
        for ms in ok_models:
            for atom, files in base_details_files(model_dirs[ms], thresholds).items():
                for f in files:
                    parsed.setdefault(atom, []).append((ms, f, read_details(f)))

        for atom, items in parsed.items():
            n_radii = len(items[0][2]["radii"])
            keep_idx = max(last_varying_radius_idx(p["scores"], radii_tolerance)
                           for _, _, p in items)
            if keep_idx < 0 or keep_idx >= n_radii - 1:
                trim_info[atom] = {"mode": mode, "trimmed": False,
                                   "max_radius": items[0][2]["radii"][-1]}
                log(f"  [TRIM] {atom}: nothing to trim")
                continue
            max_r = items[0][2]["radii"][keep_idx]
            trim_info[atom] = {"mode": mode, "trimmed": True, "max_radius": max_r,
                               "removed_radii": items[0][2]["radii"][keep_idx + 1:]}
            log(f"  [TRIM] {atom}: {mode} cut-off at {max_r} A "
                f"(removed {n_radii - keep_idx - 1} radii)")
            for ms, f, p in items:
                write_trimmed_outputs(f, p, keep_idx, thresholds, model_dirs[ms])

    # 3. Summaries --------------------------------------------------------------
    ggsp = write_summaries(target.stem, target_dir,
                           {ms: model_dirs[ms] for ms in ok_models}, atoms, thresholds)
    g_rmsd = [[label, str(v)] for s in statuses for label, v in s.get("global_rmsd", {}).items()]
    if g_rmsd:
        write_csv(target_dir / f"{target.stem}_global_RMSD.csv", [["model", "RMSD"]] + g_rmsd)

    summary = {
        "target": str(target),
        "output_dir": str(target_dir),
        "central_atoms": atoms,
        "sphere_radii": radii or "compute.py default",
        "thresholds": thresholds,
        "keep_constant_radii": keep_constant_radii,
        "radii_tolerance": radii_tolerance,
        "trimming": trim_info,
        "models": statuses,
        "ggsp": {a: {str(t): v for t, v in d.items()} for a, d in ggsp.items()},
    }
    with open(target_dir / "gsp_run.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # 4. Optional plots: heatmaps (separate script) -------------------------------
    if plots and ok_models:
        proc = subprocess.run([sys.executable, str(PLOT_SCRIPT), str(target_dir)],
                              capture_output=True, text=True)
        files = [l for l in proc.stdout.splitlines() if l.strip()]
        if proc.returncode == 0:
            log(f"  [PLOT] {len(files)} heatmap(s) written")
        else:
            log(f"  [PLOT] failed: {proc.stderr.strip().splitlines()[-1:] or proc.returncode}")
        summary["plots"] = files
        with open(target_dir / "gsp_run.json", "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
    summary["ggsp"] = ggsp
    log("Done.")
    return summary


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Universal GSP wrapper (calls src/gsp/compute.py).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Output: <output>/<target_stem>/<model_stem>/  (see module docstring)")
    p.add_argument("-t", "--target", required=True, help="reference structure (.pdb/.cif)")
    p.add_argument("-m", "--models", required=True,
                   help="model file, directory, or comma-separated list of model files")
    p.add_argument("-o", "--output", default="gsp_output", help="output root (default: gsp_output)")
    p.add_argument("-a", "--central_atoms", default=",".join(DEFAULT_ATOMS),
                   help="central atoms, comma-separated (default: CA,C1')")
    p.add_argument("-r", "--sphere_radii", default=None,
                   help="sphere radii, comma-separated (default: compute.py defaults)")
    p.add_argument("-d", "--thresholds", default="5.0",
                   help="RMSD thresholds, comma-separated (default: 5.0)")
    p.add_argument("--keep_constant_radii", action="store_true",
                   help="do not trim trailing radii with constant per-residue RMSD")
    p.add_argument("--radii_tolerance", type=float, default=DEFAULT_TOLERANCE,
                   help=f"max-min below which a radius row is constant (default: {DEFAULT_TOLERANCE})")
    p.add_argument("-s", "--save_structures", action="store_true",
                   help="save sphere substructures as PDB files")
    p.add_argument("-j", "--jobs", type=int, default=1, help="parallel models (default: 1)")
    p.add_argument("-p", "--plots", action="store_true",
                   help="also draw heatmaps of the results (plot_gsp.py)")
    p.add_argument("-q", "--quiet", action="store_true")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    try:
        summary = run_gsp(
            a.target, a.models, a.output,
            central_atoms=[x.strip() for x in a.central_atoms.split(",") if x.strip()],
            sphere_radii=[float(x) for x in a.sphere_radii.split(",")] if a.sphere_radii else None,
            thresholds=[float(x) for x in a.thresholds.split(",")],
            keep_constant_radii=a.keep_constant_radii,
            radii_tolerance=a.radii_tolerance,
            save_structures=a.save_structures, jobs=a.jobs, plots=a.plots,
            verbose=not a.quiet)
    except (FileNotFoundError, ValueError) as e:
        print(f"Error: {e}", file=sys.stderr)
        return 2
    return 0 if all(m["ok"] for m in summary["models"]) else 1


if __name__ == "__main__":
    sys.exit(main())
