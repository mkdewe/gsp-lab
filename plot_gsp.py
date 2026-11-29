#!/usr/bin/env python
"""
Heatmaps of GSP results produced by run_gsp.py (called by it with -p / --plots,
or standalone on an existing <output>/<target> directory). See README.md.
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

try:
    import matplotlib
except ImportError:
    sys.exit("Error: heatmaps need matplotlib, which is not installed in this Python "
             f"({sys.executable}).\nInstall the requirements with: python -m pip install -r requirements.txt")

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

PREFIX_RE = r"(?:\d+(?:_\d+)?A_)?"

# sequential (one hue, light -> dark) for rGSP; diverging blue <-> gray <-> red for RMSD
SEQ_CMAP = LinearSegmentedColormap.from_list(
    "gsp_seq", ["#f2f7fe", "#9dc8f7", "#338ced", "#1b64be", "#0e3d7e"])
DIV_CMAP = LinearSegmentedColormap.from_list(
    "gsp_div", ["#0e3d7e", "#338ced", "#efefef", "#ec4647", "#8c1c1d"])
INFO_TEXT = {"fontsize": 9}


def threshold_prefix(thresh):
    """File prefix used by compute.py for a given RMSD threshold."""
    if abs(thresh - 5.0) < 1e-9:
        return ""
    if float(thresh).is_integer():
        return f"{int(thresh)}A_"
    return f"{thresh}A_".replace(".", "_")


def read_rows(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


def clean_id(x):
    return x.strip().strip('"')


def read_details(path):
    """Residue ids, radii and local RMSD matrix [radius][residue] from a -details.csv."""
    rows = read_rows(path)
    res_ids = [clean_id(x) for x in rows[0][1:] if x.strip()]
    n = len(res_ids)
    radii, scores = [], []
    for row in rows[2:]:
        if not row or row[0].strip().lower() in ("", "mean", "std dev"):
            break
        radii.append(float(row[0]))
        scores.append([float(x) for x in row[1:n + 1]])
    return res_ids, radii, scores


def fmt_radius(r):
    return str(int(r)) if float(r).is_integer() else str(r)


def residue_ticks(ax, res_ids, max_ticks=40):
    step = max(1, -(-len(res_ids) // max_ticks))
    idx = list(range(0, len(res_ids), step))
    ax.set_xticks(idx)
    ax.set_xticklabels([res_ids[i] for i in idx], rotation=90, fontsize=7)
    ax.set_xlabel("residue")


def save(fig, path, fmt, dpi):
    out = path.with_suffix("." + fmt)
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(out)
    return out


# --------------------------------------------------------------------------- #
# Plots
# --------------------------------------------------------------------------- #
def plot_details(details_path, title, threshold, out_path, fmt, dpi, global_rmsd=None,
                 ggsp_texts=None, cutoff=None):
    """
    Local RMSD for every (sphere radius, residue); colour scale centred on the threshold.
    The row under the map gives the gGSP value(s), the global RMSD of the model and the
    cut-off of constant radii.
    """
    res_ids, radii, scores = read_details(details_path)
    if not radii:
        return None
    vmax = max(max(row) for row in scores)
    norm = TwoSlopeNorm(vmin=0.0, vcenter=threshold, vmax=max(vmax, 2.0 * threshold))
    width = min(max(6.0, 0.08 * len(res_ids) + 3), 30.0)
    fig, ax = plt.subplots(figsize=(width, max(3.5, 0.17 * len(radii) + 1.5)))
    im = ax.imshow(scores, aspect="auto", origin="lower", cmap=DIV_CMAP, norm=norm,
                   interpolation="nearest")
    ax.set_yticks(range(len(radii)))
    ax.set_yticklabels([fmt_radius(r) for r in radii], fontsize=7)
    ax.set_ylabel("sphere radius [Å]")
    residue_ticks(ax, res_ids)
    cb = fig.colorbar(im, ax=ax, pad=0.01)
    # the two arms of the scale (0..threshold, threshold..max) get their own ticks;
    # one locator for the whole range would leave the stretched lower arm unlabelled
    loc = MaxNLocator(nbins=5, steps=[1, 2, 5, 10])
    lower = [t for t in loc.tick_values(0.0, threshold) if -1e-9 <= t <= threshold + 1e-9]
    gap = 0.08 * (norm.vmax - threshold)  # keep upper ticks clear of the threshold label
    upper = [t for t in loc.tick_values(threshold, norm.vmax)
             if threshold + gap <= t <= norm.vmax + 1e-9]
    cb.set_ticks(sorted({round(t, 6) for t in lower + [threshold] + upper}))
    cb.set_label("RMSD [Å]")
    cb.ax.axhline(threshold, color="#333333", linewidth=1)
    ax.set_title(title, fontsize=10)
    # one row under the map: gGSP value(s) · global RMSD · cut-off
    items = [[TextArea(t, textprops=INFO_TEXT)] for t in (ggsp_texts or [])]
    if global_rmsd is not None:
        items.append([TextArea(f"global RMSD = {global_rmsd:.2f} Å", textprops=INFO_TEXT)])
    if cutoff:
        items.append([TextArea(cutoff, textprops=INFO_TEXT)])
    if items:
        children = []
        for i, item in enumerate(items):
            if i:
                children.append(TextArea("·", textprops=INFO_TEXT))
            children.append(HPacker(children=item, align="center", pad=0, sep=4))
        row = HPacker(children=children, align="center", pad=0, sep=12)
        # centred under the x-axis label, so nothing covers the heatmap
        fig.canvas.draw()
        lab = ax.xaxis.label.get_window_extent()
        box = ax.get_window_extent()
        anchor = fig.transFigure.inverted().transform((box.x0 + box.width / 2, lab.y0 - 4))
        fig.add_artist(AnchoredOffsetbox(loc="upper center", child=row, frameon=False,
                                         bbox_to_anchor=tuple(anchor), borderpad=0, pad=0,
                                         bbox_transform=fig.transFigure))
    return save(fig, out_path, fmt, dpi)


def ggsp_value(path):
    try:
        return float(read_rows(path)[1][0])
    except (OSError, IndexError, ValueError):
        return None


def cutoff_text(run, atom):
    """Trimming cut-off for one central atom, as recorded by run_gsp.py in gsp_run.json."""
    if not run:
        return None
    if run.get("keep_constant_radii"):
        return "cut-off: none"
    trim = run.get("trimming", {}).get(atom)
    if not trim:
        return None
    if trim.get("trimmed"):
        return f"cut-off {fmt_radius(trim['max_radius'])} Å"
    return "cut-off: none"


def plot_rgsp(rgsp_path, ggsp_path, title, out_path, fmt, dpi):
    """rGSP for every (model, residue); models sorted by gGSP (best on top)."""
    rows = read_rows(rgsp_path)
    labels = rows[0][1:]
    res_ids = [clean_id(r[0]) for r in rows[1:]]
    cols = {l: [] for l in labels}
    for row in rows[1:]:
        for l, v in zip(labels, row[1:]):
            cols[l].append(float(v) if v.strip() else float("nan"))
    ggsp = {}
    if ggsp_path.exists():
        ggsp = {r[0]: float(r[1]) for r in read_rows(ggsp_path)[1:] if len(r) > 1}
    order = sorted(labels, key=lambda l: (-ggsp.get(l, -1.0), l))
    width = min(max(6.0, 0.08 * len(res_ids) + 4), 30.0)
    fig, ax = plt.subplots(figsize=(width, min(max(2.5, 0.28 * len(order) + 1.5), 40.0)))
    im = ax.imshow([cols[l] for l in order], aspect="auto", cmap=SEQ_CMAP,
                   vmin=0.0, vmax=100.0, interpolation="nearest")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{l}  ({ggsp[l]:.1f})" if l in ggsp else l for l in order],
                       fontsize=7 if len(order) > 30 else 8)
    ax.set_ylabel("model  (gGSP)")
    residue_ticks(ax, res_ids)
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, pad=0.01).set_label("rGSP")
    return save(fig, out_path, fmt, dpi)


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def plot_target_dir(target_dir, atoms=None, thresholds=None, fmt="png", dpi=150):
    """Create all heatmaps for one <output>/<target> directory. Returns created paths."""
    target_dir = Path(target_dir).resolve()
    target = target_dir.name
    run = {}
    if (target_dir / "gsp_run.json").exists():
        with open(target_dir / "gsp_run.json", encoding="utf-8") as f:
            run = json.load(f)
    atoms = atoms or run.get("central_atoms") or ["CA", "C1'"]
    thresholds = thresholds or run.get("thresholds") or [5.0]
    centre = 5.0 if any(abs(t - 5.0) < 1e-9 for t in thresholds) else thresholds[0]
    g_file = target_dir / f"{target}_global_RMSD.csv"
    g_rmsd = {r[0]: float(r[1]) for r in read_rows(g_file)[1:] if len(r) > 1} if g_file.exists() else {}
    created = []

    for atom in atoms:
        # set level: rGSP of all models, one map per threshold
        for t in thresholds:
            p = threshold_prefix(t)
            rfile = target_dir / f"{p}{target}_{atom}_rGSP.csv"
            if rfile.exists():
                cut = cutoff_text(run, atom)
                created.append(plot_rgsp(
                    rfile, target_dir / f"{p}{target}_{atom}_gGSP.csv",
                    f"{target} – rGSP ({atom}, threshold {t:g} Å)" + (f"\n{cut}" if cut else ""),
                    target_dir / f"{p}{target}_{atom}_rGSP_heatmap", fmt, dpi))

        # model level: local RMSD matrix (details do not depend on threshold)
        pat = re.compile(rf"^{PREFIX_RE}{re.escape(target)}_(.+)_{re.escape(atom)}-details\.csv$")
        for mdir in sorted(d for d in target_dir.iterdir() if d.is_dir()):
            seen = set()
            for f in sorted(mdir.glob(f"*_{atom}-details.csv"), key=lambda x: len(x.name)):
                m = pat.match(f.name)
                if not m or m.group(1) in seen:
                    continue
                label = m.group(1)
                seen.add(label)
                ggsp_texts = []
                for t in thresholds:
                    g = ggsp_value(mdir / f"{threshold_prefix(t)}{target}_{label}_{atom}-gGSP.csv")
                    if g is not None:
                        # threshold named only when several thresholds were computed
                        name = "gGSP" if len(thresholds) == 1 else f"gGSP {t:g} Å"
                        ggsp_texts.append(f"{name} = {g:.3f}")
                created.append(plot_details(
                    f, label, centre,
                    mdir / f"{target}_{label}_{atom}-details_heatmap", fmt, dpi,
                    global_rmsd=g_rmsd.get(label), ggsp_texts=ggsp_texts,
                    cutoff=cutoff_text(run, atom)))
    return [c for c in created if c]


def main(argv=None):
    p = argparse.ArgumentParser(description="Heatmaps of GSP results (run_gsp.py output).")
    p.add_argument("target_dir", help="<output>/<target> directory written by run_gsp.py")
    p.add_argument("-a", "--central_atoms", default=None,
                   help="central atoms, comma-separated (default: from gsp_run.json)")
    p.add_argument("-d", "--thresholds", default=None,
                   help="RMSD thresholds, comma-separated (default: from gsp_run.json)")
    p.add_argument("--format", default="png", choices=["png", "pdf", "svg"])
    p.add_argument("--dpi", type=int, default=150)
    a = p.parse_args(argv)
    if not Path(a.target_dir).is_dir():
        print(f"Error: not a directory: {a.target_dir}", file=sys.stderr)
        return 2
    created = plot_target_dir(
        a.target_dir,
        atoms=[x.strip() for x in a.central_atoms.split(",")] if a.central_atoms else None,
        thresholds=[float(x) for x in a.thresholds.split(",")] if a.thresholds else None,
        fmt=a.format, dpi=a.dpi)
    if not created:
        print("No GSP results found.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
