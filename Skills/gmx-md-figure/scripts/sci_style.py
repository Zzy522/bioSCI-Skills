"""Matplotlib defaults and reusable composition helpers for SCI Figure."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.transforms import offset_copy

PALETTE = ("#325A96", "#4CB09C", "#F0A35C", "#D65F5F", "#8C7AA9", "#8A94A6")
INK, MUTED, WHITE = "#2B3440", "#5A6577", "#FFFFFF"
MARKERS = ("o", "s", "^", "D", "v", "P")
RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "text.color": INK,
    "axes.labelsize": 7, "axes.labelweight": "bold", "axes.labelcolor": INK,
    "axes.titlesize": 7, "axes.titlecolor": INK, "axes.titlelocation": "left",
    "axes.edgecolor": INK, "axes.linewidth": 0.85,
    "axes.spines.left": True, "axes.spines.bottom": True,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "axes.prop_cycle": mpl.cycler(color=PALETTE),
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.top": False, "ytick.right": False,
    "xtick.color": INK, "ytick.color": INK,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "legend.frameon": False, "legend.fontsize": 6.5, "legend.labelcolor": INK,
    "legend.title_fontsize": 6.5, "legend.handlelength": 1.45,
    "lines.linewidth": 1.2, "lines.markersize": 3.4,
    "figure.facecolor": WHITE, "axes.facecolor": WHITE, "savefig.facecolor": WHITE,
    "savefig.transparent": False, "savefig.dpi": 300, "savefig.bbox": "tight",
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
}


def series_colors(names, path=None):
    """Return a stable name-to-colour map. Reuse one JSON file per manuscript."""
    names = list(names)
    if not names or any(not isinstance(s, str) or not s.strip() for s in names):
        raise ValueError("Supply non-empty series names")
    if len(set(names)) != len(names):
        raise ValueError("Use each series ID once in the manuscript order")
    file = Path(path) if path is not None else None
    saved = json.loads(file.read_text(encoding="utf-8")) if file and file.exists() else {}
    if not isinstance(saved, dict) or any(not k.strip() or v not in PALETTE for k, v in saved.items()):
        raise ValueError("Expected a JSON object mapping method IDs to SCI Figure colours")
    if len(set(saved.values())) != len(saved):
        raise ValueError("Two method IDs have the same colour in the supplied mapping")
    available = [c for c in PALETTE if c not in saved.values()]
    new = [name for name in names if name not in saved]
    if len(new) > len(available):
        raise ValueError("More than six series. Plan facets and distinct marks or a reviewed extended palette")
    saved.update(zip(new, available))
    if file and new:
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(json.dumps(saved, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {name: saved[name] for name in names}


def grid(rows=1, cols=1, *, width_mm=89, height_mm=70, legend=False, bottom_pt=32):
    """Set physical margins, keeping comparable panels equally sized."""
    import matplotlib.pyplot as plt

    w, h = width_mm * 72 / 25.4, height_mm * 72 / 25.4
    left, right, dx, dy = 37, 12, 48, 55
    top = (24 if rows * cols > 1 else 11) + (17 if legend else 0)
    pw = (w - left - right - (cols - 1) * dx) / cols
    ph = (h - top - bottom_pt - (rows - 1) * dy) / rows
    if min(pw, ph) <= 0:
        raise ValueError("Increase the physical dimensions or reduce the panel count")
    fig, axs = plt.subplots(rows, cols, squeeze=False, figsize=(w / 72, h / 72), layout="none")
    fig.subplots_adjust(left=left/w, right=1-right/w, bottom=bottom_pt/h, top=1-top/h,
                        wspace=dx/pw, hspace=dy/ph)
    return fig, axs


def panel(ax, letter, title, n=None):
    """Align the letter, short panel name and optional sample size on one baseline."""
    if letter not in tuple("abcdefghijklmnopqrstuvwxyz") or not title.strip() or "\n" in title:
        raise ValueError("Use a lowercase panel letter and a short, single-line title")
    fig = ax.figure

    def put(dx, text, **kwargs):
        transform = offset_copy(ax.transAxes, fig=fig, x=dx, y=9, units="points")
        return ax.text(0, 1, text, transform=transform, va="baseline", ha="left", **kwargs)

    put(-9, letter, weight="bold", fontsize=8, color=INK)
    heading = put(2, title, fontsize=7, color=INK)
    if n is not None:
        if not isinstance(n, (int, np.integer)) or n <= 0:
            raise ValueError("Sample size must be a positive integer")
        fig.canvas.draw()
        width_pt = heading.get_window_extent().width * 72 / fig.dpi
        put(6 + width_pt, f"(n = {n:,})", fontsize=6.5, color=MUTED)


def shared_legend(fig, handles, labels):
    """Pass one representative handle for each method, in manuscript order."""
    labels = list(labels)
    if not labels or len(handles) != len(labels) or len(set(labels)) != len(labels):
        raise ValueError("Expected one legend handle per unique label")
    if fig.legends or any(ax.get_legend() is not None for ax in fig.axes):
        raise ValueError("Remove repeated legends before adding the shared legend")
    legend = fig.legend(handles, labels, loc="upper center", ncol=len(labels),
                        bbox_to_anchor=(0.5, 1 - 6 / (72 * fig.get_figheight())),
                        frameon=False, borderaxespad=0, borderpad=0, columnspacing=1.6)
    # Work on copies generated by the legend so the original scatter stays translucent.
    for key in legend.legend_handles:
        if isinstance(key, mpl.collections.PathCollection):
            key.set_alpha(1.0)
            key.set_sizes(np.maximum(25.0, key.get_sizes() * 1.6))
    fig.canvas.draw()
    if legend.get_window_extent().width > fig.bbox.width - fig.dpi * 10 / 72:
        legend.remove()
        raise ValueError("Shorten the legend labels or increase the figure width")
    return legend


def _vector(values, length):
    data = np.asarray(values, dtype=float)
    if data.shape != (length,) or not np.all(np.isfinite(data)):
        raise ValueError("Expected a finite 1D vector of matching length. Handle missing data explicitly")
    return data


def _bounds(y, bounds):
    if bounds is None:
        return y, y
    lo, hi = (_vector(v, len(y)) for v in bounds)
    if np.any(lo > y) or np.any(y > hi):
        raise ValueError("Expected lower <= estimate <= upper for this interval template")
    return lo, hi


def grouped_bars(ax, categories, values, colors, *, intervals=None, fmt=None, percent=False):
    """Vertical, zero-based groups. Intervals are endpoints, not error magnitudes."""
    if len(categories) == 0 or not values or (intervals is not None and values.keys() != intervals.keys()):
        raise ValueError("Supply categories, data and matching interval keys for all methods")
    x = np.arange(len(categories))
    width = 0.78 / len(values)
    top = bottom = 0.0
    handles = []
    for i, (method, estimates) in enumerate(values.items()):
        y = _vector(estimates, len(x))
        low, high = _bounds(y, intervals[method] if intervals is not None else None)
        top, bottom = max(top, high.max()), min(bottom, low.min())
        pos = x + width * (i - (len(values) - 1) / 2)
        error = None if intervals is None else np.vstack([y - low, high - y])
        bars = ax.bar(pos, y, width=width * 0.91, label=method, color=colors[method],
                      yerr=error, error_kw=dict(ecolor=INK, elinewidth=0.7, capthick=0.7, capsize=1.8))
        handles.append(bars)
        if fmt is not None:
            for at, value, lo, hi in zip(pos, y, low, high):
                positive = value >= 0
                ax.annotate(format(value, fmt), (at, hi if positive else lo),
                            xytext=(0, 2 if positive else -2), textcoords="offset points",
                            ha="center", va="bottom" if positive else "top", fontsize=6)
    ax.set_xticks(x, categories)
    ax.set_xlim(-0.5, len(x) - 0.5)
    if top == bottom:
        top = 1
    # Convert the required clearance from physical points into data coordinates.
    free_pt = (11 if fmt is not None else 4)
    height_pt = ax.get_position().height * ax.figure.get_figheight() * 72
    sides = int(top > 0) + int(bottom < 0)
    if height_pt <= sides * free_pt:
        raise ValueError("Increase the panel height to accommodate annotations")
    gap = free_pt * (top - bottom) / (height_pt - sides * free_pt)
    upper = top + gap if top > 0 else 0
    if percent and 90 <= top <= 100:
        upper = max(105, upper)
    ax.set_ylim(bottom - gap if bottom < 0 else 0, upper)
    if bottom < 0 < top:
        ax.axhline(0, color=MUTED, lw=0.55, alpha=0.25, ls="--")
    return handles


def trend(ax, x, y, name, colors, *, ci=None):
    """Draw one ordered series. Pass a real confidence interval or leave ci unset."""
    x = _vector(x, len(x))
    if len(x) < 2 or np.any(np.diff(x) <= 0):
        raise ValueError("Use distinct, increasing x and reorder all corresponding values together")
    y = _vector(y, len(x))
    color = colors[name]
    if ci is not None:
        low, high = _bounds(y, ci)
        ax.fill_between(x, low, high, color=color, alpha=0.18, lw=0)
    return ax.plot(x, y, color=color, label=name, marker=MARKERS[PALETTE.index(color)],
                   markeredgecolor=WHITE, markeredgewidth=0.35)[0]


def _kde(values, bw_adjust, *, extend=0):
    """Gaussian KDE on a fine local grid. Skip an unidentifiable density."""
    from matplotlib.mlab import GaussianKDE

    if not np.isfinite(bw_adjust) or bw_adjust <= 0:
        raise ValueError("bw_adjust must be finite and positive")
    if len(values) < 2 or np.ptp(values) == 0:
        return None
    model = GaussianKDE(values, bw_method=lambda m: m.scotts_factor() * bw_adjust)
    bandwidth = float(np.sqrt(model.covariance[0, 0]))
    span = extend * bandwidth
    support = np.linspace(values.min() - span, values.max() + span, 512)
    return support, model(support), bandwidth


def marginal(groups, colors, *, xlabel, ylabel, width_mm=183, height_mm=122, bw_adjust=1.0):
    """Return figure, (joint, top, right) axes and KDE metadata for {ID: (x, y)}."""
    import matplotlib.pyplot as plt

    if not groups:
        raise ValueError("Supply at least one group of paired x and y values")
    data = {}
    for name, (x, y) in groups.items():
        if not len(x):
            raise ValueError(f"No observations in {name}")
        data[name] = (_vector(x, len(x)), _vector(y, len(x)))
    w, h = width_mm * 72 / 25.4, height_mm * 72 / 25.4
    fig = plt.figure(figsize=(w/72, h/72), layout="none")
    layout = fig.add_gridspec(2, 2, width_ratios=(4.5, 1), height_ratios=(1, 4.5),
                              hspace=0.10, wspace=0.10, left=36/w, right=1-10/w,
                              bottom=31/h, top=1-26/h)
    joint = fig.add_subplot(layout[1, 0])
    top = fig.add_subplot(layout[0, 0], sharex=joint, label="<marginal-x>")
    right = fig.add_subplot(layout[1, 1], sharey=joint, label="<marginal-y>")
    for edge in (top, right):
        edge.set_axis_off()
    joint.set(xlabel=xlabel, ylabel=ylabel)
    joint.margins(x=0.025, y=0.025)
    top.margins(x=0.025, y=0.08)
    right.margins(x=0.08, y=0.025)
    raster = sum(len(x) for x, y in data.values()) > 50_000
    bandwidths = {}
    skipped = []
    for name, (x, y) in data.items():
        color = colors[name]
        joint.scatter(x, y, s=9, marker=MARKERS[PALETTE.index(color)], alpha=0.60,
                      color=color, edgecolors="none", rasterized=raster,
                      label=f"{name} (n = {len(x):,})")
        bandwidths[name] = {}
        for dimension, values in (("x", x), ("y", y)):
            curve = _kde(values, bw_adjust, extend=2.5)
            if curve is None:
                skipped.append(f"{name} ({dimension})")
                continue
            positions, density, bw = curve
            bandwidths[name][dimension] = bw
            draw = top if dimension == "x" else right
            fill = top.fill_between if dimension == "x" else right.fill_betweenx
            fill(positions, 0, density, color=color, alpha=0.20, linewidth=0, zorder=1)
            coords = (positions, density) if dimension == "x" else (density, positions)
            draw.plot(*coords, color=color, linewidth=1.65, linestyle="-", zorder=2)
    # Leave a small amount of ink clearance at zero, even along very thin tails.
    top.set_ylim(bottom=-0.025 * top.get_ylim()[1])
    right.set_xlim(left=-0.025 * right.get_xlim()[1])
    if skipped:
        import warnings
        warnings.warn("Skipped KDE for single or constant observations in " + ", ".join(skipped),
                      stacklevel=2)
    shared_legend(fig, *joint.get_legend_handles_labels())
    info = {"estimator": "Gaussian KDE", "bandwidth_rule": "Scott", "bw_adjust": bw_adjust,
            "bandwidths": bandwidths, "skipped_kde": skipped, "rasterized_marks": raster}
    return fig, (joint, top, right), info


def _check_marginals(fig, main):
    edges = {ax.get_label(): ax for ax in fig.axes if ax.get_label().startswith("<marginal-")}
    if not edges:
        return None
    if len(main) != 1 or set(edges) != {"<marginal-x>", "<marginal-y>"}:
        raise ValueError("Expected a single scatter panel with its two marginal axes")
    joint, top, right = main[0], edges["<marginal-x>"], edges["<marginal-y>"]
    if (top.axison or right.axison or not top.get_shared_x_axes().joined(joint, top)
            or not right.get_shared_y_axes().joined(joint, right)):
        raise ValueError("Hide both marginal axes and share the scatter coordinates")
    a, b, c = (ax.get_position() for ax in (joint, top, right))
    ratios = (a.height / b.height, a.width / c.width)
    gaps = (b.y0 - a.y1, c.x0 - a.x1)
    if (not np.allclose([a.x0, a.x1, a.y0, a.y1], [b.x0, b.x1, c.y0, c.y1])
            or min(gaps) <= 0 or not all(4 - 1e-6 <= r <= 5 + 1e-6 for r in ratios)):
        raise ValueError("Realign the marginal panels, leave clear gaps and use 1:4 to 1:5 sizing")
    return {"shared_coordinates": True, "main_to_margin": ratios,
            "gaps_pt": [gaps[0] * fig.get_figheight() * 72, gaps[1] * fig.get_figwidth() * 72]}


def _shape_hint(values, curve):
    """Conservative display heuristic, never a statistical test of modality."""
    q01, q25, q75, q99 = np.quantile(values, [0.01, 0.25, 0.75, 0.99])
    left, right = q25 - q01, q99 - q75
    if max(left, right) > max(2.5 * (q75 - q25), 2 * min(left, right)):
        return "long tail"
    x, density, bandwidth = curve
    peaks = np.flatnonzero((density[1:-1] > density[:-2]) &
                           (density[1:-1] >= density[2:])) + 1
    peaks = peaks[density[peaks] >= 0.30 * density.max()]
    for a, b in zip(peaks, peaks[1:]):
        if x[b] - x[a] < 2 * bandwidth:
            continue
        valley = a + np.argmin(density[a:b+1])
        if (density[valley] < 0.65 * min(density[a], density[b])
                and 0.10 <= np.mean(values <= x[valley]) <= 0.90):
            return "separated peaks"
    return None


def distribution(ax, groups, colors, *, seed=42, kind="auto", bw_adjust=1.0):
    """Compare groups on one scale. Return the chosen style and selection evidence."""
    if kind not in ("auto", "box", "violin", "raincloud"):
        raise ValueError("kind must be auto, box, violin or raincloud")
    if not groups or any(not len(g) for g in groups.values()):
        raise ValueError("Supply nonempty groups")
    data = {name: _vector(g, len(g)) for name, g in groups.items()}
    counts = {name: len(y) for name, y in data.items()}
    minimum = min(counts.values())
    curves, hints = {}, {}
    if kind == "auto" and minimum <= 50:
        kind = "box"
    if kind != "box":
        curves = {name: _kde(y, bw_adjust) for name, y in data.items()}
        if any(c is None for c in curves.values()):
            import warnings
            warnings.warn("Single or constant group. Using box and points for the whole panel", stacklevel=2)
            kind = "box"
        elif kind == "auto":
            hints = {name: _shape_hint(y, curves[name]) for name, y in data.items()}
            kind = "raincloud" if any(hints.values()) else ("violin" if minimum >= 200 else "box")

    rng = np.random.default_rng(seed)
    for i, (name, y) in enumerate(data.items()):
        color = colors[name]
        if kind != "box":
            support, density, _ = curves[name]
            half = 0.36 * density / density.max()
            # No extension beyond the observed support. Width describes shape, not group size.
            ax.fill_betweenx(support, i - half, i if kind == "raincloud" else i + half,
                             facecolor=mpl.colors.to_rgba(color, 0.20), edgecolor=color, lw=0.95)
        small = kind == "box"
        ax.boxplot(y, positions=[i], widths=0.52 if small else 0.095, showfliers=False,
                   patch_artist=True, manage_ticks=False, zorder=2 if small else 4,
                   boxprops=dict(facecolor=mpl.colors.to_rgba(color, 0.18) if small else WHITE,
                                 edgecolor=INK, lw=0.7),
                   medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=INK, lw=0.7),
                   capprops=dict(color=INK, lw=0.7))
        low, high = (0.09, 0.34) if kind == "raincloud" else (-0.17, 0.17)
        dense = len(y) > 50
        ax.scatter(i + rng.uniform(low, high, len(y)), y, s=3.2 if dense else 8, color=color,
                   alpha=max(0.09, min(0.48, 5 / np.sqrt(len(y)))) if dense else 0.8,
                   edgecolors="none" if dense else WHITE, linewidths=0.25,
                   rasterized=len(y) >= 1000, zorder=3)
    ax.set_xticks(range(len(data)), list(data))
    ax.set_xlim(-0.5, len(data)-0.5)
    return {"kind": kind, "counts": counts, "shape_hints": hints, "seed": seed,
            "bandwidths": {name: curve[2] for name, curve in curves.items() if curve is not None}}


def save_figure(fig, prefix, *, axes=None):
    """Export once at final size, auditing rendered layout and the final PDF."""
    from audit_panel_alignment import require_matplotlib_panel_alignment
    from audit_pdf_text import audit_pdf as check_text
    from audit_figure_collisions import audit_pdf as check_collisions

    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    main = list(axes) if axes is not None else [
        a for a in fig.axes if a.get_visible() and not a.get_label().startswith(("<colorbar", "<marginal-"))
    ]
    if not main:
        raise ValueError("Specify the data axes for alignment QA")
    if getattr(fig, "_suptitle", None) is not None and fig._suptitle.get_text().strip():
        raise ValueError("Move the overall title to the external caption")
    fig.canvas.draw()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    alignment = require_matplotlib_panel_alignment(
        fig, axes=main, require_panel_labels=len(main) > 1, strict=True,
        json_out=f"{prefix}.alignment.json",
    )
    marginal_check = _check_marginals(fig, main)
    if len(main) > 1:
        letters = [p.get("panel_label") for p in alignment["layout"]["panels"]]
        if letters != list("abcdefghijklmnopqrstuvwxyz"[:len(main)]):
            raise ValueError("Supply data axes in reading order with consecutive bold lowercase labels")
    # Reserve the intended page inside tight bounds. Never crop an overflowing label.
    pad = 2 / 72
    w, h = fig.get_size_inches()
    bounds = fig.get_tightbbox(fig.canvas.get_renderer())
    if min(bounds.x0, bounds.y0, w - bounds.x1, h - bounds.y1) < pad:
        raise ValueError("Content exceeds final margins. Adjust spacing or shorten labels before export")
    frame = Rectangle((pad/w, pad/h), 1-2*pad/w, 1-2*pad/h,
                      transform=fig.transFigure, facecolor="none", edgecolor="none")
    fig.add_artist(frame)
    paths = {"pdf": f"{prefix}.pdf", "svg": f"{prefix}.svg", "png": f"{prefix}.png"}
    try:
        with mpl.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
            for path in paths.values():
                fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=pad, facecolor=WHITE)
    finally:
        frame.remove()
    pdf = Path(paths["pdf"])
    text = check_text(pdf.read_bytes())
    collisions = check_collisions(pdf)
    collisions["pdf"] = pdf.name
    from PIL import Image
    from xml.etree import ElementTree

    page = collisions["page_sizes_pt"][0]
    svg = ElementTree.parse(paths["svg"]).getroot()
    svg_pt = [float(svg.attrib[k].removesuffix("pt")) for k in ("width", "height")]
    with Image.open(paths["png"]) as png:
        pixels = png.size
        dpi = png.info.get("dpi", (0, 0))
    size_ok = all(np.allclose(pt, fig.get_size_inches()*72, atol=0.1) for pt in (page, svg_pt))
    size_ok &= np.allclose(pixels, fig.get_size_inches()*300, atol=1) and np.allclose(dpi, 300, atol=0.1)
    report = {"text": text, "collisions": collisions,
              "export": {"size_ok": bool(size_ok), "svg_pt": svg_pt, "png_dpi": dpi,
                         "png_pixels": pixels, "pdf_mm": [v * 25.4 / 72 for v in page]}}
    if marginal_check:
        report["marginals"] = marginal_check
    Path(f"{prefix}.audit.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                                            encoding="utf-8")
    if not size_ok or not text["auditable"] or text["below_minimum_count"] or collisions["verdict"] in (
        "NOT AUDITABLE", "FIX BEFORE DELIVERY"
    ):
        raise RuntimeError(f"Inspect {prefix}.audit.json and repair the figure before delivery")
    if collisions["summary"]["warn"] or text["warnings"] or text["spacing_issue_count"]:
        import warnings
        warnings.warn(f"Review findings in {prefix}.audit.json at final size", stacklevel=2)
    return paths
