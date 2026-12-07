"""Figure for the results of bench_releases.py: wall time, peak memory and disk use per task, relative to the oldest version."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Categorical slots in fixed order (validated: CVD-separable; below 3:1 contrast on white, so every bar is labelled)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"


def _best(runs: list[dict]) -> dict | None:
    ok = [r for r in runs if "wall_s" in r]
    return min(ok, key=lambda r: r["wall_s"]) if ok else None


def _fmt(metric: str, v: float) -> str:
    if metric == "wall_s":
        return f"{v:.2f} s" if v < 10 else f"{v:.0f} s"
    return f"{v:.0f} MiB" if v >= 10 else f"{v:.1f} MiB"


def plot_results(json_path: str | Path) -> Path:
    json_path = Path(json_path)
    data = json.loads(json_path.read_text())
    meta, results = data["meta"], data["results"]
    versions = meta["versions"]
    tasks = list(meta["tasks"])
    labels = {t: meta["tasks"][t]["label"] for t in tasks}
    best = {v: {t: _best(results[v].get(t, [])) for t in tasks} for v in versions}
    base = versions[0]

    metrics = [
        ("wall_s", "Wall time", lambda r: r["wall_s"]),
        ("peak_rss_mib", "Peak memory (RSS)", lambda r: r["peak_rss_mib"]),
        ("disk", "Disk use of the output", lambda r: (r["disk"] or {}).get("total", 0) / 1024**2 or None),
    ]
    n_v = len(versions)
    bar_h = 0.8 / n_v
    fig, axes = plt.subplots(1, 3, figsize=(16, 0.62 * len(tasks) * n_v / 2 + 2.6), sharey=True)
    for ax, (key, title, get) in zip(axes, metrics, strict=True):
        xmax = 1.0
        for i, v in enumerate(versions):
            for j, t in enumerate(tasks):
                r, r0 = best[v][t], best[base][t]
                val = get(r) if r else None
                ref = get(r0) if r0 else None
                y = j + (i - (n_v - 1) / 2) * bar_h
                if val is None or not ref:
                    if key == "wall_s" and r is None:
                        ax.text(0.02, y, "failed", va="center", fontsize=8, color=TEXT_2)
                    continue
                rel = val / ref
                xmax = max(xmax, rel)
                ax.barh(y, rel, height=bar_h - 0.04, color=SERIES[i], edgecolor="white", linewidth=1)
                ax.text(rel, y, f"  {_fmt(key, val)}", va="center", fontsize=8, color=TEXT)
        ax.axvline(1.0, color=TEXT_2, linewidth=1, linestyle=(0, (3, 3)))
        ax.set_xlim(0, xmax * 1.3)
        ax.set_title(f"{title}\nrelative to {base} (dashed line = 1)", fontsize=10, color=TEXT, loc="left")
        ax.grid(axis="x", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(TEXT_2)
        ax.tick_params(colors=TEXT_2, labelsize=9, length=0)
    axes[0].set_yticks(range(len(tasks)), [labels[t] for t in tasks], color=TEXT)
    axes[0].invert_yaxis()
    handles = [plt.Rectangle((0, 0), 1, 1, color=SERIES[i]) for i in range(n_v)]
    names = [f"{v} (cratermaker {meta['environments'][v]['cratermaker']})" if v == "current" else v for v in versions]
    fig.legend(handles, names, loc="upper left", ncol=n_v, frameon=False, fontsize=9, bbox_to_anchor=(0.01, 1.0))
    fig.text(
        0.99,
        0.005,
        f"{meta['date']} · {meta['processor']} · {meta['cpu_count']} cores · current = {meta['current_git']} · "
        f"fastest of {meta['repeat']} run(s) · lower is better",
        ha="right",
        fontsize=8,
        color=TEXT_2,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    out = json_path.with_suffix(".png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out
