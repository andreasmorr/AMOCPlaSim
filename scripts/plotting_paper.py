"""
plotting_paper.py  –  AMOCPlaSim 4-panel paper figure.

Reads CSV files exported by plasim_export_paper_data.jl:
  data/results/paper/trajectories_{285ppm,360ppm}.csv
  data/results/paper/equilibria_{285ppm,360ppm}.csv
  data/results/paper/ellipses_{285ppm,360ppm}.csv
  data/results/paper/state_means_{285ppm,360ppm}.csv

Outputs: plots/plasim_paper.png (+ .pdf) and the paper repository figures directory

The figure uses the shared model-figure grammar of amoc_plot_style.py, which
the 3-box, Boussinesq and CLIMBER-X figures use as well. Edge-track
trajectories are drawn as an ensemble coloured by the state they reach.

Run from the AMOCPlaSim directory or the project root:
    python scripts/plotting_paper.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Path setup
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent          # AMOCPlaSim/scripts/
PLASIM_DIR = SCRIPT_DIR.parent                        # AMOCPlaSim/
UMBRELLA   = PLASIM_DIR.parent                        # AMOCResilience/
PLOTS_DIR  = PLASIM_DIR / "plots"

# ---------------------------------------------------------------------------
# Paper-data paths and labels
# ---------------------------------------------------------------------------
AXIS_X = "North Atlantic salinity, 0–1000 m (g/kg)"
AXIS_Y = "Tropical Atlantic salinity, 0–500 m (g/kg)"
DATA_DIR = PLASIM_DIR / "data" / "results" / "paper"

sys.path.insert(0, str(UMBRELLA))
from paper_figures import publish_paper_figure
from amoc_plot_style import (
    COL_ON, COL_OFF, COL_EDGE, LW_ENSEMBLE, ALPHA_ENSEMBLE,
    make_paper_figure, co2_title, plot_amoc_timeseries, plot_equilibrium_level,
    plot_phase_trajectory, plot_region_outline, finish_model_figure,
    save_paper_figure,
)

# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

# Edge-track transients end within ~400 years, so this figure shows 0-500
# model years instead of the 0-2000 years of the other model figures.
TIME_MAX_YEARS = 500

SCENARIOS = [
    ("285ppm", 285),
    ("360ppm", 360),
]
STATE_COLORS = {"on": COL_ON, "off": COL_OFF, "edge": COL_EDGE}


def load_scenario(co2_label: str) -> dict | None:
    """Load all CSV data for one CO2 scenario. Returns None if files are missing."""
    files = {
        "trajs":  DATA_DIR / f"trajectories_{co2_label}.csv",
        "equil":  DATA_DIR / f"equilibria_{co2_label}.csv",
        "ellip":  DATA_DIR / f"ellipses_{co2_label}.csv",
        "means":  DATA_DIR / f"state_means_{co2_label}.csv",
    }
    missing = [str(p) for p in files.values() if not p.exists()]
    if missing:
        print(f"[{co2_label}] Missing CSV files:")
        for p in missing:
            print(f"  {p}")
        return None
    return {k: pd.read_csv(v) for k, v in files.items()}


def trajectories(df_trajs: pd.DataFrame, label: str):
    """Edge-track trajectories that converge to the state *label*, time-sorted."""
    for tid in df_trajs.loc[df_trajs["label"] == label, "traj_id"].unique():
        yield df_trajs[df_trajs["traj_id"] == tid].sort_values("time")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    data = {}
    for co2_label, _ in SCENARIOS:
        d = load_scenario(co2_label)
        if d is None:
            print(f"\nRun plasim_export_paper_data.jl first to generate CSVs in {DATA_DIR}.")
            sys.exit(1)
        data[co2_label] = d

    fig, axes_top, axes_bottom = make_paper_figure()
    axes_bottom[1].sharex(axes_bottom[0])

    for col, (co2_label, _) in enumerate(SCENARIOS):
        d = data[co2_label]
        df_trajs, df_equil, df_ellip = d["trajs"], d["equil"], d["ellip"]
        ax_top, ax_bot = axes_top[col], axes_bottom[col]

        # ── Top: AMOC strength along the edge-track trajectories ────────────
        # Reference lines: mean AMOC strength over the full equilibrium run
        # (mean_amoc_strength_Sv in resilience_metrics.csv). The 360 ppm off
        # state has multi-centennial variability, so a short end-of-run window
        # would not be representative.
        for state in ("on", "off"):
            amoc = df_equil.loc[df_equil["state"] == state, "amoc_strength"].dropna()
            if not amoc.empty:
                plot_equilibrium_level(ax_top, float(amoc.mean()), STATE_COLORS[state])
        has_amoc = ("amoc_strength" in df_trajs.columns
                    and not df_trajs["amoc_strength"].isna().all())
        if has_amoc:
            for state in ("on", "off"):
                for sub in trajectories(df_trajs, state):
                    amoc = sub["amoc_strength"].to_numpy()
                    if np.all(np.isnan(amoc)):
                        continue
                    plot_amoc_timeseries(ax_top, sub["time"].to_numpy(), amoc,
                                         STATE_COLORS[state], lw=LW_ENSEMBLE,
                                         alpha=ALPHA_ENSEMBLE)
        else:
            ax_top.text(0.5, 0.5, "AMOC strength not available\nfor this model output",
                        ha="center", va="center", transform=ax_top.transAxes, color="gray")

        # ── Bottom: salinity-plane transients and fitted 4σ state regions ───
        for state in ("on", "off"):
            for sub in trajectories(df_trajs, state):
                plot_phase_trajectory(ax_bot, sub["x1"].to_numpy(), sub["x2"].to_numpy(),
                                      STATE_COLORS[state], lw=LW_ENSEMBLE,
                                      alpha=ALPHA_ENSEMBLE, start=False)
        for state in ("on", "off", "edge"):
            sub = df_ellip[df_ellip["state"] == state]
            if not sub.empty:
                plot_region_outline(ax_bot, sub["x"].to_numpy(), sub["y"].to_numpy(),
                                    STATE_COLORS[state])

    finish_model_figure(
        fig, axes_top, axes_bottom,
        titles=[co2_title(ppm) for _, ppm in SCENARIOS],
        xlabel=AXIS_X, ylabel=AXIS_Y,
        states=[("On state", "on"), ("Off state", "off"), ("Edge state", "edge")],
        elements=("equilibrium", ("region", "4σ state region")),
        phase_tick_step=0.2,
        time_max=TIME_MAX_YEARS,
    )

    out_path = PLOTS_DIR / "plasim_paper.png"
    save_paper_figure(fig, out_path)
    publish_paper_figure(out_path)
    print(f"Figure saved: {out_path} (+ .pdf)")
    plt.close(fig)


if __name__ == "__main__":
    main()
