"""CLI generating Monod/Haldane batch, chemostat, and fed-batch verification outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bio_growth.models import chemostat_curve, simulate_batch, simulate_fed_batch


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default="results")
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t = np.linspace(0.0, 24.0, 120)
    batch_m = simulate_batch(t, x0=0.5, s0=20.0, mu_max=0.45, ks=1.2, y_xs=0.48)
    batch_h = simulate_batch(t, x0=0.5, s0=20.0, mu_max=0.45, ks=1.2, y_xs=0.48, ki=12.0)
    fed = simulate_fed_batch(t, v0=2.0, x0=0.5, s0=5.0, s_in=100.0, feed_rate=0.15, mu_max=0.45, ks=1.2, y_xs=0.48, v_max=5.0)
    d = np.linspace(0.01, 0.48, 200)
    chem = chemostat_curve(d, s_in=20.0, mu_max=0.45, ks=1.2, y_xs=0.48)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), dpi=180)
    axes[0].plot(t, batch_m["X"], label="Monod X", lw=2)
    axes[0].plot(t, batch_h["X"], "--", label="Haldane X (Ki=12)", lw=2)
    axes[0].plot(t, batch_m["S"], ":", label="Monod S", lw=1.6)
    axes[0].set(xlabel="Time (h)", ylabel="Conc (g/L)", title="Batch: Monod vs Haldane")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)

    axes[1].plot(t, fed["X"], label="Fed-batch X (g/L)", lw=2)
    axes[1].plot(t, fed["V"], "--", label="Volume V (L)", lw=1.8)
    axes[1].set(xlabel="Time (h)", ylabel="X (g/L) / V (L)", title="Constant-Feed Fed-Batch")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)

    axes[2].plot(d, chem["X"], label="Biomass X (g/L)", lw=1.8)
    axes[2].plot(d, chem["DX"], label="Productivity D·X (g/L/h)", lw=2)
    axes[2].axvline(float(chem["D_opt"][0]), color="#dc2626", ls="--", label=f"D_opt={float(chem['D_opt'][0]):.3f}")
    axes[2].set(xlabel="Dilution Rate D (1/h)", ylabel="Value", title="Chemostat Washout & Optimum")
    axes[2].legend(fontsize=8)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_dir / "overview.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    summary = {
        "project_id": "C-01",
        "data_origin": "deterministic_simulation",
        "batch_monod_final_X": float(batch_m["X"][-1]),
        "batch_haldane_final_X": float(batch_h["X"][-1]),
        "fed_batch_final_biomass_g": float(fed["X"][-1] * fed["V"][-1]),
        "chemostat_D_washout": float(chem["D_washout"][0]),
        "chemostat_D_opt": float(chem["D_opt"][0]),
        "max_productivity_g_L_h": float(np.max(chem["DX"])),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (out_dir / "VERIFICATION_REPORT.md").write_text(
        f"# C-01 Verification Report\n\n"
        f"- **Monod final biomass:** {summary['batch_monod_final_X']:.3f} g/L vs Haldane {summary['batch_haldane_final_X']:.3f} g/L\n"
        f"- **Chemostat washout $D_{{crit}}$:** {summary['chemostat_D_washout']:.4f} 1/h | Optimal $D_{{opt}}$: {summary['chemostat_D_opt']:.4f} 1/h\n"
        f"- **Fed-batch total biomass:** {summary['fed_batch_final_biomass_g']:.2f} g\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
