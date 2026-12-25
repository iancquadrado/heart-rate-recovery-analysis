"""Rebuild the README plot and an offline explorer from benchmark output."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from .benchmark import grid
from .sensitivity import run as sensitivity
from .pairplot import plot
from .signal import simulate
from .models import fit, curve


def readfile(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def explorer_data(folder):
    meta = json.loads((folder/"run.json").read_text())
    rows = readfile(folder/"summary.csv")
    index = {(r["scenario"], float(r["tau"]), r["model"]): r for r in rows}
    fields = ("tau_mean_s", "tau_mae_s", "within10_pct", "tau_p025_s", "tau_p975_s",
              "iid_intervals_n", "iid_covered_n", "iid_coverage_pct", "delay_lower_n",
              "hr_inf_lower_n", "at_bound_n", "median_abs_corr", "hrr60_n", "hrr60_bias_bpm", "failed")
    output = {"meta":meta, "cases":{}}
    for label, case in grid():
        t, y = simulate(case, meta["seed"])
        key = f"{int(case.tau)}|{label}"
        entry = dict(t=t.astype(int).tolist(), y=y.round(3).tolist(), duration=case.duration)
        for model in ("mono", "delayed"):
            row = index[label, case.tau, model]
            summary = {f: round(float(row[f]), 5) if row.get(f) else None for f in fields}
            p, stats = fit(t, y, model)
            entry[model] = dict(**summary, params=p.round(6).tolist(),
                                rmse=round(stats["rmse_bpm"], 4))
        output["cases"][key] = entry
    output["two"] = readfile(folder/"two_rate_summary.csv")
    output["changes"] = readfile(folder/"hrr60_comparison.csv")
    return output


def figure(data, path):
    navy, muted, teal, coral, gray = "#122D42", "#496279", "#00786A", "#C84C29", "#DEE7ED"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":navy,
                         "axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted})
    fig = plt.figure(figsize=(11.6, 6.1), facecolor="white")
    fig.text(.065,.924,"How much does a 5 s delay change the fitted recovery time?",size=18,weight="bold")
    n, seed = data["meta"]["repeats"], data["meta"]["seed"]
    fig.text(.065,.865,f"Synthetic signal   /   True τ = 45 s   /   175 → 90 bpm   /   1 Hz   /   Noise SD = 2 bpm",color=muted,size=11)
    ax = fig.add_axes([.072,.235,.415,.47])
    right = fig.add_axes([.586,.235,.37,.47])
    for a in (ax,right):
        a.spines[:].set_visible(False)
        a.tick_params(length=0, pad=6)
        a.grid(axis="y", color=gray, lw=.8, zorder=0)
        a.set_axisbelow(True)
    fig.text(.065,.78,"A   One simulated recovery",weight="bold",size=13)
    fig.text(.568,.78,f"B   Mean absolute error across {n} trials",weight="bold",size=13)
    obs=data["cases"]["45|window-120-lag-5"]
    t=np.array(obs["t"])
    x=np.linspace(0,120,601)
    ax.scatter(t,obs["y"],s=11,color="#8298A9",alpha=.75, label="Observed")
    ax.plot(x,90+85*np.exp(-x/45),color=navy,ls=(0,(4,3)),lw=1.7,label="True curve")
    ax.set(xlim=(0,120), ylim=(87,190),xticks=[0,30,60,90,120],yticks=[100,120,140,160,180],
           ylabel="Heart rate (bpm)", xlabel="Time since exercise ended (s)")
    durations=[30,60,90,120,180,300]
    positions=np.arange(len(durations))
    for m, color, name, offset in [("mono",coral,"Simple",-0.18),("delayed",teal,"With delay",0.18)]:
        ax.plot(x,curve(x,obs[m]["params"],m),color=color,lw=2.1,label=name)
        values=[data["cases"][f"45|window-{d}-lag-5"][m]["tau_mae_s"] for d in durations]
        bars=right.bar(positions+offset,values,width=.34,color=color,label=name,zorder=3)
        right.bar_label(bars,fmt="%.1f",fontsize=8.5,padding=3,color=color)
    right.set(xticks=positions,xticklabels=durations,xlabel="Recording window (s)",ylabel="Absolute error in τ (s)")
    right.set_ylim(0,max(1,right.get_ylim()[1])*1.08)
    fig.legend(*ax.get_legend_handles_labels(),loc="lower center",bbox_to_anchor=(.5,.065),frameon=False,ncol=4)
    fig.text(.5,.032,f"Panel A uses seed {seed} and a 120 s window. Both models estimate the amplitude and asymptote. No participant data.",ha="center",color=muted,size=9)
    fig.savefig(path,dpi=160)
    plt.close(fig)


def render(folder):
    sensitivity(folder)
    plot(folder)
    data = explorer_data(folder)
    template = Path(__file__).with_name("explorer_template.txt").read_text(encoding="utf-8")
    page = template.replace("__DATA__",json.dumps(data, allow_nan=False, separators=(",",":")))
    (folder/"explorer.html").write_text(page, encoding="utf-8")
    figure(data, folder/"recovery.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run"))
    render(parser.parse_args().out)
