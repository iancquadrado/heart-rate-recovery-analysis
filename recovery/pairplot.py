"""Show the same synthetic recordings under two different fitting windows."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt


def plot(folder: Path, filename="two_rate.png", *, pt=False):
    with (folder/"two_rate_trials.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    def lang(en, br):
        return br if pt else en
    def fmt(x):
        return (f"{x:.2f}".replace(".", ",") if pt else f"{x:.2f}")+" s"

    navy, gray, green, brick = "#102E44", "#4C6175", "#007468", "#B34A28"
    fig = plt.figure(figsize=(11.6, 5.85), facecolor="white")
    title = lang("The same recovery yields different estimates", "A mesma recuperação gera estimativas diferentes")
    fig.text(.05,.905,title,color=navy,fontsize=19,weight="bold")
    fig.text(.05,.843,lang("Two-component signal   /   55% at 18 s and 45% at 105 s   /   Noise SD 2 bpm",
                           "Sinal com duas componentes   /   55% com 18 s e 45% com 105 s   /   Ruído com DP de 2 bpm"),
             color=gray,fontsize=11)
    for i, (lag,model,key,ticks,limits,color) in enumerate([
        (0,"mono","tau_hat_s",[20,30,40,50],(19,53),green),
        (5,"delayed","delay_hat_s",[0,1,2,3,4,5],(-.35,5.6),brick)]):
        block = [r for r in rows if int(r["delay_s"])==lag and r["model"]==model]
        by_win = [{int(r["seed"]):float(r[key]) for r in block if int(r["window_s"])==w} for w in (120,300)]
        assert by_win[0].keys() == by_win[1].keys()
        data = np.array([[d[s] for d in by_win] for s in sorted(by_win[0])])
        x0 = .05 + i*.49
        head = [lang("A   Fitted τ","A   τ ajustado"),lang("B   Estimated delay","B   Atraso estimado")][i]
        sub = [lang("Simple exponential fit, no added delay","Modelo simples, sem atraso inserido"),
               lang("Delayed exponential fit, 5 s added delay","Modelo com atraso, 5 s de atraso inserido")][i]
        fig.text(x0,.743,head,fontsize=14,weight="bold",color=navy)
        fig.text(x0,.695,sub,fontsize=10.5,color=gray)
        ax=fig.add_axes([x0+.033,.218,.377,.43])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,labelsize=10,colors=gray)
        ax.set(xlim=(-.52,1.52),ylim=limits,xticks=[0,1],xticklabels=["120 s","300 s"],yticks=ticks)
        ax.grid(axis="y",color="#e3ebf0")
        ax.set_axisbelow(True)
        if lag:
            ax.axhline(5,color=navy,linestyle=(0,(4,3)),lw=1.3)
            ax.text(1.5,5.10,lang("True delay","Atraso real"),ha="right",va="bottom",fontsize=9,color=navy)
        ax.plot([0,1],data.T,color=color,alpha=max(.03,min(1,6/len(data))),lw=.85)
        av=data.mean(axis=0)
        ax.plot([0,1],av,color=color,marker="o",ms=9,lw=2.9,markeredgecolor="white",zorder=4)
        for x,y,align,offset in [(0,av[0],"right",-.07),(1,av[1],"left",.07)]:
            ax.text(x+offset,y,fmt(y),ha=align,va="center",fontsize=12,weight="bold",color=color)
    fig.text(.5,.115,lang("Recording window","Duração do registro"),ha="center",fontsize=11,color=navy)
    fig.text(.5,.043,lang(f"Each thin line connects two fits of one recording. Bold lines show the means of {len(data)} simulations per condition.",
                           f"Cada linha fina liga dois ajustes do mesmo registro. As linhas grossas mostram as médias de {len(data)} simulações por condição."),
             fontsize=10,ha="center",color=gray)
    fig.savefig(folder/filename,dpi=155)
    plt.close(fig)
