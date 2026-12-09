import os
import matplotlib.pyplot as plt
import numpy as np
from cobra.io import read_sbml_model, write_sbml_model

os.makedirs("out/hisI", exist_ok=True)

model = read_sbml_model("model/Rpom_05.xml")

atpm = model.reactions.ATPM
hisI = model.reactions.get_by_id("HISTCYCLOHYD-RXN")
ex_glc = model.reactions.get_by_id("EX_glc")
ex_ac = model.reactions.get_by_id("EX_ac")

v_glc = 5.37
v_ace = 14.95

mu_true_glc = 0.22
mu_true_ac = 0.25

atpm_range = np.arange(0, 15, 5)
hisI_range = np.linspace(0, 0.1, 20)

for atpm_v in atpm_range:
    glc_mu = np.zeros_like(hisI_range)
    ac_mu = np.zeros_like(hisI_range)
    for i, v in enumerate(hisI_range):
        with model:
            atpm.bounds = (atpm_v, atpm_v)
            hisI.bounds = (-v, v)
            with model:
                ex_glc.bounds = (-v_glc, 0)
                glc_mu[i] = model.optimize().objective_value
            with model:
                ex_ac.bounds = (-v_ace, 0)
                ac_mu[i] = model.optimize().objective_value
            

    fig, ax = plt.subplots()
    ax.plot(hisI_range, glc_mu, label="Glucose", marker="o", markersize=4)
    ax.plot(hisI_range, ac_mu, label="Acetate", marker="o", markersize=4)

    ax.hlines(mu_true_glc, xmin=hisI_range.min(), xmax=hisI_range.max(), colors="tab:blue", linestyles="--")
    ax.hlines(mu_true_ac, xmin=hisI_range.min(), xmax=hisI_range.max(), colors="tab:orange", linestyles="--")

    ax.set_title(f"Growth rates vs. hisI flux bound\nATPM={int(atpm_v)} mmol/g/hr")
    ax.set_xlabel("HisI flux bound (mmol/g/hr)")
    ax.set_ylabel("Growth rate (1/hr)")
    ax.legend()

    fig.set_size_inches(5, 3)
    fig.tight_layout()

    fig.subplots_adjust(right=0.8)
    fig.text(0.97, 0.5, rf"$\mu_{{ace}} = {mu_true_ac:.2f}$", ha="right", fontdict={"color":"tab:orange"})
    fig.text(0.97, 0.45, rf"$\mu_{{glc}} = {mu_true_glc:.2f}$", ha="right", fontdict={"color":"tab:blue"})

    fig.savefig(f"out/hisI/hisI_sweep_ATPM={atpm_v}.png")


hisI.bounds = (-0.02, 0.02)
write_sbml_model(model, "out/hisI/Rpom_hisI_0.02.xml")