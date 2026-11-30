"""Shared constants and plot style for the pi-energy experiments."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import constants as K

FIG_DIR = Path(__file__).resolve().parent.parent / "figures"
FIG_DIR.mkdir(exist_ok=True)

# CODATA values (scipy.constants)
h = K.h
hbar = K.hbar
c = K.c
e = K.e
m_e = K.m_e
m_p = K.m_p
eps0 = K.epsilon_0
mu0 = K.mu_0
k_B = K.k
sigma_SB = K.Stefan_Boltzmann
mu_B = K.physical_constants["Bohr magneton"][0]
mu_e_measured = abs(K.physical_constants["electron mag. mom."][0])
g_e_measured = abs(K.physical_constants["electron g factor"][0])
alpha = K.fine_structure

# Palette (validated reference palette, light mode)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"


def style():
    plt.rcParams.update({
        "figure.facecolor": "#ffffff",
        "axes.facecolor": "#ffffff",
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "text.color": INK,
        "lines.linewidth": 1.6,
        "font.family": "sans-serif",
    })


def save(fig, name):
    path = FIG_DIR / name
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure -> {path}")
    return path
