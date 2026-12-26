"""Draw the section 2 model as one DAG.

Run from the project root:
    conda run -n sae_analysis python docs/figures/dag.py
"""

from pathlib import Path

import daft
import matplotlib

ACCENT = "#C8442B"
GREY = "0.45"  # plates
EXACT = "0.6"  # arrows for exact relations

matplotlib.rcParams.update({
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{helvet}\usepackage{amsmath}",
    "font.family": "sans-serif",
    "font.size": 9,
    "svg.hashsalt": "dag",  # stable ids, so reruns give the same file
})

# step: name, outcome label, x position, mean parameters
STEPS = {
    "l": ("Activation", r"\ell", 2.9, {"d": "d_a", "c": "c_a"}),
    "S": ("Level", "S", 7.1, {"alpha": r"\alpha_a", "beta": r"\beta_a"}),
    "D": ("Response", r"\Delta", 11.1, {"mu": r"\mu_a"}),
}
Y_FACTOR, Y_ARMS, Y_PARAM, Y_FIXED = 2.5, 1.0, -1.6, -2.5
SPACING = 0.8


def add_step(pgm: daft.PGM, key: str) -> None:
    """Add one outcome with its factor scores and marker parameters."""
    name, symbol, x, means = STEPS[key]
    # an invisible node, because add_text cannot centre
    pgm.add_node(f"title_{key}", rf"\textbf{{{name}}}", x, 3.55, fontsize=10,
                 scale=0.4, plot_params={"ec": "none", "fc": "none"})
    pgm.add_node(key, rf"${symbol}_{{ia}}$", x, 0, observed=True)
    pgm.add_node(f"f_{key}", rf"$f_i^{{{symbol}}}$", x, Y_FACTOR,
                 plot_params={"ec": ACCENT}, label_params={"color": ACCENT})
    pgm.add_edge(f"f_{key}", key, plot_params={"ec": ACCENT, "fc": ACCENT})

    params = means | {
        f"lambda_{key}": rf"\lambda_a^{{{symbol}}}",
        f"psi_{key}": rf"\psi_a^{{{symbol}}}",
    }
    left = x - SPACING * len(params) / 2
    for j, (node, label) in enumerate(params.items()):
        pgm.add_node(node, f"${label}$", left + j * SPACING, Y_PARAM)
        pgm.add_edge(node, key)
    pgm.add_node(f"sigma_{key}", rf"$\sigma_a^{{{symbol}}}$",
                 left + len(params) * SPACING, Y_PARAM, fixed=True,
                 offset=(2, -20))
    pgm.add_edge(f"sigma_{key}", key)


def add_legend(pgm: daft.PGM, y: float) -> None:
    """Explain node styles in one row below the plates."""
    items = [
        ("observed", {"observed": True}),
        ("estimated", {}),
        ("factor scores", {"plot_params": {"ec": ACCENT}}),
        ("fixed", {"fixed": True}),
    ]
    for j, (label, style) in enumerate(items):
        x = 0.4 + 2.3 * j
        scale = 1.0 if "fixed" in style else 0.4
        pgm.add_node(f"key_{j}", "", x, y, scale=scale, **style)
        pgm.add_text(x + 0.25, y - 0.09, label, fontsize=8)
    pgm.add_text(9.0, y - 0.09,
                 r"grey arrows: exact, $u = S - \frac{1}{2}\Delta$, "
                 r"$v = S + \frac{1}{2}\Delta$", fontsize=8)


def build() -> daft.PGM:
    pgm = daft.PGM(grid_unit=1.45, node_unit=0.85, line_width=0.7)
    pgm.add_plate([-0.1, -0.6, 13.3, 3.9], position="top left",
                  label=r"patients $i$ (50; 48 with drug)", fontsize=8,
                  rect_params={"fc": "none", "ec": GREY})
    pgm.add_plate([-0.3, -3.1, 13.3, 4.7], position="bottom left",
                  label=r"markers $a = 1, \dots, 12$", fontsize=8,
                  rect_params={"fc": "none", "ec": GREY})

    pgm.add_node("p", r"$p_{ia}$", 0.6, 0, observed=True)
    for key in STEPS:
        add_step(pgm, key)
    pgm.add_edge("p", "l")
    pgm.add_edge("l", "S")

    pgm.add_node("d0", r"$d_a^0$", 1.3, Y_FIXED, fixed=True, offset=(12, -9))
    pgm.add_edge("d0", "d")

    pgm.add_node("u", r"$u_{ia}$", 8.45, Y_ARMS, observed=True)
    pgm.add_node("v", r"$v_{ia}$", 9.75, Y_ARMS, observed=True)
    for source in ("S", "D"):
        for arm in ("u", "v"):
            pgm.add_edge(source, arm, plot_params={"ec": EXACT, "fc": EXACT})
    add_legend(pgm, -3.6)
    return pgm


if __name__ == "__main__":
    out = Path(__file__).with_suffix(".svg")
    pgm = build()
    pgm.render()  # savefig alone writes a blank figure
    pgm.savefig(out, metadata={"Date": None})
