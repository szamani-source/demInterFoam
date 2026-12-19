"""Journal figure style for the paper series (matplotlib).

Single column 90 mm, double column 190 mm (Elsevier). Serif text (STIX, matches
Times in elsarticle), 8 pt, thin axes, recessive grid. Categorical colours in a
fixed order (validated palette, light surface); reference data in neutral grey/black.
save(fig, name) writes name.pdf (vector, for LaTeX) and name.png (300 dpi).
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

MM = 1 / 25.4
SINGLE = 90 * MM
DOUBLE = 190 * MM

C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
REF = '#222222'   # theory / experiment / reference
GRID = '#e3e3e3'

mpl.rcParams.update({
    'font.family': 'serif', 'font.serif': ['STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5,
    'lines.linewidth': 1.2, 'lines.markersize': 4,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.4,
    'legend.frameon': False, 'legend.handlelength': 1.8,
    'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
    'axes.prop_cycle': mpl.cycler(color=C),
})


def fig(width=SINGLE, aspect=0.75, ncols=1, nrows=1, **kw):
    return plt.subplots(nrows, ncols, figsize=(width, width * aspect), **kw)


def panel(ax, letter):
    ax.set_title(f'({letter})', loc='left', fontsize=8, pad=3)


def save(f, name):
    f.savefig(name + '.pdf')
    f.savefig(name + '.png')
    plt.close(f)
