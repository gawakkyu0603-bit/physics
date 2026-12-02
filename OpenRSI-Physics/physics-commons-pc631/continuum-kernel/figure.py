"""Generate the continuum-kernel figure from residue-class Hurwitz zeta sums."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import zeta


def cosine_values(denominator):
    """C(k/D) on one full period with denominator D."""
    period = 2 * denominator
    residues = np.arange(1, period + 1)
    angles = np.pi * np.outer(np.arange(period), residues) / denominator
    return (np.cos(angles) @ zeta(1.5, residues / period)
            / (np.pi * period)**1.5)


def kernel_grid(denominator):
    c = cosine_values(denominator)
    period = len(c)
    k = np.arange(denominator + 1)
    even = 2**-1.5 * c[(2*k) % period]
    odd = c[k] - even
    return (c[(k[:, None] - k) % period] + c[(k[:, None] + k) % period]
            - 2*even[:, None] - 2*even[None, :] + 2*even[0]
            - 2*np.outer(odd, odd)/odd[0])


def draw():
    denominator = 96
    nodes = np.arange(denominator + 1)/denominator
    grid = kernel_grid(denominator)
    assert np.max(np.abs(grid[0])) < 2e-13
    assert abs(grid[denominator//2, denominator//2] - .857804703723) < 1e-10
    plt.rcParams.update({'font.size': 10, 'pdf.fonttype': 42})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8, 3.55),
                                  layout='constrained')
    surface = ax1.pcolormesh(nodes, nodes, grid, shading='nearest',
                            rasterized=True, cmap='viridis', vmin=0)
    ax1.set(xlim=(0, 1), ylim=(0, 1), xlabel=r'$x$', ylabel=r'$y$',
            aspect='equal', title='Green kernel')
    fig.colorbar(surface, ax=ax1, shrink=.87, label=r'$G(x,y)$')

    for y, color, style in ((.25, '#147483', '-'), (.5, '#7d3b78', '--')):
        ax2.plot(nodes, grid[round(y*denominator)], color=color,
                 linestyle=style, linewidth=2, label=fr'$y={y:g}$')
    ax2.set(xlim=(0, 1), ylim=(0, .95), xlabel=r'$x$',
            ylabel=r'$G(x,y)$', title='Sections at fixed $y$')
    ax2.spines[['right', 'top']].set_visible(False)
    ax2.grid(axis='y', color='.88', linewidth=.7)
    ax2.legend(frameon=False)
    out = Path(__file__).resolve().parent
    fig.savefig(out/'kernel-figure.png', dpi=180)
    fig.savefig(out/'kernel-figure.pdf', metadata={'Title': 'The constrained cosine Green kernel'})
    plt.close(fig)


if __name__ == '__main__':
    draw()
