"""Small shared plotting helpers for graphs/."""

from __future__ import annotations

from pathlib import Path

from PIL import Image

import matplotlib.pyplot as plt

OUTPUT_DIR = Path(__file__).resolve().parent / "outputs"


def save_gif(frames: list[Image.Image], filename: str, duration_ms: int = 650) -> Path:
    """Save a compressed, looping GIF in graphs/outputs/."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUTPUT_DIR / filename
    palettised = [
        f.quantize(colors=64, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
        for f in frames
    ]
    palettised[0].save(
        out_path,
        save_all=True,
        append_images=palettised[1:],
        duration=duration_ms,
        loop=0,
        optimize=True,
    )
    return out_path

def apply_plot_style() -> None:
    """Apply clean, consistent matplotlib defaults for README figures."""
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "legend.fontsize": 9,
            "savefig.dpi": 200,
        }
    )


def save_figure(fig: plt.Figure, filename: str) -> Path:
    """Save a figure into graphs/outputs/ and close it cleanly."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUTPUT_DIR / filename
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path