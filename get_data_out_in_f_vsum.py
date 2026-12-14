"""Data loading and plotting utilities for pump-probe leaking analysis.

Reads a 4-column text file: Vin  Vout  f  V_SUM
Returns (Vout, Vin, f, V_SUM) in the standard order.
"""
import os
import sys
import numpy as np


def pick_data_file(initial_dir=None, title="Choose the data file"):
    """Open a file dialog in the folder of the script; return the chosen path."""
    import tkinter as tk
    from tkinter import filedialog

    if initial_dir is None:
        initial_dir = os.path.dirname(os.path.abspath(sys.argv[0]))

    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)  # bring the dialog to the front
    path = filedialog.askopenfilename(
        title=title,
        initialdir=initial_dir,
        filetypes=[("Text files", "*.txt"), ("All files", "*.*")],
    )
    root.destroy()
    if not path:
        sys.exit("No file selected - stopped.")
    print(f"Loaded: {path}")
    return path


def get_data_out_in_f_vsum(file_name):
    """
    Load 4-column data (Vin, Vout, f, V_SUM).
    Accepts full path or relative path, with or without '.txt' extension.
    Returns (Vout, Vin, f, V_SUM).
    """
    fname = file_name if file_name.lower().endswith(".txt") else f"{file_name}.txt"
    data = np.atleast_2d(np.loadtxt(fname, max_rows=100))  # at most 100 rows
    Vin, Vout, f, V_SUM = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
    return Vout, Vin, f, V_SUM


def style(ax, ylabel, exp_m3=True):
    """Standard axis styling with log ticks and scientific format."""
    ax.set_xticks([10, 1e2, 1e3, 1e4, 1e5])
    ax.grid(True, which="both")
    ax.autoscale(tight=True)
    ax.set_xlabel("f (Hz)")
    ax.set_ylabel(ylabel)
    if exp_m3:
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, -3))
