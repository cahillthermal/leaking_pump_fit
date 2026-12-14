"""
Plot amplitude and phase residuals (difference between data and model) as a function of frequency.
Log scale is used for frequency.
Includes Lock-in AC coupling high-pass filter (tau_hp = 1.0 s).
"""
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from Leaking_form import leak_model, fit_leak
from get_data_out_in_f_vsum import get_data_out_in_f_vsum, pick_data_file


def get_data(filename=None):
    """Obtain frequency, Vin, Vout from specified file, default file, or file dialog."""
    if filename is None or not os.path.exists(filename):
        default_file = "261211_leaking_600kHz_20Hz_center_50mV_x_20mV_1.txt"
        if os.path.exists(default_file):
            filename = default_file
        else:
            filename = pick_data_file(title="Choose leak data file for residual plotting")

    Vout, Vin, f, _ = get_data_out_in_f_vsum(filename)
    return f, Vin, Vout, filename


def plot_residuals(f, Vin, Vout, R_out=1000.0, C_total=125e-12, tau_hp=1.0, save_path="residuals_plot.png", show=True):
    """
    Fit model to data and plot amplitude and phase residuals vs frequency on a log scale.
    """
    amplitude, f_0, Q, f_diff, tau_0 = fit_leak(f, Vin, Vout, R_out=R_out, C_total=C_total, tau_hp=tau_hp)

    f = np.asarray(f, dtype=float)
    z_data = np.asarray(Vin, dtype=float) + 1j * np.asarray(Vout, dtype=float)
    z_model = leak_model(f, amplitude, f_0, Q, f_diff, tau_0, R_out=R_out, C_total=C_total, tau_hp=tau_hp)

    # 1. Amplitude calculations
    amp_data = np.abs(z_data)
    amp_model = np.abs(z_model)
    amp_residual_mV = (amp_data - amp_model) * 1e3            # absolute difference (mV)
    amp_residual_percent = ((amp_data - amp_model) / amp_data) * 100.0  # relative error (%)

    # 2. Phase calculations
    phase_residual_mrad = np.angle(z_data / z_model) * 1e3    # difference in mrad

    # Plot styling
    plt.rcParams.update({"font.size": 14, "font.family": "Arial", "axes.linewidth": 1.5})
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    # --- Top Panel: Amplitude Residual ---
    color_amp = "tab:blue"
    ax1.semilogx(f, amp_residual_mV, "o-", color=color_amp, lw=1.5, markersize=5,
                 label=r"$|V_{\rm data}| - |V_{\rm model}|$ (mV)")
    ax1.axhline(0, color="gray", linestyle="--", alpha=0.7)
    ax1.set_ylabel(r"Amplitude Residual (mV)", color=color_amp)
    ax1.tick_params(axis="y", labelcolor=color_amp)
    ax1.grid(True, which="both", linestyle=":", alpha=0.6)

    # Secondary y-axis for percentage error
    ax1_twin = ax1.twinx()
    color_pct = "tab:cyan"
    ax1_twin.semilogx(f, amp_residual_percent, "s--", color=color_pct, lw=1.2, markersize=4, alpha=0.7,
                      label=r"Relative Error (%)")
    ax1_twin.set_ylabel(r"Relative Error (%)", color="navy")
    ax1_twin.tick_params(axis="y", labelcolor="navy")

    ax1.set_title(rf"Residuals: Data $-$ Model ($f_0={f_0/1e6:.2f}\,$MHz, $Q={Q:.2f}$, $f_{{\rm diff}}={f_diff/1e3:.0f}\,$kHz, $\tau_0={tau_0*1e6:.3f}\,\mu$s, $\tau_{{\rm hp}}={tau_hp:.1f}\,$s)",
                  fontsize=13)

    # Combine legends for top panel
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax1_twin.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper right")

    # --- Bottom Panel: Phase Residual ---
    color_ph = "tab:red"
    ax2.semilogx(f, phase_residual_mrad, "o-", color=color_ph, lw=1.5, markersize=5,
                 label=r"$\theta_{\rm data} - \theta_{\rm model}$ (mrad)")
    ax2.axhline(0, color="gray", linestyle="--", alpha=0.7)
    ax2.set_xlabel("Frequency $f$ (Hz)")
    ax2.set_ylabel(r"Phase Residual (mrad)", color=color_ph)
    ax2.tick_params(axis="y", labelcolor=color_ph)
    ax2.grid(True, which="both", linestyle=":", alpha=0.6)
    ax2.legend(loc="upper right")

    fig.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        print(f"Residual plot successfully saved to: {save_path}")

    if show:
        plt.show()

    return fig, (ax1, ax2)


if __name__ == "__main__":
    filepath = sys.argv[1] if len(sys.argv) > 1 else None
    f, Vin, Vout, fname = get_data(filepath)
    print(f"Loaded: {fname} ({len(f)} points)")
    save_file = "residuals_plot.png"
    plot_residuals(f, Vin, Vout, R_out=1000.0, C_total=125e-12, tau_hp=1.0, save_path=save_file, show=False)
