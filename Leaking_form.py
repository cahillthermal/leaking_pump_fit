"""
Physics-based model for pump-probe instrument frequency response:
Silicon photodiode TIA + Sum/Diff amplifier + 1m coaxial cable (1k output) + fiber AOM acoustic delay
+ Lock-in AC coupling high-pass filter (tau_hp = 1.0 s).

Direct Complex Transfer Function:
    1) Lock-in Input AC Coupling High-Pass Filter (tau_hp = 1.0 s, f_hp = 0.159 Hz):
       H_hp(f) = (1j * 2*pi*f * tau_hp) / (1 + 1j * 2*pi*f * tau_hp)

    2) Photodiode Transimpedance Amplifier (TIA, 2nd-order complex conjugate response):
       H_tia(f) = 1 / (1 + 1j * (f / (Q * f_0)) - (f / f_0)**2)
       where f_0 is the TIA undamped natural frequency and Q is the quality factor.

    3) Sum and Difference Amplifier (1st-order low-pass pole):
       H_diff(f) = 1 / (1 + 1j * (f / f_diff))
       where f_diff is the cutoff frequency of the sum/difference op-amp stage.

    4) Coaxial Cable + Lock-in Input (1st-order RC pole):
       H_cable(f) = 1 / (1 + 1j * (f / f_cable))
       where f_cable = 1 / (2 * pi * R_out * C_total).
       For a 1 m cable (~100 pF) and lock-in input capacitance (25 pF) with R_out = 1 kohm:
       C_total = 125 pF  ->  f_cable = 1.273 MHz.

    5) Fiber AOM Acoustic Transit Delay (pure linear phase shift):
       H_delay(f) = exp(-2*pi*1j * f * tau_0)
       where tau_0 is the constant acoustic propagation delay from the transducer to optical beam.

Total complex transfer function:
    leak(f) = amplitude * H_hp(f) * H_tia(f) * H_diff(f) * H_cable(f) * H_delay(f)

Free Parameters (4 physical parameters, excluding low-f amplitude):
    f_0     : TIA natural / resonance frequency (Hz)
    Q       : TIA quality factor (dimensionless)
    f_diff  : Sum and difference amplifier cutoff frequency (Hz)
    tau_0   : AOM acoustic transit delay (s)

Use fit_leak() on raw leak-test data (f in Hz, in-phase X, out-of-phase Y),
then paste the printed parameters into Final_fitting_form.py.
"""
import numpy as np
from scipy.optimize import least_squares


def leak_model(f, amplitude, f_0, Q, f_diff, tau_0, R_out=1000.0, C_total=125e-12, tau_hp=1.0):
    """
    Complex transfer function of:
    - Lock-in input AC coupling high-pass filter (tau_hp = 1.0 s)
    - 2nd-order photodiode TIA (f_0, Q)
    - 1st-order sum and difference amplifier (f_diff)
    - 1st-order cable RC roll-off (R_out = 1k, C_total = 125 pF from 1m cable + 25pF lock-in)
    - Pure AOM acoustic transit delay (tau_0)
    Normalized to unity in the passband.
    """
    f = np.asarray(f, dtype=float)
    f_cable = 1.0 / (2.0 * np.pi * R_out * C_total)

    # 1) Lock-in AC coupling high-pass filter (1 s time constant)
    w_tau = 2.0 * np.pi * f * tau_hp
    H_hp = (1j * w_tau) / (1.0 + 1j * w_tau)

    # 2) Photodiode TIA 2nd-order response
    H_tia = 1.0 / (1.0 + 1j * (f / (Q * f_0)) - (f / f_0) ** 2)

    # 3) Sum and difference amplifier pole
    H_diff = 1.0 / (1.0 + 1j * (f / f_diff))

    # 4) 1m Cable + lock-in input RC pole
    H_cable = 1.0 / (1.0 + 1j * (f / f_cable))

    # 5) Pure AOM acoustic transit delay
    H_delay = np.exp(-2.0 * np.pi * 1j * f * tau_0)

    return amplitude * H_hp * H_tia * H_diff * H_cable * H_delay


def fit_leak(f, V_in, V_out, R_out=1000.0, C_total=125e-12, tau_hp=1.0, guess=None):
    """
    Fit the 4-parameter physics-based complex transfer function to complex data z = V_in + 1j * V_out.
    
    Parameters:
        f       : frequency array (Hz)
        V_in    : in-phase voltage (V)
        V_out   : out-of-phase voltage (V)
        R_out   : amplifier output impedance in ohms (default: 1000 ohm)
        C_total : total cable + lock-in capacitance (default: 125 pF for 1m cable + 25pF lockin)
        tau_hp  : lock-in AC coupling time constant in seconds (default: 1.0 s)
        guess   : initial guess tuple [amplitude, f_0, Q, f_diff, tau_0]
    """
    f = np.asarray(f, dtype=float)
    z = np.asarray(V_in, dtype=float) + 1j * np.asarray(V_out, dtype=float)
    abs_z = np.abs(z)

    f_cable = 1.0 / (2.0 * np.pi * R_out * C_total)

    if guess is None:
        guess = (abs_z[0] if len(abs_z) > 0 else 0.045, 1.1e6, 1.0, 5.0e5, 2.8e-7)

    def error(p):
        pred = leak_model(f, *p, R_out=R_out, C_total=C_total, tau_hp=tau_hp)
        d = (pred - z) / abs_z  # relative complex error
        return np.concatenate([d.real, d.imag])

    bounds = (
        [0.0, 1e4, 0.1, 1e4, 0.0],
        [np.inf, 1e8, 5.0, 1e8, 1e-5],
    )
    x_scale = [0.05, 1e6, 0.5, 5e5, 1e-7]
    result = least_squares(error, guess, bounds=bounds, x_scale=x_scale)
    amplitude, f_0, Q, f_diff, tau_0 = result.x
    pred = leak_model(f, *result.x, R_out=R_out, C_total=C_total, tau_hp=tau_hp)

    ratio = pred / z
    max_amp_err = np.max(np.abs(np.abs(ratio) - 1.0)) * 100.0
    max_phase_err = np.max(np.abs(np.angle(ratio))) * 1e3

    print("=== 4-Parameter Physics-Based Fit Results (with Lock-in AC Coupling) ===")
    print(f"amplitude = {amplitude:.5g} V")
    print(f"tau_hp    = {tau_hp:.2f} s  (Lock-in AC coupling high-pass, f_hp = {1.0/(2*np.pi*tau_hp):.3f} Hz)")
    print(f"f_0       = {f_0:.5g} Hz  ({f_0 / 1e3:.1f} kHz)  [TIA natural frequency]")
    print(f"Q         = {Q:.5g}  [TIA quality factor]")
    print(f"f_diff    = {f_diff:.5g} Hz  ({f_diff / 1e3:.1f} kHz)  [Sum/Diff amplifier pole]")
    print(f"f_cable   = {f_cable:.5g} Hz  ({f_cable / 1e3:.1f} kHz)  [1m cable + lock-in (R={R_out:.0f} ohm, C={C_total*1e12:.0f} pF)]")
    print(f"tau_0     = {tau_0:.5g} s   ({tau_0 * 1e6:.3f} us)  [AOM acoustic delay]")
    print(f"max amplitude error = {max_amp_err:.2f} %")
    print(f"max phase error     = {max_phase_err:.2f} mrad\n")

    return amplitude, f_0, Q, f_diff, tau_0


if __name__ == "__main__":
    import os
    from get_data_out_in_f_vsum import get_data_out_in_f_vsum
    from plot_residuals import plot_residuals

    data_file = "261211_leaking_600kHz_20Hz_center_50mV_x_20mV_1.txt"
    if os.path.exists(data_file):
        print(f"Fitting experimental data from {data_file}:")
        Vout, Vin, f, _ = get_data_out_in_f_vsum(data_file)
        plot_residuals(f, Vin, Vout, R_out=1000.0, C_total=125e-12, tau_hp=1.0, save_path="residuals_plot.png", show=False)
    else:
        f = np.logspace(3, np.log10(6e5), 300)
        amp = 3.558e-1 - 5.83e-6 * np.sqrt(f) - 4.476e-9 * f - 2.466e-10 * f ** 1.5
        ph = -5.445e-6 * f
        V_in, V_out = amp * np.cos(ph), amp * np.sin(ph)
        fit_leak(f, V_in, V_out, R_out=1000.0, C_total=125e-12, tau_hp=1.0)
