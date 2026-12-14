"""Python version of main_leaking_ver2.m
Physics-based complex transfer function correction for pump-probe measurement.

Physical Stages:
    1) Lock-in Input AC Coupling High-Pass Filter (tau_hp = 1.0 s, f_hp = 0.159 Hz):
       H_hp(f) = (1j * 2*pi*f * tau_hp) / (1 + 1j * 2*pi*f * tau_hp)

    2) Photodiode Transimpedance Amplifier (2nd-order complex conjugate response):
       H_tia(f) = 1 / (1 + 1j * (f / (Q * f_0)) - (f / f_0)**2)
       Parameters: f_0 (natural frequency = 1130.1 kHz), Q (quality factor = 1.0235)

    3) Sum and Difference Amplifier (1st-order low-pass pole):
       H_diff(f) = 1 / (1 + 1j * (f / f_diff))
       Parameter: f_diff = 516.6 kHz

    4) 1m Coaxial Cable + Lock-in Input (1st-order RC pole with R_out = 1 kohm):
       H_cable(f) = 1 / (1 + 1j * (f / f_cable))
       where C_total = C_cable (100 pF) + C_lockin (25 pF) = 125 pF
       f_cable = 1 / (2 * pi * 1000 ohm * 125 pF) = 1273.2 kHz

    5) Acousto-Optic Modulator (AOM) Acoustic Transit Delay:
       H_delay(f) = exp(-2*pi*1j * f * (tau_0 + tau_shift))
       Parameter: tau_0 = 0.285 us (pure acoustic delay from transducer to optical beam)

Direct Complex Correction:
    complex_leaking(f) = H_hp(f) * H_tia(f) * H_diff(f) * H_cable(f) * H_delay(f)
    corrected_signal = measured_signal / complex_leaking(f)
"""
import numpy as np
import matplotlib.pyplot as plt
from get_data_out_in_f_vsum import pick_data_file, get_data_out_in_f_vsum, style


plt.close("all")
plt.rcParams.update({"font.size": 16, "font.family": "Arial", "axes.linewidth": 1.5})

FileNames_data = pick_data_file()  # a window opens: choose your .txt file
V_out_data, V_in_data, f, _ = get_data_out_in_f_vsum(FileNames_data)

# %% ===================== leaking correction =====================
# 4 physical parameters fitted from fit_leak() in Leaking_form.py:
f_0         = 1.1301e+06   # Hz, TIA natural frequency (1130.1 kHz)
Q           = 1.0235       # TIA quality factor
f_diff      = 5.1663e+05   # Hz, sum/diff amplifier cutoff frequency (516.6 kHz)
tau_0       = 2.8490e-07   # s,  AOM acoustic transit delay (0.285 us)
tau_shift   = 0.0          # s,  extra delay adjustment (manual tweak if needed)

# Physical setup parameters:
tau_hp      = 1.0          # s,   lock-in amplifier AC coupling time constant (f_hp = 0.159 Hz)
R_out       = 1000.0       # ohm, photodiode amplifier output impedance (1 kohm)
C_cable     = 100e-12      # F,   1m coaxial cable capacitance (~100 pF)
C_lockin    = 25e-12       # F,   lock-in amplifier input capacitance (25 pF)
f_cable     = 1.0 / (2.0 * np.pi * R_out * (C_cable + C_lockin))  # 1273.2 kHz

# 1) Lock-in AC coupling high-pass filter (1s time constant)
w_tau = 2.0 * np.pi * f * tau_hp
H_hp = (1j * w_tau) / (1.0 + 1j * w_tau)

# 2) Photodiode TIA 2nd-order response
H_tia = 1.0 / (1.0 + 1j * (f / (Q * f_0)) - (f / f_0) ** 2)

# 3) Sum and difference amplifier 1st-order pole
H_diff = 1.0 / (1.0 + 1j * (f / f_diff))

# 4) 1m Coaxial cable + lock-in input RC pole
H_cable = 1.0 / (1.0 + 1j * (f / f_cable))

# 5) Pure acoustic transit delay through the AOM
H_delay = np.exp(-2.0 * np.pi * 1j * f * (tau_0 + tau_shift))

# Combined normalized complex transfer function directly created from physics:
complex_leaking = H_hp * H_tia * H_diff * H_cable * H_delay

Vcomplex_data = V_in_data + 1j * V_out_data
Vcorrected_complex = Vcomplex_data / complex_leaking
Vcorrected_in = np.real(Vcorrected_complex)
Vcorrected_out = np.imag(Vcorrected_complex)
V_amplitude = np.abs(Vcorrected_complex)
theta_corrected = np.angle(Vcorrected_complex)


# %% ============================ plot ============================
fig, axs = plt.subplots(2, 2, num=14, figsize=(12, 9))
panels = [(axs[0, 0], Vcorrected_in, "Corrected in-phase (V)", True),
          (axs[0, 1], Vcorrected_out, "Corrected out-of-phase (V)", True),
          (axs[1, 0], V_amplitude, "Corrected amplitude (V)", True),
          (axs[1, 1], theta_corrected, "Corrected phase (rad)", False)]
for ax, y, ylabel, exp_m3 in panels:
    ax.semilogx(f, y, "ko", mfc="none", markeredgewidth=1.5)
    style(ax, ylabel, exp_m3)

fig.tight_layout()
plt.show()
