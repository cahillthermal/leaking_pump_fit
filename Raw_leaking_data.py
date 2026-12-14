"""Python version of main_raw_data.m"""
import numpy as np
import matplotlib.pyplot as plt
from get_data_out_in_f_vsum import pick_data_file, get_data_out_in_f_vsum, style


plt.close("all")
plt.rcParams.update({"font.size": 16, "font.family": "Arial", "axes.linewidth": 1.5})

# %% define filenames for the data to be analyzed
FileNames_data = pick_data_file()  # a window opens: choose your .txt file

# load the arrays for the out-of-phase signal, in-phase signal, frequency
V_out_data, V_in_data, f, _ = get_data_out_in_f_vsum(FileNames_data)

V_amplitude = np.abs(V_in_data + 1j * V_out_data)
theta = np.arctan2(V_out_data, V_in_data)  # rad unit

# %% plot
fig, axs = plt.subplots(2, 2, num=14, figsize=(12, 9))

axs[0, 0].semilogx(f, V_in_data, "ko", mfc="none", markeredgewidth=1.5)
style(axs[0, 0], "In-phase (V)")

axs[0, 1].semilogx(f, V_out_data, "ko", mfc="none", markeredgewidth=1.5)
style(axs[0, 1], "Out-of-phase (V)")

axs[1, 0].semilogx(f, V_amplitude, "ko", mfc="none", markeredgewidth=1.5)
style(axs[1, 0], "Amplitude (V)")

axs[1, 1].semilogx(f, theta, "ko", mfc="none", markeredgewidth=1.5)
style(axs[1, 1], "Phase (rad)", exp_m3=False)

fig.tight_layout()
plt.show()
