# Pump-Probe Modulator and Detector Frequency Response Correction

This repository implements a physics-based complex transfer function model used to correct pump-probe lock-in measurement data for the frequency response of a fiber-based acousto-optic modulator (AOM), silicon photodiode detector, sum/difference amplifier, coaxial cable, and lock-in amplifier input stage.

Instead of separating the correction into heuristic amplitude roll-off and polynomial phase adjustments, the frequency response is constructed directly as an analytic complex transfer function:

$$H_{\text{total}}(f) = A_0 \cdot H_{\text{hp}}(f) \cdot H_{\text{tia}}(f) \cdot H_{\text{diff}}(f) \cdot H_{\text{cable}}(f) \cdot H_{\text{delay}}(f)$$

---

## 1. Physical Model Formulation

The system response across frequency $f$ consists of five physical stages:

### 1.1 Lock-in AC Coupling High-Pass Filter ($H_{\text{hp}}$)
The lock-in amplifier input is AC coupled with a $\tau_{\text{hp}} = 1.0\text{ s}$ time constant ($f_{\text{hp}} = \frac{1}{2\pi \tau_{\text{hp}}} \approx 0.159\text{ Hz}$):
$$H_{\text{hp}}(f) = \frac{j 2\pi f \tau_{\text{hp}}}{1 + j 2\pi f \tau_{\text{hp}}} = \frac{1}{1 - \frac{j}{2\pi f \tau_{\text{hp}}}}$$
At frequencies below $100\text{ Hz}$, this introduces a slight positive phase lead ($\Delta\theta \approx +\frac{1}{2\pi f \tau_{\text{hp}}} \approx +6.4\text{ mrad}$ at $25\text{ Hz}$) that accounts for the low-frequency phase behavior.

### 1.2 Photodiode Transimpedance Amplifier ($H_{\text{tia}}$)
A $10\text{ mm}^2$ silicon photodiode ($C_d \approx 70 - 100\text{ pF}$) operating into a $10\text{ k}\Omega$ transimpedance amplifier (TIA) creates a canonical 2nd-order complex conjugate response:
$$H_{\text{tia}}(f) = \frac{1}{1 + j \frac{f}{Q f_0} - \left(\frac{f}{f_0}\right)^2}$$
- **$f_0$**: Undamped natural resonance frequency ($\approx 1.13\text{ MHz}$).
- **$Q$**: Quality factor ($\approx 1.02$), set by the interaction of photodiode capacitance and amplifier feedback capacitance ($C_f \approx 5 - 8\text{ pF}$).

### 1.3 Sum and Difference Amplifier ($H_{\text{diff}}$)
The photodiode amplifier includes an onboard sum/difference amplifier stage that introduces a 1st-order low-pass pole:
$$H_{\text{diff}}(f) = \frac{1}{1 + j \frac{f}{f_{\text{diff}}}}$$
- **$f_{\text{diff}}$**: Cutoff frequency ($\approx 517\text{ kHz}$).

### 1.4 Coaxial Cable and Lock-in Input RC Filter ($H_{\text{cable}}$)
The photodiode amplifier has an output impedance of $R_{\text{out}} = 1000\,\Omega$. Driving an approximately $1\text{ m}$ coaxial cable ($C_{\text{cable}} \approx 100\text{ pF}$) connected to the lock-in input ($C_{\text{lockin}} = 25\text{ pF}$) forms an RC low-pass filter:
$$H_{\text{cable}}(f) = \frac{1}{1 + j \frac{f}{f_{\text{cable}}}}$$
$$C_{\text{total}} = C_{\text{cable}} + C_{\text{lockin}} = 125\text{ pF} \implies f_{\text{cable}} = \frac{1}{2\pi R_{\text{out}} C_{\text{total}}} \approx 1273.2\text{ kHz}$$
This pole is fixed directly by the physical dimensions of the experimental setup.

### 1.5 Fiber AOM Acoustic Transit Delay ($H_{\text{delay}}$)
A fiber-based acousto-optic modulator with a fast rise time ($t_r \approx 50\text{ ns}$) has an intrinsic modulation bandwidth of $\sim 7\text{ MHz}$, remaining essentially flat over the $20\text{ Hz} - 600\text{ kHz}$ measurement range. The acoustic shear wave traveling from the piezoelectric transducer to the optical beam waist inside the crystal introduces a pure constant acoustic propagation delay $\tau_0$:
$$H_{\text{delay}}(f) = \exp\left(-2\pi j f \tau_0\right)$$
- **$\tau_0$**: Acoustic transit delay ($\approx 0.285\text{ }\mu\text{s}$).

---

## 2. Summary of Free Parameters

Excluding the low-frequency amplitude scaling factor $A_0$ (which normalizes out during data correction), the model contains **4 free parameters**:

| Parameter | Symbol | Fitted Value | Physical Description |
| :--- | :--- | :--- | :--- |
| TIA Natural Frequency | $f_0$ | $1.130 \times 10^6\text{ Hz}$ | Photodiode capacitance + op-amp GBW resonance |
| TIA Quality Factor | $Q$ | $1.0236$ | Circuit damping / bandwidth peaking factor |
| Sum/Diff Cutoff | $f_{\text{diff}}$ | $5.166 \times 10^5\text{ Hz}$ | Sum and difference amplifier pole |
| AOM Acoustic Delay | $\tau_0$ | $2.849 \times 10^{-7}\text{ s}$ | Acoustic wave travel time ($0.285\text{ }\mu\text{s}$) |

**Fixed Setup Parameters**:
- Lock-in AC coupling time constant: $\tau_{\text{hp}} = 1.0\text{ s}$ ($f_{\text{hp}} = 0.159\text{ Hz}$)
- Amplifier output impedance: $R_{\text{out}} = 1000\,\Omega$
- Cable + lock-in capacitance: $C_{\text{total}} = 125\text{ pF}$ ($f_{\text{cable}} = 1273.2\text{ kHz}$)

---

## 3. Repository File Structure

- [`Leaking_form.py`](Leaking_form.py): Core model definition [`leak_model()`](Leaking_form.py:44) and nonlinear least-squares fitting routine [`fit_leak()`](Leaking_form.py:68). When run directly, invokes [`plot_residuals()`](plot_residuals.py:27).
- [`plot_residuals.py`](plot_residuals.py): Defines [`plot_residuals()`](plot_residuals.py:27), evaluates the amplitude and phase residuals ($V_{\text{data}} - V_{\text{model}}$) on a logarithmic frequency scale, and outputs [`residuals_plot.png`](residuals_plot.png).
- [`get_data_out_in_f_vsum.py`](get_data_out_in_f_vsum.py): Centralized utility module defining [`pick_data_file()`](get_data_out_in_f_vsum.py:12), [`get_data_out_in_f_vsum()`](get_data_out_in_f_vsum.py:34), and [`style()`](get_data_out_in_f_vsum.py:45) used across all scripts.
- [`Final_fitting_form.py`](Final_fitting_form.py): Applies the fitted complex transfer function to experimental pump-probe measurement files via complex deconvolution:
  ```python
  Vcorrected_complex = Vcomplex_data / complex_leaking
  ```
- [`Raw_leaking_data.py`](Raw_leaking_data.py): Inspection utility to plot uncorrected raw 4-quadrant data ($V_{\text{in}}$, $V_{\text{out}}$, amplitude, phase).

---

## 4. How to Produce a Fit for a New Leaking Pump Dataset

Follow these steps whenever a new leak-calibration dataset is collected:

### Step 1: Prepare the Data File
Ensure the data file is a text file with 4 whitespace- or tab-delimited columns:
```
Column 1: V_in      (in-phase voltage, X, in Volts)
Column 2: V_out     (out-of-phase voltage, Y, in Volts)
Column 3: f         (modulation frequency, in Hz)
Column 4: V_SUM     (DC or sum monitor voltage, in Volts)
```

### Step 2: Run the Fit
Run the fitting script pointing to your new data file:
```bash
python plot_residuals.py path/to/your_new_data.txt
```
*(If no file path is passed as a command-line argument, a file dialog will open automatically to select the text file).*

The script will execute the nonlinear least-squares fit and print the optimized parameters to the terminal:
```text
=== 4-Parameter Physics-Based Fit Results (with Lock-in AC Coupling) ===
amplitude = 0.045392 V
tau_hp    = 1.00 s  (Lock-in AC coupling high-pass, f_hp = 0.159 Hz)
f_0       = 1.13e+06 Hz  (1130.0 kHz)  [TIA natural frequency]
Q         = 1.0236  [TIA quality factor]
f_diff    = 5.1659e+05 Hz  (516.6 kHz)  [Sum/Diff amplifier pole]
f_cable   = 1.2732e+06 Hz  (1273.2 kHz)  [1m cable + lock-in (R=1000 ohm, C=125 pF)]
tau_0     = 2.8489e-07 s   (0.285 us)  [AOM acoustic delay]
max amplitude error = 0.84 %
max phase error     = 6.02 mrad
```

### Step 3: Inspect the Residual Plot
Check the generated [`residuals_plot.png`](residuals_plot.png):
- **Top Panel**: Amplitude residual $|V_{\text{data}}| - |V_{\text{model}}|$ (in mV) and relative error (%). Max error should remain below $1\%$.
- **Bottom Panel**: Phase residual $\theta_{\text{data}} - \theta_{\text{model}}$ (in mrad). Max error should remain within $\pm 6\text{ mrad}$.

### Step 4: Update the Correction Code
Copy the printed parameters into the correction block of [`Final_fitting_form.py:53-73`](Final_fitting_form.py:53):
```python
# Updated parameters from fit:
f_0       = 1.1301e+06   # Hz
Q         = 1.0235
f_diff    = 5.1663e+05   # Hz
tau_0     = 2.8490e-07   # s

# Physical setup constants (adjust if cable length or lock-in changes):
tau_hp    = 1.0          # s
R_out     = 1000.0       # ohm
C_cable   = 100e-12      # F (100 pF/m)
C_lockin  = 25e-12       # F
```

### Step 5: Process Experimental Data
Run [`Final_fitting_form.py`](Final_fitting_form.py):
```bash
python Final_fitting_form.py
```
Select the pump-probe experimental data file in the file dialog. The script deconvolves the complex instrument response in one step and displays the 4-panel corrected response ($V_{\text{in}}$, $V_{\text{out}}$, amplitude, and phase).
