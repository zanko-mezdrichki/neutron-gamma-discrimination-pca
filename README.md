# Neutron-Photon Pulse Shape Discrimination (PSD) & PCA Analysis

This repository contains Octave scripts for particle discrimination (neutron vs. photon) based on pulse shape analysis, time-gate optimization, misclassification error estimation, and Principal Component Analysis (PCA) for signal compression and gate-free classification.

## Repository Structure

* `project_complete_version.m` — Script with detailed comments explaining every step of the mathematical and physical reasoning.
* `project_functions_version.m` — Version with user-defined functions and without comments for better readability.
* `signals.txt` — Input dataset matrix where each row represents a signal (101 time samples over a $2000\text{ ns}$ window, $\Delta t = 20\text{ ns}$).

## Methodology & Workflow

### 1. Charge Integration & Pulse Shape Discrimination (PSD)
* Computes total charge ($x$) and delayed tail charge ($y$) via trapezoidal numerical integration over prompt and delayed time gates.
* Evaluates the discrimination parameter $f = y / x$ to separate slow-decaying neutron pulses from fast-decaying photon pulses.

### 2. Intermediate Gate Optimization
* Sweeps the intermediate time gate across $[500, 1000]\text{ ns}$ (in steps of $20\text{ ns}$) while keeping start ($180\text{ ns}$) and end ($1880\text{ ns}$) gates fixed.
* Maximizes a custom figure-of-merit score based on peak separation and Full Width at Half Maximum (FWHM):
  $$\text{Score} = \frac{|\mu_2 - \mu_1|}{\text{FWHM}_1 + \text{FWHM}_2 + \Delta_{\text{bin}}}$$

### 3. Misclassification Probability ($P_w$)
Estimates the probability of wrong particle identification ($P_w$) at the valley threshold ($f_{\text{threshold}}$) between the two peaks using two methods:
1. **Bin-counting approach:** Ratio of events around the local minimum to total events between the two peaks.
2. **Gaussian approximation:** Fits Gaussian distributions ($\sigma = \text{FWHM} / 2.355$) to both peaks and integrates the overlapping tails beyond $f_{\text{threshold}}$.

### 4. Principal Component Analysis (PCA)
* **Signal Compression:** Projects waveforms onto the top $p$ eigenvectors ($p \in [1, 101]$) to evaluate waveform reconstruction error, retained variance ($I_{\text{ratio}}$), and the impact of compression on $P_w$.
* **Gate-Free Discrimination:** Normalizes pulses by their total energy ($x_{\text{best}}$) so signals differ only in shape, demonstrating that the first principal component ($P_1$) separates neutrons and photons without requiring time gates.

### 5. Results
All generated charts can be viewed in the 'results' folder.

## Requirements & Usage

* **Software:** GNU Octave (recommended, uses `rows()`, `columns()`, `printf()`, and `endif`/`endfor` syntax) or MATLAB (requires minor syntax adjustments).
* **Running the code:**
  1. Place `signals.txt` in the same directory as the `.m` files.
  2. Open Octave/MATLAB and run either:
     ```matlab
     project_complete_version
     ```
     or
     ```matlab
     project_functions_version
     ```