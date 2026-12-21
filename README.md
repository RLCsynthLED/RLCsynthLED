# RLCsynthLED

### Series RLC Synthesis for LED Luminaires by Levenberg–Marquardt Optimization

**RLCsynthLED** is a Python-based engineering application developed to synthesize an equivalent three-element series RLC circuit representing the frequency-dependent impedance characteristics of LED street luminaires.

The software uses experimental Sweep Frequency Response Analysis (SFRA) data and nonlinear least-squares optimization based on the Levenberg–Marquardt algorithm to determine the equivalent resistance, inductance, and capacitance.

The resulting equivalent circuit provides a simplified electrical representation that can be used in power-system studies and transient simulations, including ATP/EMTP applications.

---

## 1. Overview

The electrical behavior of LED luminaires over a wide frequency range can be relevant to electromagnetic transient studies, particularly when investigating the interaction between lighting equipment and electrical distribution networks.

RLCsynthLED was developed to derive a simplified equivalent circuit from experimental frequency-domain measurements.

The application processes the impedance magnitude and phase responses obtained from three tested 100 W LED street luminaires, identified as SL1, SL2, and SL3.

Based on these measurements, the software constructs a reference response and estimates the parameters of an equivalent series RLC circuit through numerical optimization.

The application provides:

- Automatic calculation of equivalent RLC parameters.
- Nonlinear least-squares optimization.
- Comparison between experimental measurements and the synthesized model.
- Graphical representation of impedance magnitude and phase.
- A dedicated results window displaying the equivalent circuit and its calculated parameters.

## 2. Experimental Data

The software incorporates experimental SFRA measurements from three 100 W LED street luminaires:

- SL1
- SL2
- SL3

The experimental data comprise impedance magnitude (Ω) and phase angle (degrees) over a frequency range extending from 10 Hz to 10 MHz.

A total of 120 frequency points are embedded in the Python source code.

The frequency sampling is non-uniform, with a higher concentration of measurement points in the 10 kHz to 1 MHz range.

The reference response is calculated using the point-by-point arithmetic mean of the three measured impedance magnitudes and, separately, the arithmetic mean of their phase angles.

**Important:** The reference impedance magnitude and phase are averaged separately. The resulting reference curve is therefore not necessarily equivalent to the arithmetic mean of the three complex impedance measurements.

## 3. Equivalent Circuit Model

The synthesized circuit consists of three elements connected in series:

- R — Equivalent series resistance.
- L — Equivalent series inductance.
- C — Equivalent series capacitance.

The frequency-dependent complex impedance is defined as:

\[
Z(f)=R+j2\pi fL+\frac{1}{j2\pi fC}
\]

where:

- \(Z(f)\) is the complex impedance (Ω).
- \(R\) is the equivalent resistance (Ω).
- \(L\) is the equivalent inductance (H).
- \(C\) is the equivalent capacitance (F).
- \(f\) is the frequency (Hz).
- \(j=\sqrt{-1}\).

The equivalent circuit reproduces the principal capacitive, resonant, and inductive characteristics of the measured frequency response.

## 4. Numerical Optimization

The RLC parameters are determined through nonlinear least-squares optimization using the Levenberg–Marquardt algorithm implemented in `scipy.optimize.least_squares`.

### 4.1 Complex impedance conversion

The experimental impedance magnitude and phase are converted into complex impedance according to:

\[
Z_{\mathrm{meas}}(f)=
|Z_{\mathrm{meas}}(f)|e^{j\phi(f)}
\]

where the phase angle in radians is:

\[
\phi(f)=\mathrm{Phase}(f)\frac{\pi}{180}
\]

### 4.2 Optimization variables

The optimization is performed using logarithmic parameters:

\[
\mathbf{x}=
\begin{bmatrix}
\log_{10}(R)\\
\log_{10}(L)\\
\log_{10}(C)
\end{bmatrix}
\]

This formulation ensures positive RLC parameters and improves numerical conditioning because the parameters have substantially different orders of magnitude.

### 4.3 Objective function

The normalized complex impedance residual is defined as:

\[
e(f)=
\frac{Z_{\mathrm{model}}(f)-Z_{\mathrm{meas}}(f)}
{|Z_{\mathrm{meas}}(f)|}
\]

The real and imaginary components are concatenated into a real-valued residual vector.

For the 120 frequency points, the optimization therefore uses 240 residual components and three unknown parameters.

The objective is to minimize the sum of squared normalized residuals:

\[
\min_{\mathbf{x}}
\sum_{k=1}^{120}
\left[
\operatorname{Re}(e_k)^2+
\operatorname{Im}(e_k)^2
\right]
\]

The optimization is performed using the Levenberg–Marquardt method (`method="lm"`).

### 4.4 Initial parameter estimates

The initial estimates are obtained automatically from the mean reference impedance curve.

The initial resistance is estimated from the minimum impedance magnitude:

R_0=\min(|Z_{\mathrm{meas}}|)

The initial capacitance is estimated from the lowest-frequency measurement:

C_0=frac{1}{2\pi f_0|Z_{\mathrm{meas}}(f_0)|}

The frequency corresponding to the minimum impedance magnitude is used as an approximate series-resonance frequency:

f_r=f\left[\arg\min(|Z_{\mathrm{meas}}|)\right]

The initial inductance is then calculated as:

L_0=frac{1}{(2\pi f_r)^2C_0}

These estimates are converted into logarithmic variables before optimization.

## 5. Synthesized Results

For the experimental dataset currently embedded in the application, the resulting equivalent series RLC parameters are:

| Parameter       | Synthesized value |
| Resistance (R)  | 0.46802 Ω         |
| Inductance (L)  | 1.53673 µH        |
| Capacitance (C) | 595.93922 nF      |

These values characterize the optimized equivalent circuit for the specific experimental dataset included in this release.

## 6. Graphical Results

RLCsynthLED automatically generates two graphical windows:

**6.1 Impedance Magnitude**

The first plot presents the experimental impedance magnitude responses of SL1, SL2, and SL3, together with the synthesized series RLC model.

The frequency axis uses a logarithmic scale.

**6.2 Impedance Phase**

The second plot presents the experimental phase responses of the three luminaires and the phase response calculated from the synthesized equivalent circuit.

The frequency axis also uses a logarithmic scale.

Both plots are displayed alongside a results window containing a schematic representation of the series RLC circuit and the calculated component values.

## 7. Software Architecture and Implementation

The application is developed in Python and uses the following libraries:

| Component | Purpose |
|:--|:--|
| NumPy | Numerical calculations and array processing |
| SciPy | Nonlinear least-squares optimization |
| Matplotlib | Graphical representation of experimental and synthesized responses |
| Tkinter | Graphical user interface |

The application automatically performs the optimization and displays the results without requiring command-line arguments or external input files.

The experimental dataset is embedded directly in the source code.

## 8. Installation and Requirements

### 8.1 Windows executable

A standalone Windows executable is intended to be distributed through the GitHub Releases section.

Once published, users will be able to download and run the application without installing Python or its scientific libraries separately.

### 8.2 Running from Python source code

The following software environment was used for testing:

- Python 3.13.5
- NumPy 2.3.0
- SciPy 1.15.3
- Matplotlib 3.10.3
- Tkinter / Tk 8.6

Install the required Python packages:

```bash
pip install numpy==2.3.0 scipy==1.15.3 matplotlib==3.10.3
```

Run the application using:

```bash
python RLCsynthLED.py
```

Alternatively, on Windows:

```bash
pythonw RLCsynthLED.py
```

The minimum recommended screen resolution is 1024 × 768 pixels.

## 9. Intended Applications

The synthesized equivalent circuit is intended to support engineering investigations involving the frequency-dependent electrical behavior of LED street lighting equipment.

Potential applications include:

- Electrical representation of LED luminaires in distribution network models.
- Simplified equivalent circuit development.
- Electromagnetic transient simulations.
- ATP/EMTP network modeling.
- Frequency-domain engineering studies.
- Investigation of the electrical interaction between LED luminaires and power distribution systems.

The series RLC model is a simplified equivalent representation and should not be interpreted as a complete physical model of the internal electronic driver.

Its suitability should be assessed according to the frequency range and objectives of each engineering application.

## 10. Repository Contents

The repository is intended to contain the following files:

```text
RLCsynthLED/
│
├── README.md
├── RLCsynthLED.py
├── requirements.txt
│
├── figures/
│   └── PRINT_RUN.png
│
├── documentation/
│
└── LICENSE
```

The Windows executable will be distributed separately through GitHub Releases.

## 11. Author and Contact

**Welson Bassi**

Brazil

Email:
- welson@iee.usp.br
- welsonbassi@gmail.com

GitHub Organization:

https://github.com/RLCsynthLED

Repository:

https://github.com/RLCsynthLED/RLCsynthLED

## 12. License

The software license and redistribution terms will be specified in this repository.

Until a license is published, all rights are reserved by the copyright holder. No permission to redistribute or modify the software should be assumed.

---

**RLCsynthLED — Series RLC Synthesis for LED Luminaires**

*An engineering tool for experimental impedance characterization and equivalent circuit synthesis.*
