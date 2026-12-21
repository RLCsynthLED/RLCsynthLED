# RLCsynthLED

### Series RLC Synthesis for LED Luminaires by Levenberg–Marquardt Optimization

RLCsynthLED is a Python-based engineering application developed to synthesize an equivalent three-element series RLC circuit representing the frequency-dependent impedance characteristics of LED street luminaires.

The software uses experimental Sweep Frequency Response Analysis (SFRA) data and nonlinear least-squares optimization based on the Levenberg–Marquardt algorithm to determine the equivalent resistance, inductance, and capacitance.

The resulting equivalent circuit provides a simplified electrical representation for power-system studies and electromagnetic transient simulations, including ATP/EMTP applications.

---

## 1. Overview

RLCsynthLED was developed to derive a simplified electrical equivalent circuit from experimental frequency-domain measurements of LED street luminaires.

The application processes impedance magnitude and phase measurements from three tested 100 W LED luminaires, identified as SL1, SL2, and SL3.

Based on these measurements, the software constructs a reference response and estimates the parameters of an equivalent series RLC circuit through numerical optimization.

Main features:

- Automatic calculation of equivalent RLC parameters.
- Nonlinear least-squares optimization.
- Experimental and synthesized impedance comparison.
- Impedance magnitude and phase plots.
- Graphical representation of the equivalent series RLC circuit.
- Automatic presentation of calculated electrical parameters.

## 2. Experimental Data

The software incorporates experimental SFRA measurements from three 100 W LED street luminaires:

- SL1
- SL2
- SL3

The experimental data comprise impedance magnitude (ohms) and phase angle (degrees) over a frequency range from 10 Hz to 10 MHz.

The reference response is calculated using the point-by-point arithmetic mean of the three measured impedance magnitudes and, separately, the arithmetic mean of their phase angles.

Note: The impedance magnitude and phase are averaged separately. Consequently, the resulting reference response is not necessarily equivalent to the arithmetic mean of the three complex impedance measurements.

## 3. Equivalent Circuit Model

The synthesized circuit consists of three electrical components connected in series:

- R: Equivalent series resistance (ohms).
- L: Equivalent series inductance (henries).
- C: Equivalent series capacitance (farads).

The complex impedance of the series RLC circuit is calculated using:

**Z(f) = R + j*2*pi*f*L - j/(2*pi*f*C)**

where:

- Z(f) = Complex impedance (ohms).
- R = Equivalent resistance (ohms).
- L = Equivalent inductance (henries).
- C = Equivalent capacitance (farads).
- f = Frequency (Hz).
- j = Imaginary unit, defined as sqrt(-1).
- pi = Mathematical constant, approximately 3.14159265.

The model reproduces the principal capacitive, resonant, and inductive characteristics of the measured frequency response.

## 4. Numerical Optimization

The RLC parameters are determined through nonlinear least-squares optimization using the Levenberg–Marquardt algorithm implemented in scipy.optimize.least_squares.

### 4.1 Complex Impedance Conversion

The experimental impedance magnitude and phase are converted into complex impedance.

The complex impedance is calculated using:

**Z_meas(f) = |Z_meas(f)|*exp(j*phi(f))**

The phase angle is converted from degrees to radians using:

**phi(f) = Phase(f)*pi/180**

### 4.2 Optimization Variables

The optimization is performed using logarithmic parameters:

**x = [log10(R), log10(L), log10(C)]**

This formulation ensures positive RLC parameters and accommodates their different orders of magnitude.

### 4.3 Objective Function

The normalized complex impedance residual is defined as:

**e(f) = [Z_model(f) - Z_meas(f)]/|Z_meas(f)|**

The optimization minimizes the sum of squared real and imaginary residual components:

**Objective = SUM[Re(e_k)^2 + Im(e_k)^2]**

The summation is performed over all experimental frequency points.

The Levenberg–Marquardt algorithm determines the parameter combination that minimizes the objective function.

### 4.4 Initial Parameter Estimates

Initial parameter estimates are obtained automatically from the reference impedance response.

The initial resistance is estimated from the minimum impedance magnitude:

**R_initial = MIN(|Z_meas|)**

The initial capacitance is estimated from the lowest-frequency measurement:

**C_initial = 1/[2*pi*f_initial*|Z_meas(f_initial)|]**

The frequency corresponding to the minimum impedance magnitude is used as an approximate resonance frequency:

**f_resonance = Frequency at MIN(|Z_meas|)**

The initial inductance is estimated using:

**L_initial = 1/[(2*pi*f_resonance)^2*C_initial]**

These initial estimates are subsequently used by the nonlinear optimization algorithm.

## 5. Synthesized Results

For the experimental dataset included in the application, the resulting equivalent series RLC parameters are:

| Parameter | Synthesized value |
|:--|--:|
| Resistance (R) | 0.46802 ohms |
| Inductance (L) | 1.53673 microhenries |
| Capacitance (C) | 595.93922 nanofarads |

These values characterize the optimized equivalent circuit for the specific experimental dataset.

## 6. Graphical Results

RLCsynthLED automatically generates two graphical windows.

### 6.1 Impedance Magnitude

The first plot presents the experimental impedance magnitude responses of SL1, SL2, and SL3, together with the synthesized series RLC model.

The frequency axis uses a logarithmic scale.

### 6.2 Impedance Phase

The second plot presents the experimental phase responses of the three luminaires and the phase response calculated from the synthesized equivalent circuit.

The frequency axis also uses a logarithmic scale.

A separate results window displays the series RLC circuit schematic and its calculated electrical parameters.

## 7. Software Implementation

The application is developed in Python and uses the following libraries:

| Library | Purpose |
|:--|:--|
| NumPy | Numerical calculations and array processing |
| SciPy | Nonlinear least-squares optimization |
| Matplotlib | Graphical representation |
| Tkinter | Graphical user interface |

The experimental dataset is embedded directly in the Python source code.

## 8. Installation and Execution

### 8.1 Windows Executable

A standalone Windows executable is intended to be distributed through the GitHub Releases section.

This allows users to run the application without installing Python or its scientific libraries separately.

### 8.2 Python Source Code

To run the application from its Python source code, install the required dependencies:

pip install numpy scipy matplotlib

Execute the application using:

python RLCsynthLED.py

## 9. Intended Applications

The synthesized equivalent circuit is intended to support engineering investigations involving the frequency-dependent electrical behavior of LED street lighting equipment.

Potential applications include:

- Electrical representation of LED luminaires in distribution network models.
- Equivalent circuit development.
- Electromagnetic transient simulations.
- ATP/EMTP network modeling.
- Frequency-domain engineering studies.
- Investigation of interactions between LED luminaires and electrical distribution networks.

The series RLC model is a simplified equivalent representation and should not be interpreted as a complete physical model of the internal electronic driver.

Its suitability should be assessed according to the frequency range and objectives of each engineering application.

## 10. Repository Structure

The repository is organized as follows:

RLCsynthLED/

    README.md
    RLCsynthLED.py
    requirements.txt
    figures/
        PRINT_RUN.png
    documentation/

The standalone Windows executable will be distributed separately through GitHub Releases.

## 11. Author

**Welson Bassi**

Brazil

welsonbassi@gmail.com
welson@iee.usp.br

GitHub Organization:

https://github.com/RLCsynthLED

Software Repository:

https://github.com/RLCsynthLED/RLCsynthLED

---

**RLCsynthLED**

Series RLC Synthesis for LED Luminaires by Levenberg–Marquardt Optimization.
