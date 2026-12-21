# RLCsynthLED
# Series RLC Synthesis for LED Luminaires by Levenberg-Marquardt Optimization
#
# ============================================================
# 1. PRESENTATION AND PREMISES
# ============================================================
#
# Author:  Welson Bassi
# Contact: welson@iee.usp.br | welsonbassi@gmail.com
# Country: Brazil
# Development: November 2026
#
# HOW TO RUN
# pythonw RLCsynthLED.py
# OR
# RLCsynthLED.exe
#
# No command-line arguments are needed: the measured data are embedded
# in Section 2. The script opens a results window with the synthesized
# circuit and parameters, and two plot windows (impedance and phase).
#
# PURPOSE
# Synthesis of a three-element series RLC circuit to represent the
# impedance (Ω) and phase (deg) responses of three tested 100 W LED
# street luminaires (SL1, SL2, SL3). The equivalent circuit is derived
# from the average measured impedance responses of the three luminaires
# and represents a generalized engineering model intended for transient
# simulations in ATP/EMTP or other electrical circuit simulation software.
#
# INPUT MEASUREMENTS
# Experimental impedance (Ω) and phase (degrees)
# obtained from SFRA (Sweep Frequency Response Analysis) measurements
# of three LED street luminaires (SL1, SL2 and SL3), over the
# frequency range from 10 Hz to 10 MHz.
# The 120 frequency points embedded in this script were selected from
# the original measurements. The sampling is non-uniform (14 points
# below 1 kHz, 2 between 1 and 10 kHz, 95 between 10 kHz and 1 MHz,
# 9 above 1 MHz), so the least-squares fit is implicitly weighted
# toward the 10 kHz to 1 MHz range.
#
# TARGET MODEL CURVE
# The model is fitted to the average impedance and phase response
# of the three luminaires: the point-by-point arithmetic mean of the
# impedance magnitudes and, separately, of the phases of SL1, SL2 and
# SL3 (not the mean of the complex impedances).
#
# MODEL TOPOLOGY
#              R        L      C
#       ----/\/\/\/----ooo-----||-----
#
#       Z(f) = R + j*2*pi*f*L + 1/(j*2*pi*f*C)
#
#       R = series resistance [ohm]
#       L = series inductance [H]
#       C = series capacitance [F]
#       f = frequency [Hz]
#
# The measured impedance (ohm) and phase (deg) data are converted into
# complex impedance:
#
#       Zmeas(f) = |Zmeas(f)| * exp(j*phi(f))
#
#       phi(f) = phase(f) * pi/180
#
# OPTIMIZATION
# Variables:  x = [log10(R), log10(L), log10(C)]
# The logarithmic form keeps R, L and C positive and improves the
# numerical conditioning, since the three parameters have very
# different orders of magnitude.
#
# Residual (normalized complex error):
#
#       e(f) = [Zmodel(f) - Zmeas(f)] / |Zmeas(f)|
#
# The real and imaginary parts of e(f) are concatenated into a
# real-valued residual vector (240 residuals, 3 unknowns), which is
# minimized in the least-squares sense using the Levenberg-Marquardt
# algorithm (scipy.optimize.least_squares, method="lm").
#
# INITIAL ESTIMATES (obtained only from the mean measured curve)
#
#       R0 = min(|Zmeas|)
#            used as an initial approximation of the series resistance.
#       fr = frequency at which |Zmeas| is minimum
#            (series-resonance frequency).
#       C0 = 1 / (2*pi*f[0]*|Zmeas[0]|)
#            at the lowest frequency (10 Hz) the response is
#            capacitive: |Z| ~ 1/(w*C).
#       L0 = 1 / ((2*pi*fr)^2 * C0)
#            from fr = 1/(2*pi*sqrt(L*C)).
#       x0 = [log10(R0), log10(L0), log10(C0)]
#
# OUTPUT
# Synthesized R, L and C values shown in the results window,
# along with comparison plots of the model response and the
# measured impedance (Ω) and phase (deg) of SL1, SL2 and SL3.
# The QUIT button of the results window closes all
# windows and ends the program.
#
# REFERENCE RESULTS
#       R  = 0.46802 Ω
#       L  = 1.53673 µH
#       C  = 595.93922 nF
#
# REQUIREMENTS
# Tested with Python 3.13.5, NumPy 2.3.0, SciPy 1.15.3 and
# Matplotlib 3.10.3 (Windows). Tkinter/Tk 8.6 (bundled with Python).
# Font: Arial (if not installed, Matplotlib falls back to its default
# font and may print "findfont" warnings; results are not affected).
# Minimum screen resolution: 1024 x 768
#
# PROGRAM STRUCTURE
# ============================================================
#
# SECTION 1 — PRESENTATION AND PREMISES
# Program identification, purpose, imports and premises
#
# SECTION 2 — INPUT DATA
# Frequency vector and experimental impedance (Ω) and phase (deg) data
# from SL1, SL2 and SL3
#
# SECTION 3 — REFERENCE MODEL CALCULATION
# Mean reference impedance (Ω) and phase (deg) from the three datasets
#
# SECTION 4 — RLC MODEL DEFINITION
# Three-element series RLC impedance model
#
# SECTION 5 — INITIAL PARAMETERS
# Initial estimates of R, L and C for the optimization process
#
# SECTION 6 — OPTIMIZATION AND ERROR FUNCTION
# Residual function and Levenberg–Marquardt optimization
#
# SECTION 7 — PLOT SECTION: CONFIGURATION AND PREPARATION
# Plot configuration, scales, dimensions, fonts and layout
#
# SECTION 8 — IMPEDANCE (OHM) PLOT
# SECTION 9 — IMPEDANCE PHASE (DEG) PLOT
#
# SECTION 10 — RESULTS WINDOW AND WINDOW POSITIONING
# Results window with the synthesized circuit and R, L, C values, and
# final positioning of the plot windows
#
# MAIN EXECUTION
# Orchestrates the execution of the program
#
# ============================================================
#
# BEGIN CODE

import numpy as np
import tkinter as tk
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from scipy.optimize import least_squares

# Arial is installed by default on Windows. If it is not found,
# Matplotlib falls back to its default font.
FONT_ARIAL = FontProperties(family="Arial")

# Reference screen size (px) used to scale the windows and plots.
REF_SCREEN_W, REF_SCREEN_H = 1600.0, 900.0

plt.rcParams.update({
    "axes.unicode_minus": False,
})

# ============================================================
# 2. INPUT DATA
# ============================================================
# The origin and sampling of the data are described under
# "INPUT MEASUREMENTS" in the header.
#
# f is expressed in Hz, impedance in Ω and phase in degrees.
#
# frequency points array
f = np.array([
    10, 10.225, 11.125, 11.8, 14.725, 19.225,
    22.825, 34.3, 100, 104.5, 106.75, 111.25,
    262, 844.75, 4600, 8290, 12475, 17650,
    24625, 28900, 33400, 39025, 44650, 49375,
    55000, 59050, 59725, 61525, 64450, 68050,
    72325, 76600, 80200, 85375, 90775, 95725,
    99550, 102250, 104500, 106750, 109000, 113500,
    115750, 118000, 120250, 122500, 124750, 127000,
    129250, 131500, 133750, 136000, 138250, 140500,
    142750, 145000, 147250, 149500, 151750, 154000,
    156250, 158500, 160750, 163000, 165250, 167500,
    169750, 172000, 174250, 176500, 181000, 183250,
    185500, 187750, 190000, 192250, 199000, 201250,
    203500, 205750, 208000, 210250, 212500, 214750,
    217000, 219250, 221500, 223750, 228250, 235000,
    239500, 246250, 250750, 257500, 264250, 277750,
    286750, 300250, 311500, 322750, 340750, 352000,
    379000, 424000, 475750, 514000, 561250, 624250,
    725500, 822250, 961750, 1720000, 2327500, 2642500,
    2935000, 3857500, 4420000, 5117500, 6985000, 10000000,
], dtype=float)

mag_sl1 = np.array([
    25128.274, 24535.896, 22537.804, 21273.233, 17039.41, 13079.444,
    10999.073, 7326.549, 2514.403, 2405.883, 2354.758, 2260.086,
    959.724, 297.733, 54.66, 30.263, 20.032, 14.059,
    9.945, 8.387, 7.164, 6.019, 5.149, 4.562,
    3.985, 3.631, 3.574, 3.434, 3.221, 2.978,
    2.718, 2.483, 2.299, 2.06, 1.833, 1.644,
    1.506, 1.416, 1.342, 1.272, 1.202, 1.071,
    1.009, 0.948, 0.888, 0.831, 0.776, 0.722,
    0.671, 0.622, 0.574, 0.528, 0.486, 0.443,
    0.406, 0.372, 0.342, 0.317, 0.297, 0.286,
    0.281, 0.282, 0.291, 0.305, 0.324, 0.346,
    0.372, 0.4, 0.43, 0.462, 0.526, 0.559,
    0.592, 0.627, 0.661, 0.694, 0.795, 0.829,
    0.861, 0.893, 0.926, 0.959, 0.992, 1.024,
    1.055, 1.088, 1.12, 1.152, 1.214, 1.307,
    1.366, 1.458, 1.518, 1.605, 1.692, 1.863,
    1.975, 2.139, 2.27, 2.402, 2.606, 2.733,
    3.032, 3.517, 4.058, 4.45, 4.923, 5.545,
    6.528, 7.459, 8.777, 15.921, 21.85, 25.064,
    28.161, 39.473, 46.431, 55.06, 78.164, 115.464,
], dtype=float)
phase_sl1 = np.array([
    -88.062, -88.075, -88.229, -88.318, -88.651, -88.961,
    -89.124, -89.378, -89.682, -89.846, -89.701, -89.712,
    -89.855, -89.905, -89.833, -89.723, -89.589, -89.394,
    -89.11, -88.92, -88.703, -88.4, -88.067, -87.746,
    -87.334, -86.962, -86.974, -86.739, -86.499, -86.177,
    -85.732, -85.196, -84.719, -83.95, -83.06, -82.12,
    -81.265, -80.532, -79.884, -79.196, -78.528, -76.881,
    -75.927, -74.84, -73.67, -72.34, -70.931, -69.41,
    -67.418, -65.449, -62.833, -60.151, -56.869, -53.236,
    -48.801, -43.329, -37.423, -30.474, -22.405, -13.789,
    -4.924, 4.638, 13.087, 20.854, 27.74, 33.681,
    38.841, 43.247, 47.032, 50.175, 55.384, 57.513,
    59.395, 61.047, 62.46, 63.672, 66.786, 67.652,
    68.49, 69.075, 69.791, 70.358, 70.991, 71.476,
    71.997, 72.527, 72.912, 73.264, 74.015, 74.93,
    75.444, 76.156, 76.609, 77.175, 77.753, 78.552,
    79.029, 79.686, 80.124, 80.526, 81.077, 81.346,
    81.945, 82.63, 83.232, 83.56, 83.988, 84.403,
    84.884, 85.26, 85.715, 86.768, 87.313, 87.542,
    87.733, 88.23, 88.479, 88.748, 89.321, 89.986,
], dtype=float)

mag_sl2 = np.array([
    33905.373, 33042.966, 30350.481, 28644.686, 22947.661, 17608.541,
    14809.032, 9863.715, 3384.367, 3220.803, 3169.799, 3042.449,
    1292.251, 400.848, 73.569, 40.759, 27.016, 19.009,
    13.507, 11.433, 9.813, 8.298, 7.154, 6.387,
    5.635, 5.175, 5.106, 4.923, 4.649, 4.339,
    4.008, 3.712, 3.481, 3.181, 2.899, 2.665,
    2.496, 2.382, 2.294, 2.207, 2.122, 1.963,
    1.886, 1.812, 1.74, 1.669, 1.601, 1.534,
    1.469, 1.407, 1.345, 1.286, 1.227, 1.169,
    1.114, 1.06, 1.006, 0.954, 0.905, 0.855,
    0.808, 0.76, 0.715, 0.671, 0.627, 0.587,
    0.546, 0.507, 0.469, 0.435, 0.37, 0.341,
    0.317, 0.297, 0.281, 0.27, 0.271, 0.282,
    0.298, 0.316, 0.338, 0.361, 0.387, 0.412,
    0.441, 0.468, 0.497, 0.527, 0.585, 0.675,
    0.734, 0.823, 0.881, 0.969, 1.055, 1.225,
    1.335, 1.497, 1.628, 1.756, 1.955, 2.079,
    2.366, 2.826, 3.334, 3.701, 4.138, 4.709,
    5.605, 6.445, 7.636, 14.015, 19.324, 22.212,
    25, 35.055, 41.234, 48.898, 69.415, 102.54,
], dtype=float)
phase_sl2 = np.array([
    -88.577, -88.691, -88.793, -88.863, -89.089, -89.292,
    -89.4, -89.59, -89.842, -89.846, -89.853, -89.853,
    -89.922, -89.951, -89.896, -89.83, -89.739, -89.625,
    -89.454, -89.333, -89.199, -89.027, -88.829, -88.659,
    -88.412, -88.213, -88.205, -88.082, -87.955, -87.769,
    -87.546, -87.285, -87.057, -86.696, -86.28, -85.881,
    -85.533, -85.254, -85.013, -84.78, -84.52, -83.962,
    -83.642, -83.315, -82.991, -82.624, -82.23, -81.874,
    -81.425, -80.957, -80.473, -79.967, -79.425, -78.845,
    -78.134, -77.431, -76.725, -75.812, -74.932, -73.916,
    -72.81, -71.634, -70.343, -68.855, -67.002, -65.161,
    -62.969, -60.511, -57.628, -54.509, -46.227, -41.471,
    -35.448, -28.866, -21.664, -13.733, 11.104, 18.302,
    25.261, 30.95, 36.096, 40.507, 44.595, 48.007,
    50.726, 53.44, 55.613, 57.55, 60.855, 64.704,
    66.685, 68.935, 70.268, 71.83, 73.192, 75.256,
    76.222, 77.459, 78.277, 78.95, 79.823, 80.31,
    81.158, 82.172, 82.893, 83.314, 83.806, 84.256,
    84.771, 85.184, 85.583, 86.664, 87.221, 87.455,
    87.65, 88.158, 88.413, 88.687, 89.273, 89.954,
], dtype=float)

mag_sl3 = np.array([
    23562.984, 23029.6, 21162.876, 19983.458, 16010.475, 12285.5,
    10332.08, 6881.581, 2361.329, 2259.584, 2211.431, 2122.503,
    901.304, 279.588, 51.282, 28.386, 18.78, 13.17,
    9.3, 7.834, 6.682, 5.601, 4.777, 4.22,
    3.67, 3.333, 3.28, 3.144, 2.941, 2.71,
    2.461, 2.236, 2.061, 1.831, 1.613, 1.434,
    1.303, 1.217, 1.148, 1.081, 1.017, 0.895,
    0.84, 0.785, 0.732, 0.683, 0.637, 0.595,
    0.554, 0.518, 0.488, 0.459, 0.436, 0.421,
    0.411, 0.406, 0.408, 0.416, 0.429, 0.447,
    0.468, 0.492, 0.517, 0.546, 0.577, 0.608,
    0.64, 0.673, 0.707, 0.741, 0.81, 0.845,
    0.879, 0.916, 0.95, 0.984, 1.09, 1.123,
    1.157, 1.192, 1.225, 1.261, 1.292, 1.326,
    1.359, 1.393, 1.425, 1.458, 1.523, 1.62,
    1.684, 1.779, 1.841, 1.934, 2.026, 2.206,
    2.326, 2.501, 2.642, 2.783, 3.005, 3.141,
    3.463, 3.987, 4.578, 5.003, 5.522, 6.203,
    7.28, 8.301, 9.756, 17.768, 24.716, 28.64,
    32.562, 45.664, 53.659, 63.572, 90.115, 132.968,
], dtype=float)
phase_sl3 = np.array([
    -87.257, -88.126, -88.644, -88.866, -89.344, -89.583,
    -89.67, -89.805, -89.913, -89.917, -89.918, -89.917,
    -89.946, -89.919, -89.657, -89.391, -89.08, -88.68,
    -88.102, -87.719, -87.29, -86.716, -86.081, -85.514,
    -84.766, -84.139, -84.108, -83.691, -83.256, -82.625,
    -81.794, -80.826, -79.974, -78.578, -76.871, -75.004,
    -73.385, -72.01, -70.767, -69.466, -67.941, -64.516,
    -62.5, -60.36, -57.813, -55.064, -51.911, -48.371,
    -44.194, -39.734, -34.754, -29.138, -23.341, -16.719,
    -9.789, -2.87, 4.145, 10.733, 16.913, 22.61,
    27.703, 32.215, 36.295, 39.984, 43.213, 46.05,
    48.447, 50.834, 52.88, 54.589, 57.709, 59.137,
    60.389, 61.521, 62.454, 63.382, 65.771, 66.509,
    67.117, 67.741, 68.279, 68.853, 69.342, 69.815,
    70.339, 70.678, 71.092, 71.459, 72.165, 73.104,
    73.698, 74.429, 74.807, 75.442, 75.978, 76.899,
    77.428, 78.113, 78.632, 79.063, 79.684, 80.019,
    80.706, 81.522, 82.221, 82.604, 83.076, 83.549,
    84.145, 84.599, 85.13, 86.168, 86.687, 86.906,
    87.087, 87.561, 87.798, 88.054, 88.599, 89.232,
], dtype=float)

# ============================================================
# 3. REFERENCE MODEL CALCULATION
# ============================================================
# Calculate the point-by-point arithmetic mean of the impedance (Ω)
# and phase (deg) measurements from SL1, SL2 and SL3, defining the
# reference response used for model synthesis.
mag_meas = np.mean([mag_sl1, mag_sl2, mag_sl3], axis=0)
phase_meas = np.mean([phase_sl1, phase_sl2, phase_sl3], axis=0)

# ============================================================
# 4. RLC MODEL DEFINITION
# ============================================================
# The impedance is represented by a series RLC model:
#
#     Z(w) = R + j*w*L + 1/(j*w*C)
#
# where:
#     R = series resistance in ohms
#     L = inductance in henries
#     C = capacitance in farads
#     w = angular frequency in rad/s
#
# The measured impedance magnitude (Ω) and phase (deg) are converted into
# complex impedance using:
#
# Zmeas = |Z| * exp(j*phi), where phi is the phase in radians.
# The measured phase in degrees is converted to radians before calculation.
#
# Convert frequency from Hz to angular frequency in rad/s.
w = 2 * np.pi * f

# Convert measured impedance (Ohm) and phase (deg) into complex impedance.
Zmeas = mag_meas * np.exp(1j * np.deg2rad(phase_meas))

def impedance_model(params, w):
    """
    Series RLC impedance model.

    Z(w) = R + j*w*L + 1/(j*w*C)

    R : resistance in ohms
    L : inductance in henries
    C : capacitance in farads
    w : angular frequency in rad/s
    """
    R, L, C = params
    jw = 1j * w
    return R + jw * L + 1 / (jw * C)

# ============================================================
# 5. INITIAL PARAMETERS
# ============================================================
# R0 is initialized from the minimum measured impedance magnitude (Ω),
# which is used as an initial approximation of the series resistance.
R0 = np.min(mag_meas)

# The first frequency point is assumed to be predominantly
# capacitive. Therefore:
#
#     |Z| ~= 1 / (2*pi*f*C)
#
# is used to obtain an initial estimate of C.
C0 = 1 / (2 * np.pi * f[0] * mag_meas[0])

# The frequency of minimum measured impedance is used as an
# approximate series-resonance frequency:
#
#     fr = 1 / (2*pi*sqrt(L*C))
#
# Rearranging gives:
#
#     L = 1 / ((2*pi*fr)^2 * C)
#
fr = f[np.argmin(mag_meas)]
L0 = 1 / ((2 * np.pi * fr) ** 2 * C0)

# Use logarithmic parameters during optimization. This guarantees
# positive R, L, and C after conversion with 10**log_params and
# improves numerical conditioning because the parameters have
# very different orders of magnitude.
x0 = np.log10([R0, L0, C0])


# ============================================================
# 6. OPTIMIZATION — LEVENBERG-MARQUARDT EXECUTION
# ============================================================
# The model is fitted simultaneously to the real and imaginary
# components of the measured complex impedance.
#
# The residual is normalized by |Zmeas| at each frequency.
# Consequently, the optimization minimizes relative complex
# impedance error rather than absolute error.
def residuals(log_params):
    params = 10 ** log_params
    Z = impedance_model(params, w)

    error = (Z - Zmeas) / np.abs(Zmeas)

    return np.concatenate((error.real, error.imag))

def run_optimization():
    # The scipy least_squares routine with method='lm' performs the
    # nonlinear least-squares optimization of the three RLC parameters.
    res = least_squares(
        residuals,
        x0,
        method="lm"
    )
    return res


# ============================================================
# 7. PLOT SECTION — CONFIGURATION AND PREPARATION
# ============================================================
def prepare_plot_layout():
    global rlc_window, screen_w, screen_h, ui_scale
    global plot_y, Zfit

    rlc_window, screen_w, screen_h, ui_scale, rlc_h = show_rlc_results(R, L, C)

    # Determine the actual bottom edge of the parameter window.
    try:
        rlc_window.update()
        rlc_bottom = rlc_window.winfo_rooty() + rlc_window.winfo_height()
    except Exception:
        rlc_bottom = int(10 * ui_scale) + rlc_h

    plot_top_gap = max(55, int(60 * ui_scale))
    plot_y = rlc_bottom + plot_top_gap
    Zfit = impedance_model([R, L, C], w)


def configure_plot_dimensions():
    """Calculate shared plot dimensions and typography scaling."""
    global plot_w_px, plot_h_px, plot_scale, plot_font, gap_x
    global plot_tick_minor, plot_legend, marker_size, model_linewidth

    # Calculate the final window dimensions here, so figure creation and
    # later native-window positioning use the same geometry values.
    gap_x = max(18, int(28 * ui_scale))
    bottom_margin = max(35, int(48 * ui_scale))
    base_plot_w = (screen_w - gap_x) // 2
    base_plot_h = max(400, screen_h - plot_y - bottom_margin)
    plot_w_px = max(1, int(base_plot_w * 0.82))
    plot_h_px = max(1, int(base_plot_h * 0.78))

    plot_scale = min(plot_w_px / 780.0, plot_h_px / 550.0,
                     screen_w / REF_SCREEN_W, screen_h / REF_SCREEN_H)
    plot_scale = min(1.18, max(0.72, plot_scale))
    plot_font = max(14, int(round(19 * plot_scale)))
    plot_tick_minor = max(11, int(round(15 * plot_scale)))
    plot_legend = max(9, int(round(11 * plot_scale)))
    marker_size = max(2.8, 4.0 * plot_scale)
    model_linewidth = max(1.3, 1.8 * plot_scale)

    return plt.subplots(figsize=(plot_w_px / 100.0, plot_h_px / 100.0), dpi=100)


def configure_figure_layout(fig):
    """Apply shared responsive layout settings, with compatibility fallback."""
    try:
        fig.set_layout_engine(
            "constrained",
            h_pad=max(0.06, 0.10 * plot_scale),
            w_pad=max(0.06, 0.10 * plot_scale),
            hspace=0.03,
            wspace=0.03,
        )
    except Exception:
        try:
            fig.set_constrained_layout(True)
        except Exception:
            pass


def format_plot_axes(ax, ylabel):
    """Apply shared typography, grid, labels, legend and tick spacing."""
    ax.tick_params(axis="both", which="major", labelsize=plot_font)
    ax.tick_params(axis="both", which="minor", labelsize=plot_tick_minor)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontproperties(FONT_ARIAL)
        tick.set_fontsize(plot_font)

    ax.grid(True, which="both", alpha=0.25)
    ax.set_xlabel("Frequency (Hz)", fontsize=plot_font,
                  fontproperties=FONT_ARIAL, labelpad=max(4, 7 * plot_scale))
    ax.set_ylabel(ylabel, fontsize=plot_font,
                  fontproperties=FONT_ARIAL, labelpad=max(4, 7 * plot_scale))

    leg = ax.legend(fontsize=plot_legend)
    for item in leg.get_texts():
        item.set_fontproperties(FONT_ARIAL)
        item.set_fontsize(plot_legend)

    ax.tick_params(axis="both", which="major", pad=max(3, int(round(5 * plot_scale))))
    ax.tick_params(axis="both", which="minor", pad=max(2, int(round(3 * plot_scale))))


# ============================================================
# 8. IMPEDANCE (OHM) PLOT
# ============================================================
def plot_magnitude():
    fig, ax = configure_plot_dimensions()
    configure_figure_layout(fig)
    fig.canvas.manager.set_window_title("Plot - Impedance Magnitude")

    for data, marker, label in (
        (mag_sl1, "o", "SL1"),
        (mag_sl2, "s", "SL2"),
        (mag_sl3, "^", "SL3"),
    ):
        ax.loglog(f, data, marker, markersize=marker_size, label=label)

    ax.loglog(f, np.abs(Zfit), "k-", linewidth=model_linewidth, label="Model")
    format_plot_axes(ax, "Impedance (Ω)")


# ============================================================
# 9. IMPEDANCE PHASE (DEG) PLOT
# ============================================================
def plot_phase():
    fig, ax = configure_plot_dimensions()
    configure_figure_layout(fig)
    fig.canvas.manager.set_window_title("Plot - Impedance Phase")

    for data, marker, label in (
        (phase_sl1, "o", "SL1"),
        (phase_sl2, "s", "SL2"),
        (phase_sl3, "^", "SL3"),
    ):
        ax.semilogx(f, data, marker, markersize=marker_size, label=label)

    ax.semilogx(f, np.angle(Zfit, deg=True), "k-",
                linewidth=model_linewidth, label="Model")
    format_plot_axes(ax, "Phase (degrees)")
    # Fixed, symmetric phase-axis limits and ticks to always show ±90 degrees.
    ax.set_ylim(-93, 93)
    ax.set_yticks([-90, -45, 0, 45, 90])


# ============================================================
# 10. RESULTS WINDOW AND WINDOW POSITIONING
# ============================================================
def position_plot_windows():
    # Final positioning and display of both Matplotlib windows beneath the
    # RLC parameter window.
    try:
        managers = [plt.figure(num).canvas.manager for num in plt.get_fignums()]

        for manager in managers:
            toolbar = getattr(manager, "toolbar", None)
            canvas_widget = getattr(manager, "canvas", None)
            canvas_widget = canvas_widget.get_tk_widget() if canvas_widget is not None and hasattr(canvas_widget, "get_tk_widget") else None
            if toolbar is not None and canvas_widget is not None:
                try:
                    toolbar.pack_forget()
                    canvas_widget.pack_forget()
                    toolbar.pack(side=tk.TOP, fill=tk.X)
                    canvas_widget.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
                except Exception as toolbar_error:
                    print(f"Toolbar positioning warning: {toolbar_error}")

        # Center the pair of plotting windows.
        pair_w = 2 * plot_w_px + gap_x
        left_margin = max(0, (screen_w - pair_w) // 2)
        x_positions = [left_margin, left_margin + plot_w_px + gap_x]

        for idx, manager in enumerate(managers[:2]):
            window = getattr(manager, "window", None)
            if window is None:
                print(f"Layout warning: figure {idx + 1} has no native window handle.")
                continue
            x, y = x_positions[idx], plot_y
            try:
                set_geometry = getattr(window, "setGeometry", None)
                if callable(set_geometry):
                    set_geometry(x, y, plot_w_px, plot_h_px)
                    continue
                wm_geometry = getattr(window, "wm_geometry", None)
                if callable(wm_geometry):
                    wm_geometry(f"{plot_w_px}x{plot_h_px}+{x}+{y}")
                    continue
                geometry = getattr(window, "geometry", None)
                if callable(geometry):
                    geometry(f"{plot_w_px}x{plot_h_px}+{x}+{y}")
                    continue

                set_size = getattr(window, "SetSize", None)
                set_position = getattr(window, "SetPosition", None)
                if callable(set_size) and callable(set_position):
                    set_position((x, y))
                    set_size((plot_w_px, plot_h_px))
                    continue

                print(f"Layout warning: unsupported window geometry API for figure {idx + 1}.")
            except Exception as per_window_error:
                print(f"Layout warning for figure {idx + 1}: {per_window_error}")
    except Exception as layout_error:
        print(f"Window layout adjustment failed: {layout_error}")

# Display synthesized RLC values and a scaled circuit diagram.
def show_rlc_results(R, L, C):

    def scaled(value, units):
        for factor, suffix in units:
            if abs(value) >= factor:
                return value / factor, suffix
        factor, suffix = units[-1]
        return value / factor, suffix

    r_val, r_unit = scaled(R, [(1e3, "kΩ"), (1, "Ω")])
    l_val, l_unit = scaled(L, [(1, "H"), (1e-3, "mH"), (1e-6, "µH"), (1e-9, "nH")])
    c_val, c_unit = scaled(C, [(1, "F"), (1e-3, "mF"), (1e-6, "µF"), (1e-9, "nF"), (1e-12, "pF")])
    root = tk.Tk()
    root.title("RLCsynthLED")
    root.configure(bg="#f4f5f7")
    root.resizable(False, False)
    sw, sh = root.winfo_screenwidth(), root.winfo_screenheight()
    # Proportional monitor scaling uses 1600 x 900 px as its reference;
    # the lower bound prevents excessive shrinking on smaller displays.
    ui_scale = min(1.0, sw / REF_SCREEN_W, sh / REF_SCREEN_H)
    ui_scale = max(0.78, ui_scale)
    base_width, base_height = 470, 305
    width, height = int(base_width * ui_scale), int(base_height * ui_scale)
    x = (sw - width) // 2
    y = int(10 * ui_scale)
    root.geometry(f"{width}x{height}+{max(0,x)}+{max(0,min(y,sh-height))}")

    canvas = tk.Canvas(root, width=width, height=height, bg="#f4f5f7", highlightthickness=0)
    canvas.pack(fill="both", expand=True)
    ink, dark, border, white, pale = "#20242a", "#30343b", "#cbd2dc", "#ffffff", "#f7f8fa"

    # Scale circuit geometry.
    def S(v): return int(round(v * ui_scale))
    lw_main = max(1.5, 2.4 * ui_scale)

    # Results window header.
    canvas.create_rectangle(S(10), S(10), width-S(10), S(43), fill=dark, outline=dark)
    canvas.create_text(width/2, S(26), text="SERIES RLC - SYNTHESIZED PARAMETERS",
                       fill=white, font=("Arial", max(9,S(12)), "bold"))

    # Circuit drawing area and component symbols.
    canvas.create_rectangle(S(10), S(52), width-S(10), S(172), fill=white, outline=border, width=1)
    cy = S(99)
    x_left, x_right = S(32), width-S(32)

    rx0, rx1 = S(86), S(168)
    amp = S(19)
    unit = (rx1 - rx0) / 12.0

    # Inductor x-limits.
    lx0, lx1 = S(195), S(278)

    # Resistor drawing.
    zigzag = [(0, 0), (1, -1), (3, 1), (5, -1), (7, 1), (9, -1), (11, 1), (12, 0)]
    points = []
    for k, d in zigzag:
        points.extend([rx0 + k * unit, cy + d * amp])
    canvas.create_line(x_left, cy, *points, lx0, cy, fill=ink,
                      width=lw_main, joinstyle="miter", capstyle="butt")

    # Inductor drawing.
    loops=4
    loopw=(lx1-lx0)/loops
    for i in range(loops):
        canvas.create_arc(lx0+i*loopw,cy-S(15),lx0+(i+1)*loopw,cy+S(15),
                         start=0,extent=180,style="arc",outline=ink,width=lw_main)

    # Capacitor drawing.
    cx0,cx1=S(335),S(345)
    canvas.create_line(lx1,cy,cx0,cy,fill=ink,width=max(1.5,2*ui_scale))
    canvas.create_line(cx0,cy-S(19),cx0,cy+S(19),fill=ink,width=max(1.5,2.8*ui_scale))
    canvas.create_line(cx1,cy-S(19),cx1,cy+S(19),fill=ink,width=max(1.5,2.8*ui_scale))
    canvas.create_line(cx1,cy,x_right,cy,fill=ink,width=max(1.5,2*ui_scale))

    # Component labels.
    for label_x, label in (((rx0+rx1)/2, "R"), ((lx0+lx1)/2, "L"), ((cx0+cx1)/2, "C")):
        canvas.create_text(label_x,cy-S(32),text=label,fill=ink,font=("Arial",max(9,S(13)),"bold"))

    # Drawing the two open connection terminals.
    return_y = S(157)
    term_left, term_right = S(212), S(262)
    canvas.create_line(x_left, cy, x_left, return_y, fill=ink,
                       width=lw_main)
    canvas.create_line(x_left, return_y, term_left-S(6), return_y, fill=ink,
                       width=lw_main)
    canvas.create_line(term_right+S(6), return_y, x_right, return_y, fill=ink,
                       width=lw_main)
    canvas.create_line(x_right, return_y, x_right, cy, fill=ink,
                       width=lw_main)
    terminal_r = S(6)
    for tx in (term_left, term_right):
        canvas.create_oval(tx-terminal_r, return_y-terminal_r,
                           tx+terminal_r, return_y+terminal_r,
                           fill=white, outline=ink, width=max(1.2,1.8*ui_scale))

    # Present synthesized R, L and C values.
    values=[f"R = {r_val:.5f} {r_unit}",f"L = {l_val:.5f} {l_unit}",f"C = {c_val:.5f} {c_unit}"]
    strip=(S(10),S(220),width-S(10),S(254))
    canvas.create_rectangle(*strip,fill=pale,outline=border,width=1)
    for i,val in enumerate(values):
        xpos=width*(i+0.5)/3
        canvas.create_text(xpos,S(237),text=val,fill=ink,font=("Arial",max(8,S(10)),"bold"))
        if i<2:
            canvas.create_line(width*(i+1)/3,S(220),width*(i+1)/3,S(254),fill=border,width=1)

    canvas.create_text(width/2,S(200),text="Z(f) = R + j2πfL + 1/(j2πfC)",
                       fill=ink,font=("Arial",max(8,S(10))))

    # QUIT button closes both Matplotlib figures and then the results window.
    def quit_program():
        try:
            plt.close('all')
        except Exception:
            pass
        try:
            root.quit()
            root.destroy()
        except Exception:
            pass

    quit_button = tk.Button(root, text="QUIT", command=quit_program,
                            fg="red", font=("Arial", max(10, S(12)), "bold"),
                            cursor="hand2")
    canvas.create_window(width/2, S(280), window=quit_button,
                         width=S(100), height=S(34))

    root.protocol("WM_DELETE_WINDOW", quit_program)
    root.update_idletasks()
    return root, sw, sh, ui_scale, height

# ============================================================
# MAIN EXECUTION
# ============================================================
if __name__ == "__main__":
    res = run_optimization()
    R, L, C = 10 ** res.x
    prepare_plot_layout()
    plot_magnitude()
    plot_phase()
    position_plot_windows()
    plt.show(block=False)
    rlc_window.mainloop()
