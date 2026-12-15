import uncertainties.unumpy as unp
import numpy as np
from scipy.optimize import curve_fit
from addons import write, add, latex_float, tab_to_latex as tab2tex
from scipy.stats import linregress
from uncertainties import ufloat
from uncertainties.unumpy import nominal_values as noms, std_devs as stds
import scipy.constants as const
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
import pandas as pd

dir = "content/plots/"
dir_tab = "content/tables/"

# Import data
t, A = np.genfromtxt('raw/ALL0025/Clean_F0025CH1.csv', unpack=True, delimiter=",")
#units t in 2.5e-2s, A in 2*V units
t *= 2.5e-2
A *= 2

# Include only some of them
mask = np.logical_and(t >= 0.225*2.5e-2, t<= 0.3*2.5e-2)
# mask = t == t
t = t[mask]
A = A[mask]

#Find Peaks
peakindex, _ = find_peaks(A, threshold=1e-3, prominence=1e-3, height=-0.025*2, width=0.01, distance=7e1)
peakindex = np.append(peakindex[:2], peakindex[3:5])

fig, ax = plt.subplots()
ax.plot(t*1e3,A, "b-")
ax.plot(t[peakindex]*1e3, A[peakindex], "rx")
ax.grid()
ax.set(
    xlabel=r"$t \, / \, ms$",
    ylabel=r"$A \, / \, V$",
)
ax.set_xticks(t[peakindex]*1e3)
ax.set_yticks(A[peakindex])
fig.savefig(dir + "ubersicht.pdf")

# Every Peak fitting.

def gaussian_func(t, mu, sigma, D, A):
    return A/(np.sqrt(2*np.pi)*sigma) * np.exp(-1/2*(t-mu)**2/sigma**2) + D

t*=1e3 #ms
t1, t2, t3, t4 = t[peakindex]
epsilon = 1e-1

#Peak 4
mask1 = np.logical_and(t >= t4 - epsilon, t <= t4 + epsilon)
t_1 = t[mask1]
A_1 = A[mask1]

popt, pcov = curve_fit(gaussian_func, t_1, A_1, p0=[t4, 0.019, -0.07, 1e-3])
perr = np.sqrt(np.diag(pcov))
t_fit = np.linspace(t_1.min(), t_1.max(), 1000)
y_fit = gaussian_func(t_fit, *popt)
# y_fit = gaussian_func(t_fit, t2, 0.019, -0.07, 1e-3)

fig, ax = plt.subplots()
ax.plot(t_1, A_1, "b-", label="Data")
ax.plot(t_fit, y_fit, "r-", label="Gaussian Fit")
ax.set(
    xlabel=r"$t \, / \, ms$",
    ylabel=r"$A \, / \, V$",
    title="Peak 4"
)
ax.grid()
ax.legend()
fig.savefig(dir + "Peak4.pdf")

print("Peak 4 params:")
mu = ufloat(popt[0], perr[0])
sigma = ufloat(popt[1], perr[1])
D = ufloat(popt[2], perr[2])
Amp = ufloat(popt[3], perr[3])
print(f"mu = {mu:.2g}, sigma={sigma:.2g}, D={D:.2g}, A={Amp:.2g}")
params4 = [Amp, mu, sigma, D]
A4 = Amp

#Peak 2
mask1 = np.logical_and(t >= t2 - epsilon, t <= t2 + epsilon)
t_1 = t[mask1]
A_1 = A[mask1]

popt, pcov = curve_fit(gaussian_func, t_1, A_1, p0=[t2, 0.019, -0.07, 1e-3])
perr = np.sqrt(np.diag(pcov))
t_fit = np.linspace(t_1.min(), t_1.max(), 1000)
y_fit = gaussian_func(t_fit, *popt)
# y_fit = gaussian_func(t_fit, t2, 0.019, -0.07, 1e-3)

fig, ax = plt.subplots()
ax.plot(t_1, A_1, "b-", label="Data")
ax.plot(t_fit, y_fit, "r-", label="Gaussian Fit")
ax.set(
    xlabel=r"$t \, / \, ms$",
    ylabel=r"$A \, / \, V$",
    title="Peak 1"
)
ax.grid()
ax.legend()
fig.savefig(dir + "Peak2.pdf")

print("Peak 2 params:")
mu = ufloat(popt[0], perr[0])
sigma = ufloat(popt[1], perr[1])
D = ufloat(popt[2], perr[2])
Amp = ufloat(popt[3], perr[3])
print(f"mu = {mu:.2g}, sigma={sigma:.2g}, D={D:.2g}, A={Amp:.2g}")
params2 = [Amp, mu, sigma, D]
A2 = Amp

#Peak 1
mask1 = np.logical_and(t >= t1 - epsilon, t <= t1 + epsilon)
t_1 = t[mask1]
A_1 = A[mask1]

popt, pcov = curve_fit(gaussian_func, t_1, A_1, p0=[t1, 0.019, -0.07, 1e-3])
perr = np.sqrt(np.diag(pcov))
t_fit = np.linspace(t_1.min(), t_1.max(), 1000)
y_fit = gaussian_func(t_fit, *popt)
# y_fit = gaussian_func(t_fit, t1, 0.019, -0.07, 1e-3)

fig, ax = plt.subplots()
ax.plot(t_1, A_1, "b-", label="Data")
ax.plot(t_fit, y_fit, "r-", label="Gaussian Fit")
ax.set(
    xlabel=r"$t \, / \, ms$",
    ylabel=r"$A \, / \, V$",
    title="Peak 1"
)
ax.grid()
ax.legend()
fig.savefig(dir + "Peak1.pdf")

print("Peak 1 params:")
mu = ufloat(popt[0], perr[0])
sigma = ufloat(popt[1], perr[1])
D = ufloat(popt[2], perr[2])
Amp = ufloat(popt[3], perr[3])
print(f"mu = {mu:.2g}, sigma={sigma:.2g}, D={D:.2g}, A={Amp:.2g}")
params1 = [Amp, mu, sigma, D]
A1 = Amp

#Peak 3
mask1 = np.logical_and(t >= t3 - epsilon, t <= t3 + epsilon)
t_1 = t[mask1]
A_1 = A[mask1]

popt, pcov = curve_fit(gaussian_func, t_1, A_1, p0=[t3, 0.05, -0.05, 0.025])
perr = np.sqrt(np.diag(pcov))
t_fit = np.linspace(t_1.min(), t_1.max(), 1000)
y_fit = gaussian_func(t_fit, *popt)
# y_fit = gaussian_func(t_fit, t3, 0.05, -0.05, 0.025)

fig, ax = plt.subplots()
ax.plot(t_1, A_1, "b-", label="Data")
ax.plot(t_fit, y_fit, "r-", label="Gaussian Fit")
ax.set(
    xlabel=r"$t \, / \, ms$",
    ylabel=r"$A \, / \, V$",
    title="Peak 3"
)
ax.grid()
ax.legend()
fig.savefig(dir + "Peak3.pdf")

print("Peak 3 params:")
mu = ufloat(popt[0], perr[0])
sigma = ufloat(popt[1], perr[1])
D = ufloat(popt[2], perr[2])
Amp = ufloat(popt[3], perr[3])
print(f"mu = {mu:.2g}, sigma={sigma:.2g}, D={D:.2g}, A={Amp:.2g}")
params3 = [Amp, mu, sigma, D]

A3 = Amp

"""Now look at the Results"""
A1 = A1 / params1[2]
A2 = A2 / params2[2]
A3 = A3 / params3[2]
A4 = A4 / params4[2]
A_87 = A1 + A4
A_85 = A2 + A3
A_ges = A1 + A2 + A3 + A4

p87 = A_87 / A_ges
p85 = A_85 / A_ges



print(f"Es sind {p85*100:.2f} % Rb 85 im Gas.")
print(f"Es sind {p87*100:.2f} % RB 87 im Gas. ")

dp85 = np.abs(p85*100-72)/72
dp87 = np.abs(p87*100-28)/28

print(f"p85 weicht zu {dp85*100:.2f} % vom Theoriewert 72% ab.")
print(f"p87 weicht zu {dp87*100:.2f} % vom Theoriewert 28% ab.")

Fitparams = [
    ["Peak 1", *params1],
    ["Peak 2", *params2],
    ["Peak 3", *params3],
    ["Peak 4", *params4],
]
Fitparams_df = pd.DataFrame(
    Fitparams,
    columns=["Peak", r"$A \, / \, \mathrm{mVs}$", r"$\mu \, / \, \mathrm{ms}$", r"$\sigma \, / \, \mathrm{ms}$", r"$D \, / \, \mathrm{V}$"],
)

# Tabelle der Fitparameter
Fitparams_latex = Fitparams_df.to_latex(
    index=False,
    escape=False,
    caption=r"Fitparameter der Gauss-Fit Funktion~\eqref{eq:gaussfit}",
    label="tab:fitparams",
    column_format="lrrrr",
)
with open(dir_tab + "fitparams.tex", "w", encoding="utf-8") as f:
    f.write(Fitparams_latex)