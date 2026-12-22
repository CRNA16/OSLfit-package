# START
# IMPORT LIBRARIES
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from scipy.optimize import curve_fit
import scipy as scipy
from scipy import optimize
from scipy.optimize import minimize
from matplotlib.ticker import AutoMinorLocator
import matplotlib
from matplotlib.widgets import Button, TextBox
from matplotlib import gridspec
from itertools import cycle
from matplotlib.ticker import FuncFormatter
from matplotlib.ticker import ScalarFormatter
import threading
import struct
import os

# READ DATA (.dat, .txt, .csv, .xlsx, .xls)
path = input("Path to data :").strip().strip('"')
ext = os.path.splitext(path)[1].lower()

if ext in (".xlsx", ".xlsm", ".xls"):
    Data = pd.read_excel(path, header=None)
else:  
    Data = pd.read_csv(path, sep=r"[\s,;]+", engine="python", header=None)

Data = Data.dropna(axis=1, how="all")
Data = Data.iloc[:, :2].apply(pd.to_numeric, errors="coerce").dropna()

x_data = Data.iloc[:, 0].values
y_data = Data.iloc[:, 1].values
x = x_data

# CW-OSL SINGLE COMPONENT MODEL
def CW_OSL_single(x,I0,lamda,b):
    return I0*(1+((b-1)*lamda*x))**(-b/(b-1))

# CW-OSL MULTI-COMPONENTS MODEL
def CW_OSL_multi(x, *params):
    y = np.zeros_like(x, dtype=float)
    
    if USE_BG:
        # params = [I01, lamda1, b1, I02, lamda2, b2, ..., I0N, lamdaN, bN, y0] # yes background
        for i in range((len(params)-1)//3):
            I0,lamda,b = params[3*i:3*i+3]
            y += I0*(1+((b-1)*lamda*x))**(-b/(b-1))
        y += params[-1]   
    else:
        # params = [I01, lamda1, b1, I02, lamda2, b2, ..., I0N, lamdaN, bN] # no background
        for i in range(len(params)//3):
            I0,lamda,b = params[3*i:3*i+3]
            y += I0*(1+((b-1)*lamda*x))**(-b/(b-1))
    return y

def scientific_notation(x, pos):
    if x == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(x))))
    coeff = x / 10**exponent
    return r"${:.2f} \times 10^{{{}}}$".format(coeff, exponent)

fig, ax = plt.subplots(figsize=(9, 5))
fig.canvas.manager.set_window_title("OSLfit package")
ax.plot(x_data, y_data)
ax.yaxis.set_major_formatter(scientific_notation)
ax.set_ylabel('CW-OSL Intensity [counts]')
ax.set_xlabel('Time [s]')
ax.grid(True)
plt.show(block=False)
plt.pause(0.5)

# NUMBER OF COMPONENTS AND BACKGROUND
_answers = {}
def _ask_settings():
    _answers["N"] = input("Enter the number of components = ")
    _answers["bg"] = input("Background subtraction? (yes/no): ")

threading.Thread(target=_ask_settings, daemon=True).start()
while "bg" not in _answers:
    plt.pause(0.1)

N_components = int(float(_answers["N"]))
ans = _answers["bg"].strip().lower()
USE_BG = ans in ("yes", "y")

n_clicks = N_components + (1 if USE_BG else 0)
if USE_BG:
    ax.set_title(f"Click {N_components} times to select components, then one click for background")
else:
    ax.set_title(f"Click {N_components} times to select components")
fig.canvas.draw_idle()
plt.pause(2)

pts = fig.ginput(n_clicks, timeout=0)      

if len(pts) < n_clicks:
    plt.close(fig)
    raise SystemExit(f"Only {len(pts)} of {n_clicks} clicks received. Run the script again.")

clicked_points = []
background = None

for i in range(N_components):
    x_c, y_c = pts[i]
    print(f"Component {i+1}: x={x_c:.4f}, y={y_c:.4f}")
    clicked_points.append((x_c, y_c))

if USE_BG:
    background = pts[-1][1]
    print(f"Background level = {background:.4f}")
    clicked_points.append((0, background))
    ax.axhline(background, color='blue', linestyle='--', label='Background')
    ax.legend()
    fig.canvas.draw_idle()

print("✓ Selection completed")
plt.pause(2)                                
plt.close(fig) 
    
# bounds + initial parameters
p0 = []
lower_bounds = []
upper_bounds = []

if USE_BG:
    y0 = clicked_points[-1][1]  # yes background 
else:
    y0 = 0  # no background

# components
for i in range(N_components):
    if i == 0:
        lam0, lam_lo, lam_up = 0.01, 1e-10, np.inf    # real λ of component 1
    else:
        lam0, lam_lo, lam_up = 0.1, 1e-6, 0.999       # ratio λ_i / λ_(i-1), must be < 1
    p0 += [clicked_points[i][1], lam0, 1.5]
    lower_bounds += [1e-10, lam_lo, 1.001]
    upper_bounds += [np.inf, lam_up, 2.002]

def decode(params):
    p = np.array(params, dtype=float).copy()
    for i in range(1, N_components):
        p[3*i+1] = p[3*(i-1)+1]*p[3*i+1]
    return p

# model used ONLY by curve_fit: converts the ratios into real lamda values first
def fit_model(x, *params):
    return CW_OSL_multi(x, *decode(params))

# background parameter
if USE_BG:
    p0 += [y0]
    lower_bounds += [0]
    upper_bounds += [np.inf]

bounds = (lower_bounds, upper_bounds)

popt, pcov = curve_fit(
    fit_model,
    x_data,
    y_data,
    p0=p0,
    bounds=bounds,
    maxfev=100000, # Max function evaluations
    loss="linear",
    method='trf', # Trust Region Reflective (TRF) algorithm
    gtol=1e-8,  # Gradient tolerance
    ftol=1e-8,  # Function tolerance
    xtol=1e-8   # Step tolerance
)

popt_ratio = popt.copy()
popt = decode(popt_ratio)

# calculate FOM
y_fit = CW_OSL_multi(x_data, *popt)
residual = y_data - y_fit
FOM = 100 * np.sum(np.abs(residual)) / np.sum(y_fit)
F = float("{:.4f}".format(FOM))

# PRINT RESULTS
print("\n===== Fit parameters =====\n")
print(f"FOM = {FOM}","%")
for i in range(N_components):
    I0 = popt[3*i]
    lamda = popt[3*i+1]
    b = popt[3*i+2]
    print(f"Component {i+1}: I0 = {I0:.4f}, lamda = {lamda:.4f}, b = {b:.4f} ")
y0_opt = popt[-1] if USE_BG else 0   # background
if USE_BG:
   y0_opt = popt[-1] # background
   print ("Background = ", y0_opt, "counts")
   
print()
# MODEL CURVES
x_model = np.linspace(x_data.min(), x_data.max(), len(x_data))
y_model = CW_OSL_multi(x_model, *popt)

# Background 
number = y0_opt
length = len(x_data)
background = []
for _ in range(length):
    background.append(number)

# PLOT DECONVOLUTION RESULTS
fig = plt.figure(figsize=(10, 10))
fig.canvas.manager.set_window_title("OSLfit package") 
gs = gridspec.GridSpec(2, 1, height_ratios=[1, 0.25])
gs.update(bottom=0.22, hspace=0.2)
ax1 = fig.add_subplot(gs[0])
ax2 = fig.add_subplot(gs[1])

ax1.plot(x_data, y_data, "ro", markersize=3, label="CW-OSL Intensity")
ax1.plot(x_model, y_model, "--", label="Fitted Data")

colors = cycle(plt.rcParams['axes.prop_cycle'].by_key()['color'])
for i in range(N_components):
    color = next(colors)
    I0, lamda, b = popt[3*i:3*i+3]
    print(f"component {i+1}: I0 = {I0:.4f}, lamda = {lamda:.4f}, b = {b:.4f}")
    ax1.plot(x_data, CW_OSL_single(x,I0,lamda,b), color=color, label = f"Component {i+1}")

if USE_BG:
    ax1.plot(x_data, background, color='gray', linestyle='--', label="Background")

ax1.plot([], [], ' ', label="FOM = " + str(F) + "%")

ax2.plot(x_data, residual, "-")
ax2.set_xlabel("Time [s]", family="serif", fontsize=12)
ax1.set_xlabel("Time [s]", family="serif", fontsize=12)
ax1.set_ylabel("CW-OSL Intensity [counts]", family="serif", fontsize=12)
ax2.set_ylabel("Residuals", family="serif", fontsize=12)
ax1.legend(loc="best")
ax2.xaxis.set_minor_locator(AutoMinorLocator(2))
ax1.yaxis.set_minor_locator(AutoMinorLocator(2))
ax1.yaxis.set_major_formatter(scientific_notation)
ax1.set_xlim(0, x_data[-1])
ax1.set_ylim(0)
ax2.set_xlim(0, x_data[-1])

fig_txt_ax = fig.add_axes([0.15, 0.09, 0.55, 0.04])
fig_box = TextBox(fig_txt_ax, "Figure: ", initial="fit.png")
fig_btn_ax = fig.add_axes([0.74, 0.09, 0.16, 0.04])
fig_btn = Button(fig_btn_ax, "Save figure")

res_txt_ax = fig.add_axes([0.15, 0.03, 0.55, 0.04])
res_box = TextBox(res_txt_ax, "Results: ", initial="results.txt")
res_btn_ax = fig.add_axes([0.74, 0.03, 0.16, 0.04])
res_btn = Button(res_btn_ax, "Save results")

widget_axes = [fig_txt_ax, fig_btn_ax, res_txt_ax, res_btn_ax]
Flux = None
S = None
L = None

def ask_float(prompt):
    while True:
        s = input(prompt).strip().replace(",", ".")
        try:
            v = float(s)
            if v > 0:
                return v
        except ValueError:
            pass
        
def physical_parameters():
    global Flux, S, L
    """Runs in a background thread: the figure stays free to move while CMD waits for input."""
    global Flux
    # Input experimental parameters
    S = input("Enter the power of light source [mW/cm2] = ") # Enter the power of light source [mW/cm2]
    L = input("Enter the wavelenght of light [nm] = ") # Enter the wavelenght of light [nm]
    # Calculate the photons flux
    Flux = ((float(S)*10)*float(L)*10**-7)/(((2.99792458*10**10)*(6.62607015*10**-30)))
    # Print results
    print("\n===== Derived parameters =====\n")
    print("Phtons Flux =", Flux, "cm-2s-1")
    print()
    for i in range(N_components):
        I0 = popt[3*i]
        lamda = popt[3*i+1]
        b = popt[3*i+2]
        print(f"Component {i+1}")
        print(f"Lifetime of component = {1/lamda}","s")
        print(f"Electron de_trapping probabiliy = {lamda}","s-1")
        print(f"Photoionization cross section = {(lamda/Flux)}","cm2")
        print()

# SAVE FUNCTIONS
def save_bmp(fig, path, dpi=300):
    buf = __import__("io").BytesIO()
    fig.savefig(buf, format="rgba", dpi=dpi)         
    raw = np.frombuffer(buf.getvalue(), dtype=np.uint8)
    w = int(fig.get_figwidth()*dpi)
    h = raw.size // 4 // w
    rgb = raw.reshape(h, w, 4)[:, :, :3]
    bgr = np.ascontiguousarray(rgb[::-1, :, ::-1])    
    pad = b"\x00" * ((4 - (w*3) % 4) % 4)           
    pixels = b"".join(bgr[i].tobytes() + pad for i in range(h))
    header = b"BM" + struct.pack("<IHHI", 54 + len(pixels), 0, 0, 54)
    info = struct.pack("<IiiHHIIiiII", 40, w, h, 1, 24, 0, len(pixels), 2835, 2835, 0, 0)
    with open(path, "wb") as f:
        f.write(header + info + pixels)

def save_figure(fig, path, dpi=300):
    if path.lower().endswith(".bmp"):
        save_bmp(fig, path, dpi)
    else:
        fig.savefig(path, dpi=dpi)

def write_results(path):
    have_flux = Flux is not None

    with open(path, "w") as f:
        if have_flux:
            print(f"Flux {Flux} cm-2s-1", file=f)
        print("FOM =", FOM, "%", file=f)
        print("\n===== Fit parameters =====\n", file=f)
        for i in range(N_components):
            I0 = popt[3*i]
            lamda = popt[3*i+1]
            b = popt[3*i+2]
            print(f"Component {i+1}: I0 = {I0:.4f}, lamda = {lamda:.4f}, b = {b:.4f}", file=f)
        print(f"Background = {y0_opt} counts", file=f)

        if have_flux:
            print("\n===== Physical parameters =====\n", file=f)
            for i in range(N_components):
                lamda = popt[3*i+1]
                print(f"Component {i+1}", file=f)
                print(f"Lifetime of component = {1/lamda} s", file=f)
                print(f"Electron de_trapping probability = {lamda} s-1", file=f)
                print(f"Photoionization cross section = {lamda/Flux} cm2", file=f)
                print(file=f)

def save_fig_cb(event):
    p = fig_box.text.strip().strip('"')
    if not p:
        print("Please type or paste a path.")
        return
    for a in widget_axes:
        a.set_visible(False)
    try:
        save_figure(fig, p, dpi=300)
        print(f"Figure saved as {p}")
    except Exception as e:
        print(f"Could not save figure: {e}")
    for a in widget_axes:
        a.set_visible(True)
    fig.canvas.draw_idle()

def save_res_cb(event):
    p = res_box.text.strip().strip('"')
    if not p:
        print("Please type or paste a path.")
        return
    try:
        write_results(p)
        print(f"Results saved as {p}")
    except Exception as e:
        print(f"Could not save results: {e}")

fig_btn.on_clicked(save_fig_cb)
res_btn.on_clicked(save_res_cb)

def on_key(event):
    if event.key == "ctrl+v":
        try:
            clip = fig.canvas.manager.window.clipboard_get().strip().strip('"')
        except Exception:
            return
        for box in (fig_box, res_box):
            if box.capturekeystrokes:
                box.set_val(box.text + clip)

fig.canvas.mpl_connect("key_press_event", on_key)

print("Supported formats: png, jpg, jpeg, tif, tiff, pdf, svg, svgz, eps, ps, webp, raw, rgba, pgf, bmp")
threading.Thread(target=physical_parameters, daemon=True).start()
plt.show()
# END
