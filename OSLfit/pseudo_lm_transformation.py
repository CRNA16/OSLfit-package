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

# READ DATA
path = input("Path to data :").strip().strip('"')
ext = os.path.splitext(path)[1].lower()

if ext in (".xlsx", ".xlsm", ".xls"):
    Data = pd.read_excel(path, header=None)
else:   # .dat, .txt, .csv : separator can be tab, space, comma or semicolon
    Data = pd.read_csv(path, sep=r"[\s,;]+", engine="python", header=None)

# keep the first two columns as numbers; text rows (such as a header line) are dropped
Data = Data.dropna(axis=1, how="all")
Data = Data.iloc[:, :2].apply(pd.to_numeric, errors="coerce").dropna()

x_data = Data.iloc[:, 0].values
y_data = Data.iloc[:, 1].values
x = x_data

    
#----------------------------- Pseudo LM TRANSFORMATION (Interpolation) --------------------------------#

P = x_data[len(x_data)-1]

def t_prime(x, P):                       
    return x**2/(2*P)

def I_CW(tp, x_data, y_data):            
    ok = y_data > 0                      
    return np.exp(np.interp(tp, x_data[ok], np.log(y_data[ok])))

def I_pseudo_LM(x, x_data, y_data, P):   
    return (x/P)*I_CW(t_prime(x, P), x_data, y_data)

y_data2 = I_pseudo_LM(x_data, x_data, y_data, P)

#-------------------------------------------------------------------------------------------------------#

# LM-OSL SINGLE COMPONENT MODEL
def LM_OSL_single(x, I_m, t_m):
    return ((np.exp(1/2)*I_m*x)/t_m)*np.exp(-(x**2)/(2*t_m**2))

# BACKGROUND MODEL G_LM(t) = A + c*x
def background_LM(x, A, c):
    return A + c * x

# LM-OSL MULTI-COMPONENTS MODEL
def LM_OSL_multi(x, *params):
    y = np.zeros_like(x, dtype=float)
    if USE_BG:
        # params = [I_m1, t_m1, ..., I_mN, t_m2, background] # background
        for i in range((len(params)-1)//2):
            I_m, t_m= params[2*i:2*i+2]
            y += LM_OSL_single(x, I_m, t_m)
        A, c = params[-2], params[-1]
        y += background_LM(x, A, c)
    else:
        # params = [I_m1, t_m1, ..., I_mN, t_m2] # no background
        for i in range(len(params)//2):
            I_m, t_m= params[2*i:2*i+2]
            y += LM_OSL_single(x, I_m, t_m)
    return y

def scientific_notation(x, pos):
    if x == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(x))))
    coeff = x / 10**exponent
    return r"${:.2f} \times 10^{{{}}}$".format(coeff, exponent)

fig, ax = plt.subplots(figsize=(9, 5))
fig.canvas.manager.set_window_title("OSLfit package")
ax.plot(x, y_data2)
ax.yaxis.set_major_formatter(scientific_notation)
ax.set_ylabel('Pseudo-LM Intensity [counts]')
ax.set_xlabel('Time [s]')
ax.grid(True)
plt.show(block=False)
plt.pause(0.5)

# NUMBER OF COMPONENTS AND BACKGROUND
_answers = {}
def _ask_settings():
    _answers["N"] = input("Enter the number of Pesudo-LM components = ")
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
    y0 = clicked_points[-1][1] # yes background 
else:
    y0 = 0  # no background
    
# components
for i in range(N_components):
    p0 += [clicked_points[i][1], clicked_points[i][0]]
    lower_bounds += [0, 0]
    upper_bounds += [+np.inf, +np.inf]

# background parameter
if USE_BG:
    A_fixed = y0
    c_fixed = 0.0
    p0 += [A_fixed, c_fixed]
    lower_bounds += [0, -np.inf]
    upper_bounds += [np.inf, np.inf]
     
bounds = (lower_bounds, upper_bounds)     

popt2, pcov2 = curve_fit(
    LM_OSL_multi,
    x,
    y_data2,
    p0=p0,
    bounds=bounds,
    maxfev=100000, # Max function evaluations
    loss="linear",
    method='trf', # Trust Region Reflective (TRF) algorithm
    gtol=1e-8,  # Gradient tolerance
    ftol=1e-8,  # Function tolerance
    xtol=1e-8   # Step tolerance
)

# calculate FOM
y_fit2 = LM_OSL_multi(x, *popt2)
residual2 = y_data2 - y_fit2
FOM2 = 100 * np.sum(np.abs(residual2)) / np.sum(y_fit2)
F2 = float("{:.4f}".format(FOM2))

# MODEL CURVES
x_model = np.linspace(x_data.min(), x_data.max(), len(x_data))
y_model = LM_OSL_multi(x_model, *popt2)
if USE_BG:
    A_opt, c_opt = popt2[-2], popt2[-1]
    y_background = background_LM(x_model, A_opt, c_opt)    
    background = np.mean(y_background)                     
else:
    A_opt, c_opt = 0, 0
    y_background = np.zeros_like(x_model)
    background = 0

# PRINT RESULTS
print("\n===== Fit parameters =====\n")
print(f"FOM = {FOM2}","%")
print("I_m : Intensity at the peak maximum (counts/s)")
print("t_m : Time of the peak maximum (s)")
for i in range(N_components):
    I_m, t_m = popt2[2*i:2*i+2]
    print(f"Component {i+1}: I_m = {I_m:.4f}, t_m = {t_m:.4f}")
background = np.mean(y_background)
if USE_BG:
   print ("Background = ", background, "counts")
print()

# PLOT DECONVOLUTION RESULTS
fig = plt.figure(figsize=(10, 10))
fig.canvas.manager.set_window_title("OSLfit package")
gs = gridspec.GridSpec(2, 1, height_ratios=[1, 0.25])
gs.update(bottom=0.22, hspace=0.2)
ax1 = fig.add_subplot(gs[0])
ax2 = fig.add_subplot(gs[1])

ax1.plot(x, y_data2, "ro", markersize=3, label="Pseudo-LM Intensity")
ax1.plot(x_model, y_model, "--", label="Fitted Data")

colors = cycle(plt.rcParams['axes.prop_cycle'].by_key()['color'])
for i in range(N_components):
    color = next(colors)
    I_m, t_m = popt2[2*i:2*i+2]
    ax1.plot(x, LM_OSL_single(x, I_m, t_m), color=color, label=f"Component {i+1}")

if USE_BG:
    ax1.plot(x, y_background , color='gray', linestyle='--', label="Background")

ax1.plot([], [], ' ', label="FOM = " + str(F2) + "%")

ax2.plot(x, residual2, "-")
ax2.set_xlabel("Time [s]", family="serif", fontsize=12)
ax1.set_xlabel("Time [s]", family="serif", fontsize=12)
ax1.set_ylabel("Pseudo-LM Intensity [counts]", family="serif", fontsize=12)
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
    # Input experimental parameters
    S = float(input("Enter the power of light source [mW/cm2] = ")) # Enter the power of light source [mW/cm2]
    L = float(input("Enter the wavelenght of light [nm] = ")) # Enter the wavelenght of light [nm]
    # Calculate the photons flux
    Flux = ((float(S)*10)*float(L)*10**-7)/(((2.99792458*10**10)*(6.62607015*10**-30)))
    # Print results
    print("\n===== Derived parameters =====\n")
    print("Phtons Flux =", Flux, "cm-2s-1")
    print()
    for i in range(N_components):
        I_m = popt2[2*i]
        t_m = popt2[2*i+1]
        sigma = (2*(x_data[len(x_data)-1])*(1240/(float(L)*10**-3)))/((6.24146*10**18)*float(S)*(t_m**2)*(1+1))
        Flux =  (float(S)*(6.24146*10**18))/(1240/(float(L)*10**-3))
        p = sigma*Flux
        print(f"Component {i+1}")
        print(f"Lifetime of component = {1/p}", "s")
        print(f"Electron de_trapping probabiliy = {p}","s-1")
        print(f"Photoionization cross section = {sigma}","cm2")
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
    have_SL = (S is not None) and (L is not None)

    with open(path, "w") as f:
        if have_SL:
            print(f"Flux = {Flux} cm-2s-1", file=f)
        print("FOM =", FOM2, "%", file=f)
        print("\n===== Fit parameters =====\n", file=f)
        for i in range(N_components):
            I_m, t_m = popt2[2*i:2*i+2]
            print(f"Component {i+1}: I_m = {I_m:.4f}, t_m = {t_m:.4f}", file=f)
        print(f"Background = {background} counts", file=f)

        if have_SL:
            Flux_p = (S*(6.24146*10**18))/(1240/(L*10**-3))
            print("\n===== Physical parameters =====\n", file=f)
            for i in range(N_components):
                I_m, t_m = popt2[2*i:2*i+2]
                sigma = (2*x_data[-1]*(1240/(L*10**-3)))/((6.24146*10**18)*S*(t_m**2)*(1+1))
                p = sigma*Flux_p
                print(f"Component {i+1}", file=f)
                print(f"Lifetime of component = {1/p} s", file=f)
                print(f"Electron de_trapping probability = {p} s-1", file=f)
                print(f"Photoionization cross section = {sigma} cm2", file=f)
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
