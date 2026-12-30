import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import f90nml
from colour import Color
import os

color = "#bb8cd1"
out_folder = "img/tree_construction_time"
os.makedirs(out_folder, exist_ok=True)
plt.rcParams["font.family"] = "monospace"
folder = "out/bigger_N"
folder = "out/bigger_N_2"

files = {
    "Monopolo":   f"{folder}/test_monopole.txt",
    "Quadrupolo": f"{folder}/test_quadrupole.txt",
    "Octupolo":   f"{folder}/test_octupole.txt",
}
f90in = f"{folder}/preset.nml"
nml = f90nml.read(f90in)['preset']
num_tests = nml['number_of_tests']

fig, axs = plt.subplots(1, 2, sharex=True, figsize=(8,4))

monopolo = []

for i, title in enumerate(files):
    
    file = files[title]
    data = np.loadtxt(file)

    Ns = np.array([N for N in range(nml['nmin'], nml['nmax']+1, nml['nstep'])])
    Ns = np.unique(data[:,0])
    y_axis_list = []
    
    grouped = {}
    for N in Ns:
        mask = data[:,0] == N
        grouped[N] = data[mask][:,:]
        
        mask = grouped[N][:,1] != -1
        grouped[N] = grouped[N][mask]
    
    for i, N in enumerate(Ns):
        # if N < 1e4: continue
        y_axis = np.mean(grouped[N][:,2])
        y_axis_list.append([N, y_axis])
        # for t in grouped[N][:,2]: y_axis_list.append([N, t])
            
    y_axis_list = np.array(y_axis_list)
    xs, ys = y_axis_list[:,0], y_axis_list[:,1]
    # axs.scatter(xs, ys / (xs * np.log(xs)), label=title)
    axs[0].scatter(xs, ys, label=title)
    
    f_curve_fit = lambda x, a, b: a * x * np.log(x) + b
    # f_curve_fit = lambda x, a, b, c: a * x **2 + b * x + c
    params, cov = curve_fit(f_curve_fit, xs, ys)
    axs[0].plot(xs, f_curve_fit(xs, *params), linestyle='--')

    if "onopolo" in title:
        monopolo = ys
        axs[1].scatter(xs, ys / monopolo, label=title)
    else:
        axs[1].scatter(xs, ys / monopolo, label=title)

axs[0].set_xscale('log')
axs[0].set_yscale('log')
axs[0].set_ylabel(r"tempo em segundos")
axs[0].set_xlabel(r"$N$")
axs[0].grid(True)
axs[0].legend()
axs[0].set_ylim(2e-4, 6e-1)

axs[1].set_ylabel("tempo(modo) / tempo(monopolo)")
axs[1].set_xlabel(r"$N$")
axs[1].grid(True)
axs[1].legend()

plt.tight_layout(rect=[0, 0, 1, 0.93])

fig.suptitle(f"Tempo de construção da árvore", fontsize=16)
plt.savefig(f"{out_folder}/construction.png", dpi=200)
plt.close()