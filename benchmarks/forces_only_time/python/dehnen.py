import numpy as np
import matplotlib.pyplot as plt
import os
from colour import Color
import f90nml

out_folder = "."
os.makedirs(out_folder, exist_ok=True)
plt.rcParams["font.family"] = "monospace"

folder = "../out/old/forces_only_time_p1/"

files = {
    # "BHM": "bh_test_multipoles_thetas_monopole",
    "BHQ": "bh_test_multipoles_thetas_quadrupole",
    # "BHO": "bh_test_multipoles_thetas_octupole",
    
    # "BHGM": "bhg_test_multipoles_thetas_monopole",
    "BHGQ": "bhg_test_multipoles_thetas_quadrupole",
    # "BHGO": "bhg_test_multipoles_thetas_octupole",

    # "DMono": "../forces_only_time_dehnen/dehnen_test_multipoles_thetas_monopole",
    # "DQuad": "../forces_only_time_dehnen/dehnen_test_multipoles_thetas_quadrupole",
    "DQuad": "../forces_only_time_dehnen/dehnen_test_multipoles_thetas_quadrupole",
    
    "DM":    "../forces_only_time_dehnen/dehnen_test_multipoles_thetas_octupole",
}

fig, ax = plt.subplots(figsize=(6, 4))

thetas = [0.75, 0.75, 0.5, 0.5]
ms = 1

markers = ["+", "*", "s", "^"]

for i, file in enumerate(files):
    data = np.loadtxt(folder + files[file] + '.txt')

    print(data[:,0]) 
    mask = data[:,1] == thetas[i]
    
    x, y = [], []
    
    Ns = data[:,0][mask]
    # t0, t1 = data[:,2][mask], data[:,3][mask]
    time = data[:,4][mask]

    # time = t0 + t1 + time
    time = ms * time / Ns

    for N in np.unique(Ns):
        x.append(N)
        y.append(np.mean(time[Ns == N]))
        # y.append(ms * time[Ns == N][0])
        # ax.plot([N,N], [min(time[Ns == N]), max(time[Ns == N])], c='black')

    ax.scatter(x, y, label=rf"{file} ($\theta = {thetas[i]}$)", marker=markers[i], zorder=10, s=50)
    ax.plot(x, y)

ax.grid(True)

x = np.array(x)
ax.plot(x[2:-2], 6e-7 * np.log(x[2:-2]), c='black', linestyle='--')
ax.text(x[6], 7e-7 * np.log(x[6]), r"$\propto \log N$")

ax.legend(ncols=2)
ax.set_xscale('log')
ax.set_yscale("log", base=10)

ax.set_xlabel(r"$N$")
ax.set_ylabel(r"tempo (s) / $N$")

fig.suptitle('Modelo de Plummer')

plt.tight_layout()
plt.savefig("../img/dehnen_vs_bh.png", dpi=200)