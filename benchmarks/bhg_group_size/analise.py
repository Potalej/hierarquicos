import numpy as np
import matplotlib.pyplot as plt
import os

plt.rcParams["font.family"] = "monospace"

pasta = "out/"
subs = os.listdir(pasta)

fig, axs = plt.subplots(3, len(subs), figsize=(12,5), sharex=True, sharey=True)

for i, sub in enumerate(subs):
    subdir = pasta + sub
    arquivos = [subdir + "/" + x for x in os.listdir(subdir)]
    for arquivo in arquivos:
        if 'monopole' in arquivo: j = 0
        if 'quadrupole' in arquivo: j = 1
        if 'octupole' in arquivo: j = 2

        dados = np.loadtxt(arquivo)
        
        Ns = dados[:,0]
        thetas = dados[:,1]

        time_pre_init = dados[:,2]
        time_init = dados[:,3]
        time_forces = dados[:,4]

        errors = dados[:,5]

        time = time_pre_init + time_init + time_forces

        for theta in np.unique(thetas):
            print(theta)
            if theta == -1.0: continue
            mask = dados[:,1] == theta

            x = Ns[mask]
            y = time[mask]
            # y = errors[mask]

            axs[j,i].scatter(x,y,label=rf"$\theta={theta}$")

        axs[j,i].set_title(rf"$s={sub}$")

axs[0,0].set_ylabel("Monopolo")
axs[1,0].set_ylabel("Quadrupolo")
axs[2,0].set_ylabel("Octupolo")

for ax in axs.flat:
    ax.set_xscale("log")
    ax.set_yscale("log")

fig.suptitle("Barnes-Hut em grupos com diferentes tamanhos de grupos")
handles, labels = axs.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=10, markerscale=2)
fig.tight_layout(rect=[0, 0.06, 1, 0.99])

plt.savefig("comparacao_bhg_grupos.png")
