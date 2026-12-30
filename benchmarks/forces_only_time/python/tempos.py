import numpy as np
import matplotlib.pyplot as plt
import os

pasta = "../out/new/"
qual_plotar = ["dehnen", "bh", "bhg"][2]

markers = ["*", "^", "x", "d"]

ps = ["1", "5", "10", "20", "30", "40"]

fig, axs = plt.subplots(3, 6, figsize=(10,5), sharex=True, sharey=True)
axs[0,0].set_yscale('log')
axs[0,0].set_xscale('log')

axs[0,0].set_ylabel("Monopolo")
axs[1,0].set_ylabel("Quadrupolo")
axs[2,0].set_ylabel("Octupolo")

for pi, p in enumerate(ps):

    ax = axs[:,pi]

    ax[0].set_title(f"P={p}")

    thetas_uniques = [-1.0, 0.25, 0.5, 0.75, 1.0]

    subpasta = pasta + f"forces_only_time_p{p}/"

    for arquivo in os.listdir(subpasta):
        arq = subpasta + arquivo
        
        data = np.loadtxt(arq)
        Ns = data[:,0]
        Ns_unique = np.unique(Ns)

        # direct
        if 'direct' in arquivo:
            for axi in ax.flat:
                mask = data[:,1] == -1.0
                Ns_local = data[:,0][mask]
                t_local  = data[:,4][mask]
                axi.scatter(Ns_local, t_local, c='black', s=20, label="Dir.")
                axi.plot(Ns_local, t_local, c='black', lw=.5)
                axi.grid(True)
            continue

        if 'bh_' in arquivo and qual_plotar == 'bh':
            if 'monopole' in arquivo:     axi = ax[0]
            elif 'quadrupole' in arquivo: axi = ax[1]
            else:                         axi = ax[2]

        if 'bhg_' in arquivo and qual_plotar == 'bhg':
            if 'monopole' in arquivo:     axi = ax[0]
            elif 'quadrupole' in arquivo: axi = ax[1]
            else:                         axi = ax[2]

        for i, theta in enumerate(np.unique(data[:,1])):
            mask = data[:,1] == theta
            Ns_local = data[:,0][mask]
            t_local  = data[:,4][mask]
            axi.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
            axi.plot(Ns_local, t_local, lw=.5)

    if qual_plotar == 'dehnen':
        subpasta = "../out/old/forces_only_time_dehnen/"
        for arquivo in os.listdir(subpasta):
            arq = subpasta + arquivo
            
            data = np.loadtxt(arq)
            Ns = data[:,0]

            Ns_dehnen = []
            time_dehnen = []
            theta_dehnen = []

            for N in Ns_unique:
                mask = data[:,0] == N
                Nsi = Ns[mask]
                Ns_dehnen += Nsi.tolist()
                theta_dehnen += data[:,1][mask].tolist()
                time_dehnen += data[:,4][mask].tolist()

            if 'monopole' in arquivo:     axi = ax[0]
            elif 'quadrupole' in arquivo: axi = ax[1]
            else:                         axi = ax[2]

            Ns_dehnen = np.array(Ns_dehnen)
            theta_dehnen = np.array(theta_dehnen)
            time_dehnen = np.array(time_dehnen)

            for i, theta in enumerate(np.unique(theta_dehnen)):
                mask = theta_dehnen == theta
                Ns_local = Ns_dehnen[mask]
                t_local  = time_dehnen[mask]
                axi.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
                axi.plot(Ns_local, t_local, lw=.5)

handles, labels = axs.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=10, markerscale=2)

if qual_plotar == 'bh':
    fig.suptitle(rf"Barnes-Hut Clássico, $N$ entre $10^4$ e $87333$")
elif qual_plotar == 'bhg':
    fig.suptitle(rf"Barnes-Hut Grupos, $N$ entre $10^4$ e $87333$")
elif qual_plotar == 'dehnen':
    fig.suptitle(rf"Dehnen, $N$ entre $10^4$ e $87333$")

fig.tight_layout(rect=[0, 0.04, 1, 1])
plt.savefig(f"../img/comparacao_geral_{qual_plotar}.png", dpi=200)