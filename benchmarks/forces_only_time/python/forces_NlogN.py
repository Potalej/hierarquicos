import numpy as np
import matplotlib.pyplot as plt
import os

plt.rcParams["font.family"] = "monospace"
color = "#bb8cd1"

pasta = "../out/new/"

markers = ["*", "^", "x", "d"]

ps = ["1"]

fig, axs = plt.subplots(1, 3, figsize=(6,3), sharex=True, sharey=True)
axs[0].set_yscale('log')
axs[0].set_xscale('log')

axs[0].set_title("Monopolo")
axs[1].set_title("Quadrupolo")
axs[2].set_title("Octupolo")

# axs[0,0].set_ylabel("Monopolo")
# axs[1,0].set_ylabel("Quadrupolo")
# axs[2,0].set_ylabel("Octupolo")

for pi, p in enumerate(ps):

    ax = axs[pi]

    thetas_uniques = [-1.0, 0.25, 0.5, 0.75, 1.0]

    subpasta = pasta + f"forces_only_time_p{p}/"

    for arquivo in os.listdir(subpasta):
        arq = subpasta + arquivo
        
        data = np.loadtxt(arq)
        Ns = data[:,0]
        Ns_unique = np.unique(Ns)
        data[:,4] = data[:,4] / Ns

        # direct
        if 'direct' in arquivo:
            for axi in axs.flat:
                mask = data[:,1] == -1.0
                Ns_local = data[:,0][mask]
                t_local  = data[:,4][mask]
                axi.scatter(Ns_local, t_local, c='black', s=20, label="Dir.")
                axi.plot(Ns_local, t_local, c='black', lw=.5)
                axi.grid(True)
            continue

        if 'bh_' in arquivo:
            continue
            if 'monopole' in arquivo:     axi = axs[0]
            elif 'quadrupole' in arquivo: axi = axs[1]
            else:                         axi = axs[2]

        if 'bhg_' in arquivo:
            # continue
            if 'monopole' in arquivo:     axi = axs[0]
            elif 'quadrupole' in arquivo: axi = axs[1]
            else:                         axi = axs[2]

        for i, theta in enumerate(np.unique(data[:,1])):
            mask = data[:,1] == theta
            Ns_local = data[:,0][mask]
            t_local  = data[:,4][mask]
            axi.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
            axi.plot(Ns_local, t_local, lw=.5)

    # subpasta = "out_brucutuvi/forces_only_time_dehnen/"

    # for arquivo in os.listdir(subpasta):
    #     arq = subpasta + arquivo
        
    #     data = np.loadtxt(arq)
    #     Ns = data[:,0]

    #     Ns_dehnen = []
    #     time_dehnen = []
    #     theta_dehnen = []

    #     for N in Ns_unique:
    #         mask = data[:,0] == N
    #         Nsi = Ns[mask]
    #         Ns_dehnen += Nsi.tolist()
    #         theta_dehnen += data[:,1][mask].tolist()
    #         time_dehnen += data[:,4][mask].tolist()

    #     if 'monopole' in arquivo:     axi = ax[0]
    #     elif 'quadrupole' in arquivo: axi = ax[1]
    #     else:                         axi = ax[2]

    #     Ns_dehnen = np.array(Ns_dehnen)
    #     theta_dehnen = np.array(theta_dehnen)
    #     time_dehnen = np.array(time_dehnen)

    #     for i, theta in enumerate(np.unique(theta_dehnen)):
    #         mask = theta_dehnen == theta
    #         Ns_local = Ns_dehnen[mask]
    #         t_local  = time_dehnen[mask]
    #         axi.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
    #         axi.plot(Ns_local, t_local, lw=.5)

    # axs[0,0].set_ylabel("BH Clássico")
    # axs[1,0].set_ylabel("BH Grupos")
    # axs[2,0].set_ylabel("Dehnen")

    # axs[0,0].set_title("Monopolo")
    # axs[0,1].set_title("Quadrupolo")
    # axs[0,2].set_title("Octupolo")

    # axs[2,0].set_xlabel(r"$N$")
    # axs[2,1].set_xlabel(r"$N$")
    # axs[2,2].set_xlabel(r"$N$")

handles, labels = axs.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=10, markerscale=2)

for axi in axs.flat:
    x = Ns_unique[1:-2]
    axi.plot(x, 5e-9 * x, c='black', linestyle='--')
    axi.text(x[1], 8e-9 * x[1], r"$\propto N$", ha='center', va='center')
    
    axi.set_xlabel(r"$N$")

axs[0].set_ylabel(r"tempo (s) / $N$")

fig.suptitle(rf"Barnes-Hut Clássico, $N$ entre $10^4$ e $87333$")
# fig.suptitle(rf"Barnes-Hut Grupos, $N$ entre $10^4$ e $87333$")
# fig.suptitle(rf"Dehnen, $N$ entre $10^4$ e $87333$")

fig.tight_layout(rect=[0, 0.04, 1, 1])

plt.savefig(f"../img/nlogn_bh.png", dpi=200)
# plt.savefig(f"../img/nlogn_bhg.png", dpi=200)