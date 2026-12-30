import numpy as np
import matplotlib.pyplot as plt
import os

pasta = "out_brucutuvi_NEW/"

markers = ["*", "^", "x", "d"]

ps = ["1", "5", "10", "20", "30", "40"]

for p in ps:

    fig, axs = plt.subplots(3, 3, figsize=(6,5), sharex=True, sharey=True)
    axs[0,0].set_yscale('log')
    axs[0,0].set_xscale('log')

    thetas_uniques = [-1.0, 0.25, 0.5, 0.75, 1.0]

    subpasta = pasta + f"forces_only_time_p{p}/"

    for arquivo in os.listdir(subpasta):
        arq = subpasta + arquivo
        
        data = np.loadtxt(arq)
        Ns = data[:,0]
        Ns_unique = np.unique(Ns)

        # direct
        if 'direct' in arquivo:
            for ax in axs.flat:
                mask = data[:,1] == -1.0
                Ns_local = data[:,0][mask]
                t_local  = data[:,4][mask]
                ax.scatter(Ns_local, t_local, c='black', s=20, label="Dir.")
                ax.plot(Ns_local, t_local, c='black', lw=.5)
            continue

        if 'bh_' in arquivo:
            if 'monopole' in arquivo:     ax = axs[0,0]
            elif 'quadrupole' in arquivo: ax = axs[0,1]
            else:                         ax = axs[0,2]

        if 'bhg_' in arquivo:
            if 'monopole' in arquivo:     ax = axs[1,0]
            elif 'quadrupole' in arquivo: ax = axs[1,1]
            else:                         ax = axs[1,2]

        for i, theta in enumerate(np.unique(data[:,1])):
            mask = data[:,1] == theta
            Ns_local = data[:,0][mask]
            t_local  = data[:,4][mask]
            ax.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
            ax.plot(Ns_local, t_local, lw=.5)

    subpasta = "out_brucutuvi/forces_only_time_dehnen/"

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

        if 'monopole' in arquivo:     ax = axs[2,0]
        elif 'quadrupole' in arquivo: ax = axs[2,1]
        else:                         ax = axs[2,2]

        Ns_dehnen = np.array(Ns_dehnen)
        theta_dehnen = np.array(theta_dehnen)
        time_dehnen = np.array(time_dehnen)

        for i, theta in enumerate(np.unique(theta_dehnen)):
            mask = theta_dehnen == theta
            Ns_local = Ns_dehnen[mask]
            t_local  = time_dehnen[mask]
            ax.scatter(Ns_local, t_local, label=rf"$\theta={theta}$", marker=markers[i], s=20)
            ax.plot(Ns_local, t_local, lw=.5)

    axs[0,0].set_ylabel("BH Clássico")
    axs[1,0].set_ylabel("BH Grupos")
    axs[2,0].set_ylabel("Dehnen")

    axs[0,0].set_title("Monopolo")
    axs[0,1].set_title("Quadrupolo")
    axs[0,2].set_title("Octupolo")

    axs[2,0].set_xlabel(r"$N$")
    axs[2,1].set_xlabel(r"$N$")
    axs[2,2].set_xlabel(r"$N$")

    handles, labels = axs.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=10, markerscale=2)

    fig.suptitle(rf"Comparação, $N$ entre $10^4$ e $87333$ (P={p})")

    fig.tight_layout(rect=[0, 0.04, 1, 1])

    plt.savefig(f"comparacao_geral_p{p}.png")