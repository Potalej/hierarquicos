import matplotlib.pyplot as plt
import numpy as np

cor = "#bb8cd1"

testes = ["direct", "bhmono", "bhquad", "bhoctu", "dehnenmono_4", "dehnenquad", "dehnenoctu"]
theta_colors = ['red', 'green', 'blue', 'red', 'green', 'blue']

fig, axs = plt.subplots(2, 4, figsize=(10,4), sharex=True, sharey=True)

for t, teste in enumerate(testes):
    data = np.loadtxt(f'out/testing/test_{teste}.txt')

    N = data[:,0]
    method = data[:,1]
    thetas = data[:,2]
    error = data[:,3]
    print(teste, method[0])

    if "direct" in teste:
        thetas_un = np.unique(thetas)
        thetas_un.sort()

        for i, theta in enumerate(thetas_un):
            mask = data[:,2] == theta
            error_masked = error[mask]
            N_masked = N[mask]
            for j, Ni in enumerate(np.unique(N)):
                N_mask = data[mask][:,0] == Ni
                x = N_masked[N_mask]
                y = error_masked[N_mask]
                for ax in axs.flat:
                    ax.scatter(x, y, s=10, c="black", zorder=10)
        
        for ax in axs.flat:
            ax.scatter(0, -10, label="PP", c='black')

    else:
        thetas_un = np.unique(thetas)
        thetas_un.sort()

        linha = 0 if "bh" in teste else 1

        for i, theta in enumerate(thetas_un):
            mask = data[:,2] == theta
            error_masked = error[mask]
            N_masked = N[mask]
            axs[linha, i].set_title(rf"$\theta={theta}$")
            for j, Ni in enumerate(np.unique(N)):
                N_mask = data[mask][:,0] == Ni
                x = N_masked[N_mask]
                y = error_masked[N_mask]
                axs[linha, i].scatter(x, y, s=10, c=theta_colors[t-1], zorder=10)

        for i in range(len(axs)):
            # axs[i].scatter(0, -10, label=teste, c=theta_colors[t-1])
            if method[0] in [20, 30]: label = "Monopolo"
            if method[0] in [21, 31]: label = "Quadrupolo"
            if method[0] in [22, 32]: label = "Octupolo"
            axs[linha, i].scatter(0, -10, label=f"{label}", c=theta_colors[t-1])

for ax in axs.flat:
    ax.set_xscale('log', base=2)
    ax.set_yscale('log')
    ax.grid(True)
    #ax.legend()
    ax.set_ylim(1e-13, 1e-5)
# plt.legend()

for ax in axs[1,:]:
    ax.set_xlabel(r"$N$")

axs[0,0].set_ylabel("Barnes-Hut")
axs[1,0].set_ylabel("Dehnen")


handles, labels = axs.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=10, markerscale=2)
fig.suptitle(r'Aproximação do erro de simetria $\langle|D_x F - D_x^t F|\rangle$')
fig.tight_layout(rect=[0, 0.06, 1, 0.99])

plt.savefig("aproximacao_erro_simetria_hierarquicos.png")
