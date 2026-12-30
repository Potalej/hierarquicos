import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "monospace"

folders = {
    r'Plummer ($b=3 \pi/16$)': 'out/test_time_tree_plummer',
    r'Hernquist ($a=1/3$)': 'out/test_time_tree_hernquist'
}
fig, axs = plt.subplots(2, 2, figsize=(10,6), sharex=True)

for i, profile in enumerate(folders):
    folder = folders[profile]

    data_monopole   = np.loadtxt(folder + '/monopole.txt')
    data_quadrupole = np.loadtxt(folder + '/quadrupole.txt')
    data_octupole   = np.loadtxt(folder + '/octupole.txt')

    N = data_monopole[:,0]

    ind = 3
    time_mono = data_monopole[:,ind] - data_monopole[:,4]
    time_quad = data_quadrupole[:,ind] - data_quadrupole[:,4]
    time_octu = data_octupole[:,ind] - data_octupole[:,4]

    quad_mono = time_quad / time_mono
    octu_mono = time_octu / time_mono

    quad_mono_media = []
    octu_mono_media = []
    Ns = np.unique(N)

    colors = ['tab:blue', 'tab:orange', 'tab:green']

    axs[i,0].scatter(N, time_mono, label='monopolo', c=colors[0])
    axs[i,0].scatter(N, time_quad, label='quadrupolo', c=colors[1])
    axs[i,0].scatter(N, time_octu, label='octupolo', c=colors[2])
    
    x = Ns[3:-3]
    axs[i,0].plot(x, 1e-7 * x * np.log2(x), linestyle='--', c='black')
    axs[i,0].text(1.4e4, 3e-2, r"$\propto N \log N$", rotation=26, fontsize=12)

    axs[i,0].set_yscale('log')
    axs[i,0].grid(True)

    for Ni in Ns:
        mask = N == Ni
        quad_mono_media.append(np.median(quad_mono[mask]))
        octu_mono_media.append(np.median(octu_mono[mask]))

        y = quad_mono[mask]
        axs[i,1].plot([Ni, Ni], [min(y), max(y)], c=colors[1])

        y = octu_mono[mask]
        axs[i,1].plot([Ni, Ni], [min(y), max(y)], c=colors[2])

    axs[i,1].scatter(Ns, quad_mono_media, label="quadrupolo", c=colors[1])
    axs[i,1].scatter(Ns, octu_mono_media, label="octupolo", c=colors[2])
    axs[i,1].scatter(N, time_mono / time_mono, label="monopolo", c=colors[0])

    # axs.scatter(N, quad_mono, label="quad x mono")
    # axs.scatter(N, octu_mono, label="octu x mono")

    axs[i,1].set_xscale('log')
    axs[i,1].set_xlabel(r"$N$")
    axs[i,0].set_xlabel(r"$N$")
    axs[i,1].grid(True)
    axs[i,1].set_title(profile)
    axs[i,0].set_title(profile)

axs[0,0].set_ylim(3e-4, 1.8e-0)
axs[1,0].set_ylim(3e-4, 1.8e-0)

axs[0,0].set_ylabel(r'tempo (s)', fontsize=12)
axs[1,0].set_ylabel(r'tempo (s)', fontsize=12)

axs[0,1].set_ylabel(r'$t_\text{mult.} / t_\text{mono.}$', fontsize=12)
axs[1,1].set_ylabel(r'$t_\text{mult.} / t_\text{mono.}$', fontsize=12)

axs[0,1].set_ylim(0.95, 1.8)
axs[1,1].set_ylim(0.95, 1.8)

handles, labels = axs.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=10, markerscale=2)

# fig.suptitle("", fontsize=15)
fig.tight_layout(rect=[0, 0.03, 1, 0.99])
plt.savefig("test_time_tree_plummer_hernquist.png", dpi=200)
plt.close()


fig, ax = plt.subplots(1,1,figsize=(5,3))
ax.scatter(N, time_mono, marker='+', zorder=10, s=50, c='black', label="Experimentos")
Ns = np.unique(N)

f = (1.0/3.0) * N * np.log2(N)

ax.plot(N, 1e-7 * f, c='black', zorder=9, linestyle='--', label=r"$10^{-7} \cdot \dfrac{1}{3} N \log_2{N}$")

ax.set_ylabel("tempo (s)")
ax.set_xlabel(r"$N$")
ax.legend()
ax.set_xscale('log')
ax.set_yscale('log')
plt.tight_layout()
plt.savefig("test_time_NlogN_hernquist.png", dpi=200)