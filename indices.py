import matplotlib.pyplot as plt
import numpy as np

fig, axs = plt.subplots(1, 2, figsize=(4,2), sharex=True, sharey=True, subplot_kw={'box_aspect': 1})

quadrado = [
    [0.0, 0.0],
    [1.0, 0.0],
    [1.0, 1.0],
    [0.0, 1.0],
    [0.0, 0.0]
]

x, y = list(zip(*quadrado))

for ax in axs.flat:
    ax.plot(x, y, c='black')
    ax.plot([0.0, 0.5, 0.5, 0.0, 0.0], [0.0, 0.0, 0.5, 0.5, 0.0], c='black')
    ax.plot([0.5, 1.0, 1.0, 0.5, 0.5], [0.5, 0.5, 1.0, 1.0, 0.5], c='black')

xn = 0.5
yn = 0.5

pontos = [[0.25, 0.25], [0.75, 0.25], [0.25, 0.75], [0.75, 0.75]]

for x, y in pontos:
    dx = 1 if x >= xn else 0
    dy = 2 if y <  yn  else 0
    i = 1 + dx + dy
    axs[0].text(x, y, i, ha='center', va='center')

for x, y in pontos:
    dx = 1 if x >= xn else 0
    dy = 2 if y <  yn  else 0
    i = 1 + dx + dy + 4
    axs[1].text(x, y, i, ha='center', va='center')

axs[0].set_title(r"$z_p \geq z_n$")
axs[1].set_title(r"$z_p < z_n$")

for ax in axs.flat:
    ax.axis('off')

plt.tight_layout()
plt.savefig("indices.png", dpi=200)