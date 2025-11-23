import matplotlib.pyplot as plt
import pandas as pd


time_data = pd.read_csv("results-lag-time.csv")
mesh_data = pd.read_csv("results-lag-mesh.csv")

plt.style.use("sciart.mplstyle")

# Time dependencies
fig, ax = plt.subplots(num="p")
ax.plot(
    time_data["t"]*1e3, time_data["p_piston"]*1e-6,
    c="k", label=r"$p_{\text{п}}$"
)
ax.plot(
    time_data["t"]*1e3, time_data["p_breech"]*1e-6,
    c="gray", label=r"$p_{\text{д}}$"
)
ax.set(xlabel="$t$, мс", ylabel="$p$, МПа")
ax.legend()
ax.grid(True)

fig.savefig("pressures")

fig, (ax1, ax2) = plt.subplots(ncols=2, num="v and x", figsize=(8.2, 4.8))
ax1.plot(time_data["t"]*1e3, time_data["x_piston"], c="k")
ax1.set(xlabel="$t$, мс", ylabel=r"$x_{\text{п}}$, м")
ax1.grid(True)
ax2.plot(time_data["t"]*1e3, time_data["v_piston"], c="k")
ax2.set(xlabel="$t$, мс", ylabel=r"$v_{\text{п}}$, м/с")
ax2.grid(True)

fig.savefig("speed_and_coordinate")

# Distributions at the end
fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(
    nrows=2, ncols=2, num="distributions", figsize=(12.2, 7.5)
)
ax1.plot(mesh_data["x"], mesh_data["v"], c="k")
ax1.set(xlabel="$x$, м", ylabel="$v$, м/с")
ax2.plot(mesh_data["x"], mesh_data["p"] * 1e-6, c="k")
ax2.set(xlabel="$x$, м", ylabel="$p$, МПа")
ax3.plot(mesh_data["x"], mesh_data["rho"], c="k")
ax3.set(xlabel="$x$, м", ylabel=r"$\mathrm{\rho}$, кг/м$^3$")
ax4.plot(mesh_data["x"], mesh_data["e"] * 1e-3, c="k")
ax4.set(xlabel="$x$, м", ylabel=r"$\mathrm{\varepsilon}$, кДж/кг")

fig.savefig("distributions")

plt.show()
