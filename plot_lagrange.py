import matplotlib.pyplot as plt
import pandas as pd


data = pd.read_csv("lagrange_results.csv")

plt.style.use("bmh")

fig, ax = plt.subplots(num="p")
ax.plot(data["t"]*1e3, data["p_piston"]*1e-6, label=r"$p_{\text{п}}$")
ax.plot(data["t"]*1e3, data["p_breech"]*1e-6, label=r"$p_{\text{д}}$")
ax.set(xlabel="$t$, мс", ylabel="$p$, МПа")
ax.legend()
ax.grid(True)

fig, (ax1, ax2) = plt.subplots(ncols=2, num="v and x", figsize=(8.2, 4.8))
ax1.plot(data["t"]*1e3, data["x_piston"])
ax1.set(xlabel="$t$, мс", ylabel=r"$x_{\text{п}}$, м")
ax1.grid(True)
ax2.plot(data["t"]*1e3, data["v_piston"])
ax2.set(xlabel="$t$, мс", ylabel=r"$v_{\text{п}}$, м/с")
ax2.grid(True)

plt.show()
