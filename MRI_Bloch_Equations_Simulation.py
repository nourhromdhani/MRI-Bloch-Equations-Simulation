"""Bloch equation simulation: free precession and relaxation after a 90° pulse.

Signals are shown in a rotating frame. Real protons precess at ~42.6 MHz at 1 T,
far too fast to plot over 5 s, so we subtract a reference frequency chosen
F_OFFSET Hz below the Larmor frequency. Only that slow difference is visible.
"""
import numpy as np
import matplotlib.pyplot as plt

# Constants
GAMMA = 267.5e6      # proton gyromagnetic ratio (rad/s/T)
B0 = 1.0             # main field (T)
F_OFFSET = 2.0       # visible precession frequency at B0 (Hz)
OMEGA_REF = GAMMA * B0 - 2 * np.pi * F_OFFSET  # rotating frame (rad/s)

# Material properties: equilibrium magnetization, T1 (s), T2 (s)
M0_A, T1_A, T2_A = 1.0, 1.0, 0.5
M0_B, T1_B, T2_B = 0.8, 1.2, 0.8

t = np.linspace(0, 5, 2000)


def bloch_equation(M0, T1, T2, t, B0=B0):
    """Return Mx, My, Mz at times t, starting from M = (M0, 0, 0)."""
    omega = GAMMA * B0 - OMEGA_REF
    Mx = M0 * np.exp(-t / T2) * np.cos(omega * t)
    My = -M0 * np.exp(-t / T2) * np.sin(omega * t)  # protons turn clockwise
    Mz = M0 * (1 - np.exp(-t / T1))
    return Mx, My, Mz


A = bloch_equation(M0_A, T1_A, T2_A, t)
B = bloch_equation(M0_B, T1_B, T2_B, t)

# Figure 1: trajectories and components
fig = plt.figure(figsize=(14, 5), layout="constrained")

ax = fig.add_subplot(131, projection="3d")
ax.plot(*A, label="Tissue A")
ax.plot(*B, label="Tissue B")
ax.set(xlabel="Mx", ylabel="My", zlabel="Mz", title="Magnetization trajectory")
ax.legend()

for pos, name, M in [(132, "Tissue A", A), (133, "Tissue B", B)]:
    ax = fig.add_subplot(pos)
    for component, label in zip(M, ["Mx", "My", "Mz"]):
        ax.plot(t, component, label=label)
    ax.set(xlabel="Time (s)", ylabel="Magnetization", title=name, ylim=(-1.05, 1.05))
    ax.grid(alpha=0.3)
    ax.legend()

# Figure 2: effect of B0, T1 and T2 (tissue A, one parameter at a time)
fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), layout="constrained")

# Tiny field changes: 0.05 microtesla already shifts the frequency by ~2 Hz
for dB in [0, 2e-8, 5e-8]:
    Mx, _, _ = bloch_equation(M0_A, T1_A, T2_A, t, B0=B0 + dB)
    f = (GAMMA * (B0 + dB) - OMEGA_REF) / (2 * np.pi)
    axes[0].plot(t, Mx, label=f"B0 + {dB * 1e6:.2f} µT ({f:.1f} Hz)")
axes[0].set(title="Effect of B0: precession speed", ylabel="Mx", xlim=(0, 2))

for T1 in [0.5, 1, 2]:
    _, _, Mz = bloch_equation(M0_A, T1, T2_A, t)
    axes[1].plot(t, Mz, label=f"T1 = {T1} s")
axes[1].set(title="Effect of T1: recovery of Mz", ylabel="Mz")

for T2 in [0.2, 0.5, 1]:
    Mx, My, _ = bloch_equation(M0_A, T1_A, T2, t)
    axes[2].plot(t, np.hypot(Mx, My), label=f"T2 = {T2} s")
axes[2].set(title="Effect of T2: decay of transverse signal", ylabel="|Mxy|")

for ax in axes:
    ax.set_xlabel("Time (s)")
    ax.grid(alpha=0.3)
    ax.legend()

plt.show()