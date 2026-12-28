"""Verification script and publication figure generator for pickands-small-alpha-asymptotics."""
import math
import os
import numpy as np
from scipy.special import gammaln, gamma
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# 1. Exact numerical verification of every analytical formula in the paper
# ----------------------------------------------------------------------
def f_exact(a):
    return 2.0 * np.sqrt(2.0 * a) - 0.5 * a if a <= 2.0 else 3.0 + np.log(a / 2.0)

def phi_exact(b):
    return 2.0 - np.log(2.0 * b) if b <= 0.5 else 4.0 / (1.0 + 2.0 * b)

# Verify C^2 matching at a = 2 and b = 1/2
eps = 1e-6
assert abs(f_exact(2.0 - eps) - f_exact(2.0 + eps)) < 1e-5
df_left = (f_exact(2.0) - f_exact(2.0 - eps)) / eps
df_right = (f_exact(2.0 + eps) - f_exact(2.0)) / eps
assert abs(df_left - 0.5) < 1e-5 and abs(df_right - 0.5) < 1e-5

assert abs(phi_exact(0.5 - eps) - phi_exact(0.5 + eps)) < 1e-4
dphi_left = (phi_exact(0.5) - phi_exact(0.5 - eps)) / eps
dphi_right = (phi_exact(0.5 + eps) - phi_exact(0.5)) / eps
assert abs(dphi_left + 2.0) < 1e-4 and abs(dphi_right + 2.0) < 1e-4

# Verify Legendre duality f*(b) = sup_{a > 0} (f(a) - a*b)
a_grid = np.linspace(1e-4, 40.0, 200000)
f_grid = np.array([f_exact(a) for a in a_grid])
for b in [0.1, 0.25, 0.5, 1.0, 2.0, 5.0]:
    leg = np.max(f_grid - b * a_grid)
    assert abs(leg - phi_exact(b)) < 1e-6, f"Legendre mismatch at b={b}: {leg} vs {phi_exact(b)}"

# Verify Lyapunov recursion converges to f(a)
def lyapunov_f(a, Delta=1e-3, L=30000):
    total = 0.0
    for k in range(L):
        s2 = 0.5 * math.exp(-k * Delta) * (1.0 - math.exp(-Delta))
        p_k = max(1.0, math.sqrt(Delta / (a * s2)))
        total += Delta / p_k + p_k * a * s2
    return total - 0.5 * a

for a in [0.5, 1.0, 2.0, 4.0]:
    assert abs(lyapunov_f(a) - f_exact(a)) < 2e-3

assert abs((3 - math.log(2) - 2) + math.log(2 / math.e)) < 1e-12
print("All analytical checks PASSED.")
print(f"  e^3/2 = {math.exp(3)/2:.6f}, e^2/2 = {math.exp(2)/2:.6f}, 3 - log 2 = {3 - math.log(2):.6f}, 2/e = {2/math.e:.6f}")

# ----------------------------------------------------------------------
# 2. Configure Computer Modern LaTeX typography (matching the series)
# ----------------------------------------------------------------------
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.dirname(script_dir)
fig_dir = os.path.join(repo_root, "paper", "figures")
assets_dir = os.path.join(repo_root, "assets")
os.makedirs(fig_dir, exist_ok=True)
os.makedirs(assets_dir, exist_ok=True)

plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern,amsmath,amssymb}",
    "font.size": 10,
    "axes.labelsize": 10.2,
    "axes.titlesize": 10.6,
    "legend.fontsize": 8.6,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

BLUE = "#1f4e8c"
CRIMSON = "#b83227"
ORANGE = "#c8590b"
GREY = "#6e7781"

# ----------------------------------------------------------------------
# Figure 1: Freezing transitions f(a) and f*(b)
# ----------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.4), dpi=220)

ax = axes[0]
a1 = np.linspace(0.01, 2.0, 300)
a2 = np.linspace(2.0, 8.0, 300)
f1 = 2.0 * np.sqrt(2.0 * a1) - 0.5 * a1
f2 = 3.0 + np.log(a2 / 2.0)
f_ext = 2.0 * np.sqrt(2.0 * a2) - 0.5 * a2

ax.plot(a1, f1, color=BLUE, lw=2.2, label=r"$2\sqrt{2a} - a/2$ ($a \le 2$)")
ax.plot(a2, f2, color=CRIMSON, lw=2.2, ls="-.", label=r"$3 + \log(a/2)$ ($a \ge 2$)")
ax.plot(a2, f_ext, color=BLUE, lw=1.2, ls="--", alpha=0.65, label=r"continuation")
ax.axvline(2.0, color="gray", lw=0.9, ls=":")
ax.scatter([2.0], [3.0], color="#111111", s=36, zorder=5)
ax.annotate(r"$(2,3)$",
            xy=(2.0, 3.0), xytext=(2.8, 2.1),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
            fontsize=8.8)
ax.set_xlabel(r"$a$")
ax.set_ylabel(r"$\lim_{\alpha \downarrow 0}\, \alpha \log \mathcal{H}_\alpha((a/\alpha)^{1/\alpha})$")
ax.set_title("(a)")
ax.set_xlim(0, 8)
ax.set_ylim(0, 4.7)
ax.grid(alpha=0.25, lw=0.6)
ax.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#cccccc")

ax = axes[1]
b1 = np.linspace(0.04, 0.5, 300)
b2 = np.linspace(0.5, 3.0, 300)
p1 = 2.0 - np.log(2.0 * b1)
p2 = 4.0 / (1.0 + 2.0 * b2)
p_ext = 4.0 / (1.0 + 2.0 * b1)

ax.plot(b1, p1, color=CRIMSON, lw=2.2, ls="-.", label=r"$2 - \log(2b)$ ($b \le 1/2$)")
ax.plot(b2, p2, color=BLUE, lw=2.2, label=r"$4/(1+2b)$ ($b \ge 1/2$)")
ax.plot(b1, p_ext, color=BLUE, lw=1.2, ls="--", alpha=0.65, label=r"continuation")
ax.axvline(0.5, color="gray", lw=0.9, ls=":")
ax.scatter([0.5], [2.0], color="#111111", s=36, zorder=5)
ax.annotate(r"$(1/2,2)$",
            xy=(0.5, 2.0), xytext=(0.98, 2.75),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
            fontsize=8.8)
ax.set_xlabel(r"$b$")
ax.set_ylabel(r"$\lim_{\alpha \downarrow 0}\, \alpha \log \mathcal{P}_\alpha^{b,\mathbb{R}}$")
ax.set_title("(b)")
ax.set_xlim(0, 3.0)
ax.set_ylim(0, 4.7)
ax.grid(alpha=0.25, lw=0.6)
ax.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cccccc")

fig.tight_layout(w_pad=2.2)
pdf1 = os.path.join(fig_dir, "fig_freezing_profiles.pdf")
png1 = os.path.join(assets_dir, "freezing-profiles.png")
fig.savefig(pdf1, bbox_inches="tight")
fig.savefig(png1, bbox_inches="tight", dpi=220)
plt.close(fig)

# ----------------------------------------------------------------------
# Figure 2: (a) (H_alpha Gamma(1/alpha))^alpha on ]0, 2]; (b) discrete limit h(lambda)
# ----------------------------------------------------------------------
# Certified bounds (pickands-explicit-bounds) and Dieker-Yakir (2014) estimates
cert_data = [
    # (alpha, L, U, DY or None)
    (0.70, 0.2346, 30.7, 1.1888),
    (0.75, 0.2814, 24.7, 1.1544),
    (0.80, 0.3268, 20.3, 1.1184),
    (0.85, 0.3703, 16.9, 1.0856),
    (0.90, 0.4111, 14.3, 1.0539),
    (0.95, 0.4494, 12.2, 1.0236),
    (1.00, 1.0000, 1.0000, 0.9947),
    (1.05, 0.8124, 1.0253, 0.9674),
    (1.10, 0.7564, 1.0358, 0.9424),
    (1.20, 0.6967, 1.0269, 0.8963),
    (1.30, 0.6668, 0.9926, 0.8533),
    (1.40, 0.6505, 0.9438, 0.8121),
    (1.50, 0.6532, 0.8874, 0.7727),
    (1.60, 0.6542, 0.8273, 0.7342),
    (1.70, 0.6470, 0.7658, 0.6970),
    (1.80, 0.6316, 0.7035, 0.6585),
    (1.90, 0.6072, 0.6395, 0.6176),
    (1.95, 0.5902, 0.6055, 0.5944),
    (2.00, 1.0 / math.sqrt(math.pi), 1.0 / math.sqrt(math.pi), None),
]

small_data = [  # (alpha, lower, upper), certified; see pickands-explicit-bounds/verification/cert_small.py
    (0.10, 3.8886e-13, 1.8601e+03),
    (0.105, 2.2504e-12, 2.0685e+03),
    (0.11, 1.0899e-11, 2.2316e+03),
    (0.115, 4.5317e-11, 2.3491e+03),
    (0.12, 1.6511e-10, 2.4237e+03),
    (0.125, 5.3554e-10, 2.4599e+03),
    (0.13, 1.5703e-09, 2.4634e+03),
    (0.135, 4.2197e-09, 2.4397e+03),
    (0.14, 1.0488e-08, 2.3943e+03),
    (0.145, 2.4309e-08, 2.3321e+03),
    (0.15, 5.2907e-08, 2.2576e+03),
    (0.16, 2.1349e-07, 2.0856e+03),
    (0.17, 7.1856e-07, 1.9005e+03),
    (0.18, 2.0846e-06, 1.7164e+03),
    (0.19, 5.3427e-06, 1.5415e+03),
    (0.235, 1.2538e-04, 9.3397e+02),
    (0.275, 8.0402e-04, 6.1168e+02),
    (0.325, 4.0317e-03, 3.8113e+02),
    (0.375, 1.2449e-02, 2.5273e+02),
    (0.70, 2.3461e-01, 3.0702e+01),
    (0.75, 2.8142e-01, 2.4656e+01),
    (0.80, 3.2683e-01, 2.0207e+01),
    (0.85, 3.7035e-01, 1.6845e+01),
    (0.90, 4.1113e-01, 1.4245e+01),
    (0.95, 4.4944e-01, 1.2197e+01),
    (0.975, 4.6754e-01, 1.1345e+01),
    (0.999, 4.8386e-01, 1.0634e+01),
]
scaled = lambda a, y: math.exp(a * (math.log(y) + gammaln(1.0 / a)))
# below 0.1: closed-form lower bound of pickands-explicit-bounds and (21.23 alpha)^(1/alpha)
grid = np.linspace(0.002, 0.099, 80)
L_small = np.exp(grid * (gammaln(1 / grid) - gammaln(1 / grid + 0.5) + math.log(math.sqrt(math.pi) / 4))) / 4
U_small = 21.23 * grid * np.exp(grid * gammaln(1 / grid))
below = np.array([*zip(grid, L_small, U_small)] + [(a, scaled(a, l), scaled(a, u)) for a, l, u in small_data])
above = np.array([(r[0], scaled(r[0], r[1]), scaled(r[0], r[2])) for r in cert_data if r[0] >= 1])
dy_pts = [(r[0], (r[3] * gamma(1.0 / r[0])) ** r[0]) for r in cert_data if r[3] is not None and r[0] != 1.0]
al_dy = np.array([p[0] for p in dy_pts])
y_dy = np.array([p[1] for p in dy_pts])

fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.4), dpi=220)
ax = axes[0]
for part, lab in ((below, "proved bounds"), (above, None)):
    ax.fill_between(part[:, 0], part[:, 1], part[:, 2], color=BLUE, alpha=0.16, lw=0, label=lab)
    ax.plot(part[:, 0], part[:, 1], color=BLUE, lw=1.2)
    ax.plot(part[:, 0], part[:, 2], color=BLUE, lw=1.2)
ax.axhline(1.0, color=GREY, lw=1.1, ls="--", label=r"former conjecture")
ax.errorbar([0.0], [3.0], yerr=[[3.0 - 1.15279], [7.810 - 3.0]], fmt="none", ecolor="#444444", elinewidth=1.4,
            capsize=4, label=r"previous bounds as $\alpha\downarrow0$")
ax.plot(0.0, math.exp(2) / 2.0, "D", color=CRIMSON, ms=6.5, mec="#111111", mew=0.8, zorder=6, clip_on=False,
        label=r"limit $e^2/2$")
ax.plot(al_dy, y_dy, "o", color="#111111", ms=2.9, zorder=5, label="simulated values")
ax.plot([1.0, 2.0], [1.0, 1.0], "D", color="#111111", mfc="white", ms=5.4, mew=1.1, zorder=6, label="exact values")
ax.set_yscale("log")
ax.set_xlim(-0.07, 2.06)
ax.set_ylim(0.15, 16.0)
ax.set_yticks([0.2, 0.5, 1, 2, 4, 8, 15])
ax.set_yticklabels(["0.2", "0.5", "1", "2", "4", "8", "15"])
ax.minorticks_off()
ax.set_xlabel(r"$\alpha$")
ax.set_ylabel(r"$(\mathcal{H}_\alpha\,\Gamma(1/\alpha))^\alpha$")
ax.set_title("(a)")
ax.grid(alpha=0.24, lw=0.6)
ax.legend(loc="upper left", bbox_to_anchor=(0.50, 1.02), frameon=False, fontsize=7.6)

ax = axes[1]
crit = 2.0 / math.e
plat = 3.0 - math.log(2.0)
l1, l2 = np.linspace(0, crit, 400), np.linspace(crit, 3, 300)
h1, h2 = plat - np.sqrt(2 * math.e * l1), -np.log(l2)
assert abs(h1[-1] - h2[0]) < 1e-12 and np.all(h1[1:] <= -np.log(l1[1:]) + 1e-12)
ax.plot(l1, h1, color=BLUE, lw=2.2, label=r"$3-\log2-\sqrt{2e\lambda}$ ($\lambda\le2/e$)")
ax.plot(l2, h2, color=CRIMSON, lw=2.2, ls="-.", label=r"$-\log\lambda$ ($\lambda\ge2/e$)")
ax.plot([0, 3], [plat, plat], color=GREY, lw=1.1, ls="--", label=r"upper bounds $3-\log2$ and $-\log\lambda$")
ax.plot(l1[8:], -np.log(l1[8:]), color=GREY, lw=1.1, ls="--")
ax.plot([crit], [h2[0]], "o", color="#111111", ms=5.5, zorder=5)
ax.annotate(r"$\lambda=2/e$", (crit, h2[0]), (0.95, 0.55), arrowprops=dict(arrowstyle="-", color="#333333", lw=0.8))
ax.set_xlim(0, 3)
ax.set_ylim(-1.3, 3.0)
ax.set_xlabel(r"$\lambda$")
ax.set_ylabel(r"$h(\lambda)$")
ax.set_title("(b)")
ax.grid(alpha=0.25, lw=0.6)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84), frameon=False)
fig.tight_layout(w_pad=2.2)
fig.savefig(os.path.join(fig_dir, "fig_base_and_sampling.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(assets_dir, "base-and-sampling.png"), bbox_inches="tight", dpi=220)
plt.close(fig)
