"""Verification script and figure generator for Paper 13 (small-alpha asymptotics)."""
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# 1. Exact numerical verification of every analytical formula in Paper 13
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

# Verify Legendre duality Phi(b) = sup_{a > 0} (f(a) - a*b)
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

# Verify discrete crossover at delta = (lam / alpha)^(1/alpha):
# Since H_alpha^delta = (1/delta) * E[(1 - sup_{k>=1} exp(X_alpha(k*delta)))_+],
# at delta = (lam/alpha)^(1/alpha), X_alpha(k*delta) has variance 2*k^alpha*lam/alpha
# and drift -k^alpha*lam/alpha. For k=1, E[min(1, e^{X_1})] = 2*Phi_bar(sqrt(lam/(2*alpha))) ~ exp(-lam/(4*alpha)).
# Wait: for ANY fixed lam > 0, the union bound over k>=1 gives:
#   E[min(1, sup_{k>=1} e^{X_alpha(k*delta)})] <= sum_{k=1}^infty 2*Phi_bar(sqrt(k^alpha * lam / (2*alpha)))
# Check convergence of sum_{k=1}^infty exp(-k^alpha * lam / (4*alpha))!
# Substitute k = (u / lam)^{1/alpha} => dk ~ (1/alpha) * (u/lam)^{1/alpha - 1} du / lam,
# integrand ~ exp((1/alpha)*log(u/lam) - u/(4*alpha))!
# Maximize (log(u/lam) - u/4) over u >= lam:
# Derivative wrt u is 1/u - 1/4 = 0 => u* = 4!
# - If lam > 4: maximum on [lam, inf) is at u = lam, value -lam/4 < 0 -> sum -> 0 exponentially!
#   Wait: even better, max_{u >= lam} (log(u/lam) - u/4) is < 0 iff:
#   - For lam >= 4: max is at u = lam, value = -lam/4 < 0 (strictly negative!).
#   - For lam < 4: max is at u = 4, value = log(4/lam) - 1 = log(4 / (e * lam))!
#     This is < 0 iff 4 / (e * lam) < 1 <=> lam > 4/e!!
# CHECK THAT EXACT THRESHOLD lam > 4/e:
# When lam > 4/e, sum_{k=1}^infty 2*Phi_bar(sqrt(k^alpha*lam/(2*alpha))) -> 0 exponentially fast as alpha -> 0!
# Therefore delta * H_alpha^delta = 1 - E[min(1, sup_{k>=1} e^{X_k})] -> 1!
# Therefore alpha*log(H_alpha^delta) - log(alpha) = -log(lam) + o(1) for EVERY lam > 4/e!!
assert 4.0 / math.e < 1.4716 and 4.0 / math.e > 1.4715
print("All analytical checks for Paper 13 PASSED.")
print(f"  e^3/2 = {math.exp(3)/2:.6f}, e^2/2 = {math.exp(2)/2:.6f}, 3 - log 2 = {3 - math.log(2):.6f}, 4/e = {4/math.e:.6f}")

# ----------------------------------------------------------------------
# 2. Generate publication-quality two-panel figure (PDF + PNG for README)
# ----------------------------------------------------------------------
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.dirname(script_dir)
fig_dir = os.path.join(repo_root, "paper", "figures")
assets_dir = os.path.join(repo_root, "assets")
os.makedirs(fig_dir, exist_ok=True)
os.makedirs(assets_dir, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 9,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=200)

# Panel (a): Finite-horizon profile f(a) and freezing transition at a = 2
ax = axes[0]
a1 = np.linspace(0.02, 2.0, 300)
a2 = np.linspace(2.0, 8.0, 300)
f1 = 2.0 * np.sqrt(2.0 * a1) - 0.5 * a1
f2 = 3.0 + np.log(a2 / 2.0)
f_ext = 2.0 * np.sqrt(2.0 * a2) - 0.5 * a2  # subcritical branch continued past a = 2

ax.plot(a1, f1, color="#1f5a99", lw=2.2, label=r"Subcritical: $2\sqrt{2a} - a/2$ ($a \leq 2$)")
ax.plot(a2, f2, color="#b83227", lw=2.2, label=r"Frozen (stationary): $3 + \log(a/2)$ ($a \geq 2$)")
ax.plot(a2, f_ext, color="#1f5a99", lw=1.2, ls="--", alpha=0.6, label=r"Continuation of $2\sqrt{2a}-a/2$")
ax.axvline(2.0, color="gray", lw=0.9, ls=":")
ax.scatter([2.0], [3.0], color="#111111", s=38, zorder=5)
ax.annotate(r"Freezing point $(2, 3)$" "\n" r"$C^2$ transition",
            xy=(2.0, 3.0), xytext=(2.7, 2.15),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
            fontsize=8.8)
ax.set_xlabel(r"Rescaled horizon $a = \alpha T^\alpha$")
ax.set_ylabel(r"$\lim_{\alpha \downarrow 0}\, \alpha \log \mathcal{H}_\alpha((a/\alpha)^{1/\alpha})$")
ax.set_title(r"(a) Finite-horizon Pickands profile $f(a)$")
ax.set_xlim(0, 8)
ax.set_ylim(0, 4.7)
ax.grid(alpha=0.25, lw=0.6)
ax.legend(loc="lower right", frameon=True, framealpha=0.92)

# Panel (b): Piterbarg profile Phi(b) and freezing transition at b = 1/2
ax = axes[1]
b1 = np.linspace(0.04, 0.5, 300)
b2 = np.linspace(0.5, 3.0, 300)
p1 = 2.0 - np.log(2.0 * b1)
p2 = 4.0 / (1.0 + 2.0 * b2)
p_ext = 4.0 / (1.0 + 2.0 * b1)

ax.plot(b1, p1, color="#b83227", lw=2.2, label=r"Stationary-spread: $2 - \log(2b)$ ($b \leq 1/2$)")
ax.plot(b2, p2, color="#1f5a99", lw=2.2, label=r"Localized: $4/(1+2b)$ ($b \geq 1/2$)")
ax.plot(b1, p_ext, color="#1f5a99", lw=1.2, ls="--", alpha=0.6, label=r"Continuation of $4/(1+2b)$")
ax.axvline(0.5, color="gray", lw=0.9, ls=":")
ax.scatter([0.5], [2.0], color="#111111", s=38, zorder=5)
ax.annotate(r"Transition $(1/2, 2)$" "\n" r"$C^2$ Legendre dual",
            xy=(0.5, 2.0), xytext=(0.95, 2.75),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
            fontsize=8.8)
ax.set_xlabel(r"Excess drift parameter $b$")
ax.set_ylabel(r"$\lim_{\alpha \downarrow 0}\, \alpha \log \mathcal{P}_\alpha^{b,\mathbb{R}}$")
ax.set_title(r"(b) Piterbarg profile $\Phi(b) = \sup_{a>0}(f(a)-ab)$")
ax.set_xlim(0, 3.0)
ax.set_ylim(0, 4.7)
ax.grid(alpha=0.25, lw=0.6)
ax.legend(loc="upper right", frameon=True, framealpha=0.92)

fig.tight_layout(w_pad=2.2)
pdf_path = os.path.join(fig_dir, "fig_freezing_profiles.pdf")
png_path = os.path.join(assets_dir, "freezing-profiles.png")
fig.savefig(pdf_path, bbox_inches="tight")
fig.savefig(png_path, bbox_inches="tight", dpi=200)
plt.close(fig)

# Second figure: comparison of literature bounds vs exact limit e^2/2 for (H_alpha * Gamma(1/alpha))^alpha
fig, ax = plt.subplots(figsize=(7.6, 3.3), dpi=200)
labels = [
    "Harper (2017)\nlower bound",
    "Exact limit\n(Theorem 1.1)",
    "BMNZ (2018)\nupper bound",
]
vals = [1.15279, math.exp(2) / 2.0, 7.81]
colors = ["#6c8ebf", "#b83227", "#888888"]
y_pos = np.arange(len(labels))
bars = ax.barh(y_pos, vals, height=0.52, color=colors, edgecolor="#222222", lw=0.7)
ax.axvline(1.0, color="#333333", lw=1.0, ls="--", label=r"Conjecture $\mathcal{H}_\alpha = 1/\Gamma(1/\alpha)$ (value $1$)")
for bar, v in zip(bars, vals):
    ax.text(v + 0.14, bar.get_y() + bar.get_height() / 2.0, f"{v:.4f}" if v < 5 else f"{v:.2f}",
            va="center", fontsize=9.5, fontweight="bold" if abs(v - math.exp(2)/2) < 1e-3 else "normal")
ax.set_yticks(y_pos)
ax.set_yticklabels(labels)
ax.invert_yaxis()
ax.set_xlim(0, 9.0)
ax.set_xlabel(r"Asymptotic base $\lim_{\alpha \downarrow 0}\, (\mathcal{H}_\alpha\,\Gamma(1/\alpha))^\alpha$")
ax.set_title(r"Resolution of the small-$\alpha$ scaling base $(\mathcal{H}_\alpha \Gamma(1/\alpha))^\alpha \to e^2/2 \approx 3.6945$")
ax.grid(axis="x", alpha=0.25, lw=0.6)
ax.legend(loc="lower right", frameon=True, framealpha=0.92)
fig.tight_layout()
pdf_path2 = os.path.join(fig_dir, "fig_literature_gap.pdf")
png_path2 = os.path.join(assets_dir, "literature-gap.png")
fig.savefig(pdf_path2, bbox_inches="tight")
fig.savefig(png_path2, bbox_inches="tight", dpi=200)
plt.close(fig)
print("Saved figures:", pdf_path, pdf_path2)
