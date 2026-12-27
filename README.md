# Exact Small-$\alpha$ Asymptotics and Freezing Transitions for Pickands and Piterbarg Constants

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/pickands-small-alpha-asymptotics.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The Pickands constants $\mathcal{H}_\alpha$ and Piterbarg constants $\mathcal{P}_\alpha^{b,\mathbb{R}}$, $\mathcal{P}_\alpha^b$ ($0 < \alpha \le 2$) govern the exact leading tail coefficients of high-level excursions for stationary and non-stationary Gaussian processes with local correlation $1 - |t|^\alpha + o(|t|^\alpha)$, as well as overflow tails in Gaussian fluid queues. The [manuscript](paper/pickands-small-alpha-asymptotics.pdf) determines their exact logarithmic asymptotics in the rough limit $\alpha \downarrow 0$ — closing the nearly sevenfold scaling gap in the literature between Harper (2017) and Borovkov–Mishura–Novikov–Zhitlukhin (2018) — and uncovers two dual $C^2$ freezing transitions together with the exact discrete-monitoring crossover scale $\delta_\alpha \asymp \alpha^{-1/\alpha}$.

## Main results

| Quantity | Exact small-$\alpha$ limit ($\alpha \downarrow 0$) | Reference |
| :--- | :--- | :--- |
| Finite-horizon $\mathcal{H}_\alpha(T_\alpha(a))$, $T_\alpha(a) = (a/\alpha)^{1/\alpha}$ | $\alpha \log \mathcal{H}_\alpha(T_\alpha(a)) \to f(a) = \begin{cases} 2\sqrt{2a} - a/2 & (a \le 2) \\ 3 + \log(a/2) & (a \ge 2) \end{cases}$ | Theorem 1.1(i) |
| Continuous $\mathcal{H}_\alpha$ and fixed-mesh discrete $\mathcal{H}_\alpha^\delta$ | $\alpha \log \mathcal{H}_\alpha - \log \alpha \to 3 - \log 2$, i.e. $(\mathcal{H}_\alpha \Gamma(1/\alpha))^\alpha \to e^2/2 \approx 3.6945$ | Theorem 1.1(ii) |
| Discrete crossover $\delta_\alpha(\lambda) = (\lambda/\alpha)^{1/\alpha}$, $\lambda > 4/e$ | $\delta_\alpha(\lambda)\,\mathcal{H}_\alpha^{\delta_\alpha(\lambda)} \to 1$, i.e. $\alpha \log \mathcal{H}_\alpha^{\delta_\alpha(\lambda)} - \log\alpha \to -\log\lambda$ | Proposition 1.4 |
| Piterbarg constants $\mathcal{P}_\alpha^{b,\mathbb{R}}$, $\mathcal{P}_\alpha^b$ ($b > 0$) | $\alpha \log \mathcal{P}_\alpha^{b,\mathbb{R}},\, \alpha \log \mathcal{P}_\alpha^b \to \Phi(b) = \begin{cases} 2 - \log(2b) & (b \le 1/2) \\ 4/(1+2b) & (b \ge 1/2) \end{cases}$ | Theorem 1.2 |
| Unit-interval fBm maximum $\mathfrak{m}_\alpha = \mathrm{E}[\sup_{[0,1]} B_\alpha]$ | $\sqrt{\alpha}\,\mathfrak{m}_\alpha \to 2$ | Theorem 1.3(i) |
| Drifted fBm maximum $\mathrm{E}[\sup(\sqrt{2}\,B_\alpha(t) - c|t|^\alpha)]$ | $\alpha\,\mathrm{E}[\sup(\sqrt{2}\,B_\alpha(t) - c|t|^\alpha)] \to 2/c$ | Theorem 1.3(ii) |

![Freezing transitions for finite-horizon Pickands and Piterbarg profiles](assets/freezing-profiles.png)

![Resolution of the small-alpha scaling base e^2/2](assets/literature-gap.png)

## Reproduce the figures and numerical checks

```sh
cd verification
python -m pip install -r requirements.txt
python verify_and_plot.py
```

The proofs do not depend on any numerical computation.

## Build the manuscript

```sh
cd paper
latexmk -pdf pickands-small-alpha-asymptotics.tex
```

## Companion repositories

- [pickands-logarithmic-asymptotics](https://github.com/AdrienPortier/pickands-logarithmic-asymptotics): exact logarithmic asymptotics as $\alpha \uparrow 2$.
- [pickands-explicit-bounds](https://github.com/AdrienPortier/pickands-explicit-bounds): certified non-asymptotic two-sided bounds on $\mathcal{H}_\alpha$ and computer-assisted disproof of $\mathcal{H}_\alpha = 1/\Gamma(1/\alpha)$ on $[1.76, 2)$.
- [pickands-nonexistence](https://github.com/AdrienPortier/pickands-nonexistence): structural nonexistence of closed-form formulas for Pickands and Piterbarg constants.

## Citation

```bibtex
@misc{portier2026pickandssmall,
  title  = {Exact Small-$\alpha$ Asymptotics and Freezing Transitions for {P}ickands and {P}iterbarg Constants},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint}
}
```
