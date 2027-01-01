# Exact Small-$`\alpha`$ Asymptotics and Freezing Transitions for Pickands and Piterbarg Constants

**Adrien Portier** · Master's student in Actuarial Science, UCLouvain, Belgium

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/pickands-small-alpha-asymptotics.pdf)
[![Hexagon](https://img.shields.io/badge/Hexagon-2612.09840v1-0d7a72.svg)](https://hexagonmath.org/2612.09840v1)
[![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25869571.svg)](https://doi.org/10.5281/zenodo.25869571)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--5975--0419-A6CE39.svg)](https://orcid.org/0009-0008-5975-0419)
[![Code license: Apache-2.0](https://img.shields.io/badge/Code-Apache--2.0-blue.svg)](LICENSE)
[![Paper license: CC BY 4.0](https://img.shields.io/badge/Paper_license-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

The Pickands constants $`\mathcal{H}_\alpha`$ and Piterbarg constants $`\mathcal{P}_\alpha^{b,\mathbb{R}}`$, $`\mathcal{P}_\alpha^b`$ ($`0 \lt \alpha \le 2`$) govern the exact leading tail coefficients of high-level excursions for stationary and non-stationary Gaussian processes with local correlation $`1 - |t|^\alpha + o(|t|^\alpha)`$, as well as overflow tails in Gaussian fluid queues. The [manuscript](paper/pickands-small-alpha-asymptotics.pdf) determines their exact logarithmic asymptotics as $`\alpha \downarrow 0`$. In particular, $`(\mathcal{H}_\alpha\Gamma(1/\alpha))^\alpha`$ tends to $`e^2/2`$; the previous bounds on this limit were $`1.15279`$ (Harper, 2017) and $`7.81`$ (Borovkov, Mishura, Novikov, and Zhitlukhin, 2018). The limits for the finite-horizon Pickands constants and for the Piterbarg constants each have a $`C^2`$ transition, and the discrete constants change regime at the mesh $`\delta = (\lambda/\alpha)^{1/\alpha}`$ with $`\lambda = 2/e`$.

## Results

| Quantity | Exact small-$`\alpha`$ limit ($`\alpha \downarrow 0`$) | Result |
| :--- | :--- | :--- |
| $`\mathcal{H}_\alpha(T_\alpha(a))`$ <sup>a</sup> | $`\alpha \log \mathcal{H}_\alpha(T_\alpha(a)) \to f(a) = 2\sqrt{2a} - a/2`$ if $`a \le 2`$, and $`3 + \log(a/2)`$ if $`a \ge 2`$ | Theorem&nbsp;1.1(i) |
| $`\mathcal{H}_\alpha`$, and $`\mathcal{H}_\alpha^\delta`$ with $`\delta`$ fixed | $`\alpha \log \mathcal{H}_\alpha - \log \alpha \to 3 - \log 2`$, i.e. $`(\mathcal{H}_\alpha \Gamma(1/\alpha))^\alpha \to e^2/2 \approx 3.6945`$ | Theorem&nbsp;1.1(ii) |
| $`\mathcal{H}_\alpha^\delta`$ with $`\alpha\delta^\alpha \to \lambda \ge 0`$ | $`\alpha \log \mathcal{H}_\alpha^\delta - \log\alpha \to h(\lambda) = 3 - \log 2 - \sqrt{2e\lambda}`$ if $`\lambda \le 2/e`$, and $`-\log\lambda`$ if $`\lambda \ge 2/e`$ | Theorem&nbsp;1.4 |
| $`\mathcal{P}_\alpha^{b,\mathbb{R}}`$ and $`\mathcal{P}_\alpha^b`$, $`b \gt 0`$ | $`\alpha \log \mathcal{P}_\alpha^{b,\mathbb{R}}`$ and $`\alpha \log \mathcal{P}_\alpha^b`$ tend to $`f^*(b) = 2 - \log(2b)`$ if $`b \le 1/2`$, and $`4/(1+2b)`$ if $`b \ge 1/2`$ | Theorem&nbsp;1.2 |
| $`\mathfrak{m}_\alpha`$ <sup>b</sup> | $`\sqrt{\alpha}\,\mathfrak{m}_\alpha \to 2`$ | Theorem&nbsp;1.3(i) |
| $`M_\alpha(c)`$, $`c \gt 0`$ <sup>c</sup> | $`\alpha\,M_\alpha(c) \to 2/c`$ | Theorem&nbsp;1.3(ii) |

- <sup>a</sup> Finite-horizon constant at $`T_\alpha(a) = (a/\alpha)^{1/\alpha}`$.
- <sup>b</sup> Expected maximum of fractional Brownian motion on the unit interval, $`\mathfrak{m}_\alpha = \mathrm{E}[\sup_{[0,1]} B_\alpha]`$.
- <sup>c</sup> Expected maximum with drift, $`M_\alpha(c) = \mathrm{E}[\sup(\sqrt{2}\,B_\alpha(t) - c\lvert t\rvert^\alpha)]`$.

![Structure of the proofs](assets/proof-structure.png)

## Figures

![Limits for the finite-horizon Pickands constants and the Piterbarg constants](assets/freezing-profiles.png)

> Figure 1 of the manuscript. (a) The limit $`f(a)`$ of $`\alpha\log\mathcal{H}_\alpha(T_\alpha(a))`$ (Theorem 1.1). (b) The limit $`f^*(b)`$ of $`\alpha\log\mathcal{P}_\alpha^{b,\mathbb{R}}`$, the Legendre transform of $`f`$ (Theorem 1.2). Solid and dash-dotted lines: the two expressions on either side of the transition (dot). Dashed lines: continuation of one expression beyond its range.

![The normalized constant and the limit for discrete constants](assets/base-and-sampling.png)

> Figure 2 of the manuscript. (a) The quantity $`(\mathcal{H}_\alpha\Gamma(1/\alpha))^\alpha`$ on $`(0,2]`$: limit $`e^2/2`$ as $`\alpha\downarrow0`$ (Theorem 1.1), previous bounds on this limit (vertical bar), proved bounds (shaded), simulated values of Dieker and Yakir (dots), and exact values at $`\alpha=1,2`$ (diamonds). The former conjecture is the horizontal line at height $`1`$. (b) The limit $`h(\lambda)`$ of Theorem 1.4 (solid and dash-dotted), with the upper bounds $`3-\log2`$ and $`-\log\lambda`$ (dashed).

## Reproduce the results

```sh
cd verification
python -m pip install -r requirements.txt
python verify_and_plot.py
```

The proofs do not depend on any numerical computation.

## Build the paper

```sh
cd paper
latexmk -pdf pickands-small-alpha-asymptotics.tex
```

## Related papers

- [pickands-logarithmic-asymptotics](https://github.com/AdrienPortier/pickands-logarithmic-asymptotics): exact logarithmic asymptotics as $`\alpha \uparrow 2`$ ([Hexagon](https://hexagonmath.org/2612.09830v1)).
- [pickands-explicit-bounds](https://github.com/AdrienPortier/pickands-explicit-bounds): certified non-asymptotic two-sided bounds on $`\mathcal{H}_\alpha`$ and computer-assisted disproof of $`\mathcal{H}_\alpha = 1/\Gamma(1/\alpha)`$ on $`[1.76, 2)`$ ([Hexagon](https://hexagonmath.org/2612.09837v1)).
- [pickands-nonexistence](https://github.com/AdrienPortier/pickands-nonexistence): nonexistence of closed-form formulas ([Hexagon](https://hexagonmath.org/2612.09844v1)).

## Use of AI

This paper was written with extensive help from Claude Opus (Anthropic), an AI tool. It assisted with the proofs, the programs and the text. The author directed the work and is responsible for its content. The author has checked and understood all parts of the paper. The paper has not been peer reviewed, and corrections are welcome as issues in this repository.

## Citation

```bibtex
@misc{portier2026pickandssmall,
  title  = {Exact Small-$\alpha$ Asymptotics and Freezing Transitions for {P}ickands and {P}iterbarg Constants},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint, Hexagon 2612.09840v1},
  doi    = {10.5281/zenodo.25869571},
  url    = {https://hexagonmath.org/2612.09840v1}
}
```

## License

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the code under the [Apache License 2.0](LICENSE).
