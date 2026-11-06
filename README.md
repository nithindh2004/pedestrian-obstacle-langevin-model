# A Data-Free Langevin Model for Pedestrian Navigation Around an Obstacle

A stochastic, physics-based model of a pedestrian crossing a platform diagonally while walking around a bench. It extends the two-timescale Langevin framework for pedestrian dynamics to a geometry that has no symmetry to exploit and no trajectory data to learn from.

**Course:** CHE643 — Mesoscale and Continuum Simulations in Chemical Engineering, IIT Kanpur (2025–26 Summer Semester)
**Instructor:** Prof. Indranil Saha Dalal
**Main reference:** C. A. S. Pouw, G. G. M. van der Vleuten, A. Corbetta and F. Toschi, *Data-driven physics-based modeling of pedestrian dynamics*, Phys. Rev. E **110**, 064102 (2024) — see [References & credits](#references--credits)

<p align="center">
  <img src="figures/figure_3_stochastic_ensemble.png" width="80%" alt="Simulated pedestrian trajectories around a bench for both route choices"/>
</p>

## Overview

Pedestrian motion is often described on two timescales:
- a slow **tactical plan**, the smooth path a person intends to follow;
- fast **operational fluctuations** around that plan, such as sway and small corrections.

Pouw et al. (2024) model this with a Langevin equation whose potential is **learned from millions of recorded trajectories**. That approach works in any geometry, but only where a large dataset exists.

This project asks what can be done **without data**, for one specific scenario: a single pedestrian walks diagonally across a 20 m × 10 m platform from (1, 1) m to (18, 9) m, and a 2.4 m × 0.8 m bench sits exactly on the straight line between them.

The model:
1. **Builds the tactical path analytically** with an artificial-potential-field (APF) planning rule (attraction to the destination plus exponential repulsion from the bench), instead of inferring it from data.
2. **Resolves a route-choice degeneracy.** The bench sits on the direct line, so the planning rule admits two symmetric branches. An explicit side-selecting bias term creates a "pass on the left" and a "pass on the right" route, analogous to the bidirectional double-well of the corridor model.
3. **Reuses the corridor potential in a moving frame.** The harmonic potentials of Corbetta et al. (2017) are applied in a local tangent/normal frame that travels along the curved plan.
4. **Simulates the fast dynamics** with the Euler–Maruyama scheme, using noise and stiffness parameters taken from the literature.

## Model

**Fast dynamics** (unit mass), conditioned on the slow plan $x_s(t)$, $u_s(t)$:

$$
dx = u\,dt, \qquad du = -\left[\partial_x + \partial_u\right] U(x,u \mid x_s,u_s)\,dt + \sigma\,dW
$$

**Tactical plan:** $\dot x_s = v_0\,\hat n(x_s)$ with $\hat n \propto F_\text{att} + F_\text{rep} + F_\text{bias}$, where

$$
F_\text{att} = \frac{x_D - x_s}{|x_D - x_s|},\qquad
F_\text{rep} = k_\text{rep}\,e^{-d/\lambda}\,\hat r,\qquad
F_\text{bias} = s\,b\,e^{-d_c/\lambda_b}\,\hat p,\quad s=\pm 1 .
$$

Here $d$ is the distance to the bench, $\hat r$ the outward unit vector from it, $d_c$ the distance to the bench centre, and $\hat p$ the direction perpendicular to $F_\text{att}$.

**Potential in the moving frame:** with tangent $\hat T = u_s/|u_s|$, normal $\hat N$ and transverse offset $\eta = (x - x_s)\cdot\hat N$,

$$
U = \beta\,\eta^2 + \alpha\,(u_\parallel - |u_s|)^2 + \nu\,u_\perp^2 .
$$

| Symbol | Value | Meaning | Source |
|---|---|---|---|
| $v_0$ | 1.3 m/s | preferred walking speed | Buchmueller & Weidmann; Feliciani et al. |
| $\sigma$ | 0.9 m s⁻³ᐟ² | noise intensity | Corbetta et al. (2017) |
| $\beta$ | 1.9 | transverse position stiffness | Corbetta et al. (2017) |
| $\alpha$, $\nu$ | 2.0, 1.0 | velocity stiffnesses | order-of-magnitude estimates |
| $k_\text{rep}$, $\lambda$ | 3.0, 1.0 m | bench repulsion strength / range | geometric calibration |
| $b$, $\lambda_b$ | 1.5, 2.5 m | route-bias strength / range | geometric calibration |
| $\Delta t$ | 0.02 s | time step | numerical stability |

## Results

| Planning geometry and forces | The two tactical routes |
|---|---|
| ![geometry](figures/figure_1_geometry_and_forces.png) | ![routes](figures/figure_2_tactical_trajectories.png) |

- **Two well-separated routes.** The bias term produces one route passing above the bench and one below, with near-equal lengths (20.5 m and 20.4 m, about 8–9 % longer than the 18.8 m direct line). With the bias switched off, both runs follow the same branch, which confirms the degeneracy the bias resolves.
- **Realistic sway that matches theory.** Over 2,000 simulated walks per route, the transverse deviation from the plan has a standard deviation of **0.24 m**. This matches the analytic stationary value $\sigma/\sqrt{8\nu\beta} = 0.23$ m, which checks that the moving-frame integration is correct.
- **No collisions.** None of the 4,000 simulated walks touches the bench; the closest approach is 0.66 m.

These checks (`src/validate_model.m`, or `python/pedestrian_model.py --validate`) confirm that the model is internally consistent and physically plausible. They are **not** a quantitative validation against measured pedestrians, because no trajectory dataset exists for this geometry. The KL-divergence comparison used by Pouw et al. would need such data.

## Limitations

- **Parameters are not fitted to data.** $\sigma$ and $\beta$ come from a straight-corridor study, and $\alpha$, $\nu$, $k_\text{rep}$, $\lambda$, $b$, $\lambda_b$ are estimates, so the fluctuation statistics are illustrative rather than predictive.
- **The planned detour is generous.** The routes pass 1.6–2.1 m from the bench and deviate up to 3.4 m from the direct line, even though the bench extends only 0.87 m on either side of that line. Recalibrating the repulsion and bias parameters against even a small set of recorded walks would tighten this.
- **Variability comes only from the noise term and the route label.** Speed, clearance and route preference do not vary across pedestrians.
- **Obstacle avoidance is enforced only indirectly**, through the plan, and the model covers a single, non-interacting pedestrian.

## Repository layout

```
CHE643-Pedestrian-Navigation-Langevin/
├── report.pdf                          full project report (theory, implementation, results, discussion)
├── src/
│   ├── pedestrian_bench_avoidance.m    main simulation: tactical routes + stochastic ensemble (Figure 3)
│   ├── pedestrian_bench_figures.m      geometry / force schematic and tactical routes (Figures 1–2)
│   └── validate_model.m                quantitative checks quoted above (2,000 runs per route)
├── python/
│   ├── pedestrian_model.py             NumPy port of the full model: Figures 1–3 + validation
│   └── requirements.txt
└── figures/
    ├── figure_1_geometry_and_forces.png
    ├── figure_2_tactical_trajectories.png
    └── figure_3_stochastic_ensemble.png
```

## How to run

### Python (no MATLAB needed)

```bash
cd python
pip install -r requirements.txt
python pedestrian_model.py              # Figures 1-3 (saved to python/figures_python/) + validation
python pedestrian_model.py --figures    # figures only
python pedestrian_model.py --validate   # validation statistics only
python pedestrian_model.py --seed 7     # a different set of random realisations
```

The Python version is a line-for-line port of the MATLAB code: the same equations, parameters, Euler / Euler–Maruyama schemes and plotting conventions. Its planned routes match the MATLAB output to within $5\times10^{-14}$ m, and its fluctuation statistics agree within sampling error (std η 0.24 m in both). It is seeded by default, so results are reproducible.

### MATLAB

In MATLAB, from the `src/` folder:

```matlab
pedestrian_bench_figures      % Figures 1 and 2
pedestrian_bench_avoidance    % Figure 3 (stochastic, unseeded: every run gives new realisations)
validate_model                % prints route geometry, sway statistics and obstacle clearance
```

No toolboxes are needed. `pedestrian_bench_figures` and `validate_model` also run in GNU Octave. `pedestrian_bench_avoidance` uses semi-transparent (RGBA) line colours, which MATLAB supports and Octave does not; in Octave, drop the fourth colour component.

## References & credits

This project builds directly on the two-timescale Langevin framework for pedestrian dynamics developed at Eindhoven University of Technology. All credit for that framework, the data-driven potential inference and the original corridor model belongs to the authors below. The reference papers are not redistributed here; please consult the publishers' versions.

1. **C. A. S. Pouw, G. G. M. van der Vleuten, A. Corbetta, and F. Toschi**, Data-driven physics-based modeling of pedestrian dynamics, *Phys. Rev. E* **110**, 064102 (2024). [doi:10.1103/PhysRevE.110.064102](https://doi.org/10.1103/PhysRevE.110.064102) — *main reference*. Their open-source Python implementation: [doi:10.5281/zenodo.13362271](https://doi.org/10.5281/zenodo.13362271); dataset: [doi:10.5281/zenodo.13784588](https://doi.org/10.5281/zenodo.13784588).
2. **A. Corbetta, C. M. Lee, R. Benzi, A. Muntean, and F. Toschi**, Fluctuations around mean walking behaviors in diluted pedestrian flows, *Phys. Rev. E* **95**, 032316 (2017). [doi:10.1103/PhysRevE.95.032316](https://doi.org/10.1103/PhysRevE.95.032316) — source of the corridor potentials and of $\sigma$, $\beta$.
3. **D. Helbing and P. Molnár**, Social force model for pedestrian dynamics, *Phys. Rev. E* **51**, 4282 (1995). [doi:10.1103/PhysRevE.51.4282](https://doi.org/10.1103/PhysRevE.51.4282) — inspiration for the artificial-potential-field planning rule.

The remaining references (walking-speed data and the Euler–Maruyama scheme) are listed in `report.pdf`.

```bibtex
@article{pouw2024pedestrian,
  title   = {Data-driven physics-based modeling of pedestrian dynamics},
  author  = {Pouw, Caspar A. S. and van der Vleuten, Geert G. M. and Corbetta, Alessandro and Toschi, Federico},
  journal = {Physical Review E},
  volume  = {110},
  pages   = {064102},
  year    = {2024},
  doi     = {10.1103/PhysRevE.110.064102}
}
```

## Acknowledgement

This work was carried out as the course project for CHE643 (Mesoscale and Continuum Simulations in Chemical Engineering) at IIT Kanpur under the guidance of Prof. Indranil Saha Dalal.

## Author

**Nithin D H** — B.Tech, IIT Kanpur
