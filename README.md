# Monte Carlo Neutron Transport Simulation

**Author:** Clive Marvelous  
**Institution:** University of Manchester — PHYS20762: Computational Physics  
**Supervisor:** Dr. Mohammad Saeed Bahramy  
**Created:** April 2023 | **Updated:** May 2026

---

## Motivation

Designing effective radiation shielding requires quantitative understanding of how neutrons interact with matter. The interaction processes — absorption and elastic scattering — are inherently stochastic: individual neutron trajectories cannot be predicted, only the probability of each outcome at each collision. This makes the **Monte Carlo method** the natural tool: by simulating a large number of neutrons and collecting aggregate statistics, macroscopic observables such as transmission and attenuation length emerge from the underlying microscopic physics.

This project applies Monte Carlo simulation to thermal neutron transport through homogeneous shielding slabs, comparing three materials — **water**, **lead**, and **graphite** — and extending to a two-material geometry using the Woodcock delta-tracking algorithm.

---

## Summary

### What Was Done

| Objective | Description |
|-----------|-------------|
| 1 | Validated `numpy.random.uniform` against the theoretical uniform PDF |
| 2 | Demonstrated the spectral (hyperplane) defect of a linear congruential generator via 3D scatter plots |
| 3 | Derived the exponential step-length distribution by inverse CDF and verified the water attenuation length (~45 cm, absorption only) |
| 4 | Generated isotropic unit vectors uniformly distributed over the unit sphere using the arccos transform |
| 5 | Combined exponential lengths with isotropic directions to produce physically correct 3D neutron step vectors |
| 6 | Computed macroscopic cross-sections and mean free paths for water, lead, and graphite |
| 7 | Animated individual neutron random walks through a graphite slab |
| 8 | Measured absorption, reflection, and transmission rates for all three materials at L = 10 cm |
| 9 | Mapped transmission, reflection, and absorption rates across a range of slab thicknesses for each material |
| 10 | Extracted attenuation lengths from log-linear fits to transmission vs thickness data |
| 10b | Simulated a two-material geometry (lead + water) using the Woodcock delta-tracking method |

### Key Results

| Material | Mean Free Path λ (cm) | Attenuation Length λ_att (cm) | Character |
|----------|-----------------------|-------------------------------|-----------|
| Water    | 0.289                 | ~2                            | Excellent shield — hydrogen mass closely matched to neutron, maximising energy transfer per collision |
| Lead     | 2.664                 | ~11                           | Moderate shield — dense but heavy nuclei transfer little energy per collision |
| Graphite | 2.517                 | ~30                           | Poor shield, effective moderator — negligible absorption allows neutrons to scatter many times |

---

## Physics Background

### Interaction Processes

Thermal neutrons (kinetic energy ~0.025 eV) interact with nuclei through two mechanisms:

- **Absorption:** The neutron is captured by the nucleus. Governed by the absorption cross-section σ_a.
- **Elastic scattering:** The neutron deflects in a new isotropic direction. Governed by the scattering cross-section σ_s.

### Macroscopic Cross-Sections and Mean Free Path

The microscopic cross-sections σ (measured in barns, 1 barn = 10⁻²⁴ cm²) scale to macroscopic quantities via the number density n = ρN_A/M:

$$\Sigma_a = n\sigma_a, \quad \Sigma_s = n\sigma_s \quad [\text{cm}^{-1}]$$

The **mean free path** — average distance between successive collisions — is:

$$\lambda = \frac{1}{\Sigma_a + \Sigma_s}$$

The probability that a collision is an absorption event is:

$$P_a = \frac{\Sigma_a}{\Sigma_a + \Sigma_s}$$

### Material Properties

| Material | σ_a (barn) | σ_s (barn) | ρ (g cm⁻³) | M (g mol⁻¹) | λ (cm) | P_a |
|----------|-----------|-----------|------------|-------------|--------|-----|
| Water    | 0.6652    | 103.0     | 1.00       | 18.015      | 0.289  | 0.006 |
| Lead     | 0.158     | 11.221    | 11.35      | 207.2       | 2.664  | 0.014 |
| Graphite | 0.0045    | 4.74      | 1.67       | 12.011      | 2.517  | 0.001 |

### Step-Length Sampling (Inverse CDF)

The distance to the next collision is exponentially distributed with mean λ. Given a uniform random number u ~ U[0,1):

$$s = -\lambda \ln(u)$$

### Isotropic Scattering

After each scattering event, the new direction is uniformly distributed over the unit sphere. Naively sampling θ ~ U[0, π] would over-populate the poles. The correct transform is:

$$\theta = \arccos(1 - 2u), \quad \phi \sim U[0, 2\pi)$$

which gives the Cartesian direction components (sin θ cos φ, sin θ sin φ, cos θ).

### Neutron Random Walk

Each simulated neutron:
1. Enters the slab at x = 0, with its first step directed into the slab (|Δx| from exponential distribution).
2. Takes successive isotropic steps of exponentially distributed length.
3. At each new position, is classified as:
   - **Reflected** if x < 0
   - **Transmitted** if x > L
   - **Absorbed** with probability P_a
   - **Scattered** otherwise (walk continues)

### Attenuation Length

Averaging over many neutrons, the transmission rate decays exponentially with slab thickness:

$$T(L) \propto e^{-L/\lambda_{\text{att}}}$$

The **attenuation length** λ_att is extracted from the gradient m of a weighted log-linear fit: λ_att = −1/m. It is a bulk shielding property distinct from the mean free path, which governs individual step lengths.

### Woodcock Delta-Tracking

Tracking neutrons through multi-material geometries normally requires explicit detection of every boundary crossing. The **Woodcock method** eliminates this by sampling all steps from a single global distribution based on the maximum cross-section Σ_max across all materials:

$$\lambda_{\max} = \frac{1}{\Sigma_{\max}}$$

At each new position, the current material's cross-section Σ_cur is looked up. A random draw determines whether the event is **real** (probability Σ_cur/Σ_max) or **fictitious** (probability 1 − Σ_cur/Σ_max). Fictitious collisions have no physical effect — they are a mathematical device that preserves the correct interaction rate on average. The method is exact and requires no boundary tracking code.

In the lead–water geometry, water has the higher cross-section (Σ_water ≫ Σ_lead), so neutrons in the lead region experience mostly fictitious collisions (~89%), correctly reflecting lead's lower interaction rate.

---

## Project Walkthrough

### Objective 1 — Uniform RNG Validation

`numpy.random.uniform` was verified against the theoretical PDF p(x) = 1 on [0,1) by histogram comparison across 10,000 samples. The sample mean (0.500) and standard deviation (1/√12 ≈ 0.289) matched theoretical values.

### Objective 2 — Spectral Defect of Linear Congruential Generators

The IBM SSP LCG (parameters a = 2¹⁶ + 3, m = 2³¹) was compared against `numpy.random.uniform` via 3D scatter plots of consecutive triples. The LCG points collapsed onto a small number of parallel hyperplanes — a direct consequence of the linear algebraic recurrence structure. This renders it unsuitable for Monte Carlo work.

### Objective 3 — Exponential Sampling and Water Attenuation

Step lengths were sampled using the inverse CDF method with λ computed from water's absorption cross-section only (no scattering). The attenuation length was recovered from a log-linear fit to mean bin frequencies over 12 independent trials, yielding **~45 cm**, consistent with the theoretical value.

### Objective 4 — Isotropic Directions

The arccos transform was applied to generate directions uniformly distributed over the unit sphere. The resulting 3D scatter plot shows no polar concentration, confirming the distribution is geometrically correct.

### Objective 5 — Isotropic Exponential Steps

Step lengths (exponential) were multiplied by unit vectors (isotropic) to produce full 3D displacement vectors. The resulting cloud is spherically symmetric with exponentially decaying density from the origin.

### Objective 6 — Cross-Sections and Mean Free Paths

Macroscopic cross-sections and mean free paths were computed for all three materials using Σ = nσ × 10⁻²⁴ cm². Water's short mean free path (0.289 cm) relative to lead and graphite (~2.5–2.7 cm) reflects its large scattering cross-section per unit volume.

### Objective 7 — Random Walk Animation

Five individual neutron trajectories through a graphite slab were simulated and animated as 3D paths, showing isotropically distributed step directions and exponential step-length magnitudes. Most neutrons are reflected before traversing the full slab thickness.

### Objective 8 — Interaction Rates at L = 10 cm

10,000 neutrons were simulated per material at L = 10 cm. Water dominates in both reflection (~85%) and absorption, with near-zero transmission, driven by its sub-centimetre mean free path. Graphite's negligible P_a means most interactions are scattering events, allowing a significant fraction to transmit.

### Objective 9 — Rate vs Thickness

Rates were computed over a range of slab thicknesses for each material. Water saturates (transmission → 0) within ~15 cm. Lead and graphite require much greater thickness, consistent with their longer mean free paths and lower absorption probabilities.

### Objective 10 — Attenuation Lengths

Weighted log-linear fits to transmission rate vs L yielded:

| Material | λ_att (cm) |
|----------|------------|
| Water    | ~2         |
| Lead     | ~11        |
| Graphite | ~30        |

Water's short attenuation length is primarily a consequence of hydrogen's large scattering cross-section and near-equal mass to the neutron. Lead's dense but heavy nuclei slow neutrons inefficiently. Graphite's very low absorption makes it an ideal neutron moderator but a poor shield.

### Objective 10b — Woodcock Simulation (Lead + Water)

A combined 10 cm lead slab followed by 10 cm water slab was simulated using delta-tracking. No boundary detection code was needed; the material was identified by position at each step. The water-dominated cross-section sets λ_max, causing ~89% fictitious collisions in the lead region — physically correct behaviour reproduced without any special boundary logic.

---

## Code Organisation

The simulation is implemented in `monte_carlo_technique.ipynb`. Key design decisions:

- **Vectorised neutron transport (`neutron_number_vectorised`):** All N neutrons are advanced simultaneously in each iteration using NumPy array operations. Boundary exits and absorption decisions are computed in a single pass over the live population, with terminated neutrons removed before the next step. This avoids Python-level per-neutron loops and reduces runtime from hours to seconds.

- **Sampling functions:** `exponential()`, `exponential_isotropic()`, and `exponential_isotropic_x()` are fully vectorised — they accept an array size argument and generate all samples in one NumPy call.

- **Woodcock loop:** Implemented as a single Python loop over neutrons with material lookup by position. Vectorisation was not applied here as the variable-length walk per neutron makes batch advancing more complex; correctness was prioritised.

---

## Requirements

```
numpy
matplotlib
ipympl          # for interactive 3D scatter plots (%matplotlib widget)
```
