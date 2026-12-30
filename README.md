# Asymptotically flat static black holes with non-zero surface gravity do not solve the semiclassical Einstein equation

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and quantum fields act on it through the mean value of their stress tensor. Can a black hole be at rest in this theory? More exactly: is there a static, asymptotically flat solution with a regular future horizon of surface gravity κ > 0, for *some* state of the quantum fields?

The physical expectation is no, since the papers of Hawking, Fulling, Christensen and Fulling, and York in the 1970s and 1980s: a hole of temperature κ/2π radiates. This picture speaks about particular states. A proof has to exclude all states, also those in which the incoming radiation is correlated with the outgoing one.

## Results
- **Theorem 1.** Spherical symmetry, free massless scalar fields: if the semiclassical Einstein equation holds at large distances and the state is stationary and regular (of Hadamard type) at large distances and near one sphere of the future horizon, then κ = 0. For minimal coupling (ξ = 0) it is enough that the metric, rescaled to unit size around a far point, becomes flat. For ξ ≠ 0 a rate of decay is needed.
- **Corollary 2.** Around a static, spherically symmetric isolated body, for example a star, a massless scalar field in a stationary state is in the static vacuum, up to a part that does not depend on time.
- **Theorem 3.** On a fixed spherical background with ξ = 0 and κ > 0, every regular stationary state has, at large distances r, 4πr²ρ at least equal to Hawking's sum with G/(2−G) in place of the transmission probability G. This is more than one half of Hawking's luminosity. For the Schwarzschild metric it is 0.708 of it, and 0.762 if there is no net flux of energy (numerical values).
- **Theorem 4.** Spherical symmetry, ξ = 0: the state need not be stationary, if the metric is static and the equation holds outside the hole and a little behind the horizon.
- **Theorem 5.** ξ = 0, stationary state, a rate of decay: spherical symmetry is not needed. This uses a theorem of Rellich type by Kenichi Ito and Erik Skibsted (arXiv:1602.07488).
- **Theorem 6.** With spherical symmetry the statement also holds for the electromagnetic field, for massless Dirac fields, for scalar fields with ξ = 0 and a mass, and for the sum of such fields (with a rate of decay if a mass or several kinds of fields occur).

## How it works
(1) The absolute quantum energy inequality of Christopher Fewster and Calvin Smith, with a positive term kept that is usually dropped, shows that the modes that carry a thermal occupation are empty at large distances. (2) The field equation carries this to every point outside the hole. (3) At a horizon with κ > 0 the short-distance form of the state makes the same modes thermally occupied, in every state that is regular there (Haag, Narnhofer and Stein; Fredenhagen and Haag; Moretti and Pinamonti). So κ = 0.

## What is not shown
- The theorems are about exact solutions that are static out to infinity. They do not describe how a hole evaporates, and they do not prove that it does.
- The excluded energy is very small. For one solar mass the least density allowed by Theorem 3 contains the mass of the hole only within about 2·10⁸³ metres. The usual heat bath has a constant density and contains it within about 2·10³⁰ metres. Inside any region of astronomical size a hole in thermal surroundings can be an excellent approximate static solution.
- Holes in a box or in anti-de Sitter space are not excluded. Holes with κ = 0 are not excluded either.
- Rotating holes, slowly changing holes, interacting fields and gravitons are open.
- Metrics with short waves that do not die out in the derivatives at infinity are outside the hypotheses.

The search for earlier work was limited; Section 1.3 of the paper says what was looked at. HAL and Zenodo were not searched. We make no claim of priority.

## Program
The proofs are by hand and do not use a computer. `programs/density.py` (Python 3.12, numpy; about ten seconds) computes the transmission probabilities of the Schwarzschild metric with power series in floating-point arithmetic, the sums of Theorem 3, and the two distances above. Controls: conservation of the flux, the limits of low and high frequency, the least density against random correlated states, a wrong bound that must be violated, and Page's photon luminosity. The numbers are not certified.

    cd programs
    pip install numpy==2.5.4
    ./run_and_check.sh python3 density.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
