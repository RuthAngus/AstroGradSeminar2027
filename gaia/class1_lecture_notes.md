# Gaia DR4 Class 1: Astrometry and orbit fitting

*Lecture notes for week 2 (Jan 26, 2027), about 45 minutes.* The companion tutorial is the [Class 1 notebook](class1_astrometric_orbits.ipynb) ([open in Colab](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/gaia/class1_astrometric_orbits.ipynb)).

The notes start with the physics of an orbit and how astrometry sees it, then strip the data back step by step to what Gaia really measures. By the end, students can describe a Keplerian orbit on the sky, fit one to a star's positions, explain why Gaia's one-dimensional data make that harder, and run a planet search on real DR4 data to get a planet's true mass.

Each section sets up one part of the companion Class 1 Colab notebook, where students code the formulas themselves:

| Notes | Tutorial | Data |
| --- | --- | --- |
| Sections 2 and 3 | Part 1: code an orbit and project it on the sky | none |
| Section 4 | Part 2: fit an orbit to 2D positions | simulated (Δα\*, Δδ) |
| Section 5 | Part 3: what Gaia measures | simulated 1D along-scan |
| Section 6 | Parts 4 and 5: search with harv, then real DR4 data | simulated, then real |
| Appendices A and B | Appendices A and B: fast fitting; CCDs to transits | simulated, mock DR4 table |

## 1. Why astrometry?

Astrometry measures the star's motion on the sky, so it sees the planet's orbit face-on as well as edge-on. Each other technique leaves something unknown:

| Technique | Measures | Misses |
| --- | --- | --- |
| Radial velocity | Line-of-sight motion: P, e, K, so M\_p sin i | Inclination, so only a minimum mass |
| Transits | Radius, P, and i ≈ 90° | Mass; only about 0.5% of Jupiter analogs transit |
| Astrometry | Full 3D orbit: P, e, i, Ω, ω and a₀, so the true mass | Short periods and low masses, because the signal grows with a |

Three things follow, and they set up the whole module:

1. **True masses.** Astrometry breaks the sin i degeneracy. Combined with an RV orbit, it turns a minimum mass into a mass.
2. **Cold giants.** The signal grows with orbital distance, so astrometry is most sensitive to giants at 1 to 5 au. That is the population that shaped the inner solar system and the one Class 3 counts.
3. **The nearest stars.** The signal grows as 1/d, so the best targets are the nearby, bright stars that future Earth-finding missions will look at.

**The big question for this module:** how common are Jupiter analogs, and how are planetary systems arranged in 3D?

## 2. The size of the signal

A Jupiter at 10 pc moves its star by about 500 µas, and an Earth by 0.3 µas. The star and planet orbit their common barycentre. The star's orbit has semi-major axis a★ = a M\_p / (M★ + M\_p), and at distance d it subtends

```math
\alpha = \frac{a_\star}{d} \approx \frac{M_p}{M_\star}\,\frac{a}{d}, \qquad \alpha\,[\mathrm{arcsec}] = \frac{a_\star\,[\mathrm{au}]}{d\,[\mathrm{pc}]}
```

![The star's small orbit, seen from distance d, subtends an angle alpha](figures/class1_signal_geometry.png)

Both bodies circle the barycentre with the same period, the star on an orbit smaller by M\_p/(M★+M\_p). Gaia sees only the star, so the signal is the angle that small orbit subtends.

**Derivation.** Four steps, each worth doing on the board.

1. **The barycentre.** Put the origin at the centre of mass, so M★ **r**★ + M\_p **r**\_p = 0. With the relative separation **r** = **r**\_p − **r**★, this gives **r**★ = −M\_p **r** / (M★ + M\_p). The star traces an ellipse with the same shape, period and orientation as the relative orbit, pointing the opposite way and scaled down:

```math
a_\star = a\,\frac{M_p}{M_\star + M_p}
```

2. **Small angles.** At distance d, a length s subtends θ = s/d radians. The parsec is defined so that 1 au at 1 pc subtends 1 arcsec, so with a★ in au and d in pc, α in arcsec is simply a★/d. Equivalently α = a★ ϖ, with ϖ the parallax in arcsec. That is why α and ϖ come out in the same units, and why a₀/ϖ gives the star's orbit in au (Section 4).
3. **Kepler's third law.** a³ = G(M★ + M\_p) P² / 4π², which in au, years and solar masses is just a³ = (M★ + M\_p) P².
4. **Combine.** Substituting a from step 3 into step 1, then dividing by d:

```math
\alpha = \frac{M_p}{(M_\star + M_p)^{2/3}}\,\frac{P^{2/3}}{d} \approx 955\,\mu\mathrm{as}\,\left(\frac{M_p}{M_{\rm Jup}}\right)\left(\frac{M_\star}{M_\odot}\right)^{-2/3}\left(\frac{P}{1\,\mathrm{yr}}\right)^{2/3}\left(\frac{d}{1\,\mathrm{pc}}\right)^{-1}
```

Check: Jupiter (P = 11.86 yr) at 10 pc gives 955 × 5.20 / 10 ≈ 497 µas. Heavier planets, longer periods, lower-mass stars and closer stars are all easier.

**Compare with radial velocities.** The RV semi-amplitude is K ≈ 28.4 m/s × (M\_p sin i / M\_Jup)(M★/M⊙)^(−2/3)(P/1 yr)^(−1/3). Astrometry grows as P^(2/3) while RVs fall as P^(−1/3), so the two techniques favour opposite ends of the period range. That is why they combine so well (Section 4).

**A note on projection.** α is the angular size of the true orbit. On the sky we see that ellipse projected by the inclination i, so a face-on and an edge-on orbit with the same α look very different. Fitting the orientation angles (Section 3) recovers α (equal to a₀ for a dark companion) whatever the inclination.

| System | Distance | α |
| --- | --- | --- |
| Jupiter around the Sun | 10 pc | 496 µas |
| Saturn around the Sun | 10 pc | 273 µas |
| 3 M\_Jup, P = 3 yr (tutorial example) | 30 pc | 198 µas |
| Jupiter around the Sun | 50 pc | 99 µas |
| Proxima b (1.07 M⊕, 0.049 au, 0.12 M⊙) | 1.3 pc | about 1 µas |
| Earth around the Sun | 10 pc | 0.30 µas |

**Compare with Gaia.** A single field-of-view transit of a bright star (G ≈ 9 to 13) gives an along-scan position good to roughly 50 to 100 µas (approximate; students measure the real value for their star in the tutorial). With N ≈ 100 to 150 transits over 66 months, a rough detection threshold is α √N / σ ≳ 20, so Gaia DR4 reaches Jupiter-mass planets at a few au out to roughly 100 to 200 pc. Earths are two to three orders of magnitude out of reach; that is the job for later classes (EPRV, HWO).

**The period window.** Sensitivity rises with period only while Gaia covers the orbit. Gaia always fits a position and proper motion, and beyond the 5.5-year DR4 baseline most of the orbit looks like a straight line and is absorbed into the proper motion; what remains looks like an acceleration (Section 7). The surviving signal falls roughly as (T/P)², which students compute in tutorial Part 1.

## 3. The physics of an orbit

Section 2 gave the size of the star's orbit. To fit data we also need to know **where on that orbit the star is at each moment**, and **how the orbit is tilted on the sky**. Seven numbers do it: three for the shape and timing (P, e, t\_p), one for the size (a₀), and three angles for the orientation (i, ω, Ω). Students code up each step below in tutorial Part 1.

### Where is the star at time t?

Kepler's second law says the star sweeps out equal areas in equal times, so it moves fastest at periastron. That makes position a non-linear function of time, found in three steps.

1. **Mean anomaly.** An angle that grows uniformly with time, measured from the time of periastron t\_p:

```math
M = \frac{2\pi}{P}\,(t - t_p)
```

2. **Eccentric anomaly.** Kepler's equation links M to the eccentric anomaly E, an angle measured at the centre of the ellipse. It has no closed-form solution, but Newton's method converges in a few steps from E₀ = M:

```math
M = E - e\sin E, \qquad E_{k+1} = E_k - \frac{E_k - e\sin E_k - M}{1 - e\cos E_k}
```

3. **Position in the orbital plane.** In units of the semi-major axis, with the barycentre (a focus) at the origin and periastron along the X axis:

```math
X = \cos E - e, \qquad Y = \sqrt{1-e^2}\,\sin E
```

![Kepler's equation in pictures: the eccentric anomaly E locates the star on its ellipse](figures/class1_kepler_equation.png)

E is the angle at the centre to a point on the circle that wraps the ellipse. Squashing that point straight down onto the ellipse gives the star, with coordinates X and Y measured from the barycentre.

Check: at periastron E = 0, so X = 1 − e; at apastron E = π, so X = −(1 + e). For e = 0, E = M and the star moves uniformly round a circle.

### Tilting the orbit onto the sky

We see the orbit from an arbitrary direction. Three angles rotate the orbital plane onto the sky plane:

- **Inclination i**, the tilt of the orbit relative to the sky. i = 0° is face-on, 90° is edge-on, and i > 90° means the star moves clockwise on the sky.
- **Longitude of the ascending node Ω**, the position angle (from north through east) of the line where the orbit crosses the sky plane.
- **Argument of periastron ω**, the angle within the orbit from the ascending node to periastron.

Applying the three rotations gives four coefficients:

```math
\begin{aligned}
A &= \cos\omega\cos\Omega - \sin\omega\sin\Omega\cos i, & B &= \cos\omega\sin\Omega + \sin\omega\cos\Omega\cos i,\\
F &= -\sin\omega\cos\Omega - \cos\omega\sin\Omega\cos i, & G &= -\sin\omega\sin\Omega + \cos\omega\cos\Omega\cos i
\end{aligned}
```

and the star's offset on the sky for an orbit of angular size a₀ is

```math
\Delta\alpha^*_{\rm orb} = a_0\,(B X + G Y), \qquad \Delta\delta_{\rm orb} = a_0\,(A X + F Y)
```

Here Δα\* = Δα cos δ is the offset in right ascension measured as a true angle. A, B, F and G are just the entries of a rotation matrix (the X axis maps to (B, A) on the sky, the Y axis to (G, F)). Multiplied by a₀ they are called the **Thiele-Innes constants**; Appendix A shows why that repackaging makes fitting much faster.

**Two ambiguities, worth pointing out before students meet them in their posteriors.** Adding 180° to both ω and Ω gives exactly the same sky motion, so astrometry alone cannot tell which node is ascending (RVs can). And i and 180° − i give the same ellipse shape, but the star goes round it in opposite directions, so time-resolved positions do tell them apart. The tutorial has an interactive plot where students move sliders for i, ω, Ω and e and watch the sky ellipse change.

## 4. A star's path on the sky, and fitting it

Start with the simplest possible data: at each epoch, the star's offset in both coordinates, (Δα\*, Δδ), relative to a reference position. That is what an imager measuring the star against background stars gives you, and it is the clearest way to see an orbit. Gaia does not measure this (Section 5), but every idea here carries over. This section sets up tutorial Part 2.

### The single-star model

Even without a planet, a star moves. Relative to its position at the reference epoch t = 0 (J2017.5 for DR4):

```math
\begin{aligned}
\Delta\alpha^*(t) &= \Delta\alpha^*_0 + \mu_{\alpha^*}\,t + \varpi\,f_\alpha(t)\\
\Delta\delta(t) &= \Delta\delta_0 + \mu_\delta\,t + \varpi\,f_\delta(t)
\end{aligned}
```

The first two terms are a straight line: the position at t = 0 and the **proper motion**. The third is **parallax**: as the observer circles the Sun, the star traces an ellipse of semi-major axis ϖ. The **parallax factors** say how much of that ellipse appears in each coordinate at time t. With the observer's barycentric position (x, y, z) in au (equatorial coordinates) and the star at (α, δ):

```math
f_\alpha = x\sin\alpha - y\cos\alpha, \qquad f_\delta = x\cos\alpha\sin\delta + y\sin\alpha\sin\delta - z\cos\delta
```

A star near the ecliptic pole traces a near-circle; one on the ecliptic oscillates back and forth along a line. Add the orbit from Section 3 and the full model has 12 parameters: 5 for the star (Δα\*₀, Δδ₀, μ\_α\*, μ\_δ, ϖ) and 7 for the orbit (P, e, t\_p, a₀, i, ω, Ω).

Over 5.5 years the star's path on the sky is a long helix: a straight line with yearly parallax loops. For the tutorial's 3 M\_Jup planet at 30 pc, the proper motion carries the star about 280 mas and the parallax loops are 33 mas, while the orbit is 0.2 mas. **The planet is invisible until you subtract the single-star model.**

### Fitting by least squares, the intuitive way

Fit by minimising

```math
\chi^2 = \sum_k \left(\frac{\Delta\alpha^*_{{\rm obs},k} - \Delta\alpha^*_{{\rm mod},k}}{\sigma_k}\right)^2 + \left(\frac{\Delta\delta_{{\rm obs},k} - \Delta\delta_{{\rm mod},k}}{\sigma_k}\right)^2
```

The recipe is the one you would follow by eye, and the tutorial follows it step by step:

1. **Fit a single star.** Five parameters, an easy fit. A reduced χ² well above 1 (or Gaia's RUWE well above about 1.4) says something more is going on.
2. **Look at the residuals.** Plotted against time they wobble; plotted on the sky they trace the orbit's ellipse. Part of the orbit has already been absorbed into the position and proper motion, which is why the residual ellipse is not quite centred.
3. **Guess the period and size.** Read them off the residuals, or use a Lomb-Scargle periodogram of the residuals in each coordinate.
4. **Fit all 12 parameters**, starting from those guesses. The orbital parameters make χ² bumpy, with many local minima, so start from many random values of the angles and t\_p and keep the best fit.

This is deliberately the brute-force approach: every parameter is fitted as a physical quantity, with a general-purpose optimiser. It is slow and fragile, but nothing is hidden. Appendix A shows the faster route.

### Error bars: sampling the posterior

A best fit is not a measurement until it has uncertainties. With ln ℒ = −χ²/2, sample the posterior with MCMC (the tutorial uses emcee in all 12 dimensions). The priors are flat, except for the inclination: if orbits are oriented at random, cos i is uniform, so p(i) ∝ sin i. That prior matters: it pushes against face-on orbits, which is exactly where the inclination (and so the mass) is least constrained.

### From orbit to true mass

The fit gives a₀ and the parallax, both in angle. Their ratio is the star's orbit in au, and Kepler's third law closes the loop. For a dark companion (β = 0):

```math
a_\star\,[\mathrm{au}] = \frac{a_0}{\varpi}, \qquad a_\star = a_{\rm rel}\,\frac{M_p}{M_\star + M_p}, \qquad a_{\rm rel}^3 = (M_\star + M_p)\,P^2
```

Eliminating a\_rel gives the **astrometric mass function**, which depends only on measured quantities:

```math
\frac{M_p^3}{(M_\star + M_p)^2} = \frac{(a_0/\varpi)^3}{P^2} \qquad (\text{au, yr}, M_\odot)
```

The DR4 catalogue uses this mass function to sort companions: the exoplanet pipeline kept solutions with mass function below 0.5 M⊙, and about 1% of its roughly 150,000 solutions are small enough to be planets. With M★ from isochrones or spectroscopy, solve for M\_p by iteration. For a planet, M\_p ≪ M★, and the result simplifies to a formula students code up and apply to every posterior sample in tutorial Part 2:

```math
M_p \approx \frac{a_0}{\varpi}\,M_\star^{2/3}\,P^{-2/3} \qquad (M_\odot,\ \mathrm{yr})
```

In the tutorial the simulated 3 M\_Jup planet comes back at about 2.7 to 2.8 ± 0.2 M\_Jup from both the 2D and the 1D data: a measurement good to about 7%, a little low because of noise in a₀.

**Combining with RVs.** An RV orbit gives P, e, ω and K, so M\_p sin i. Astrometry gives i. Together they give M\_p directly, and they share P, e and ω, so a joint fit is much tighter than either alone. Two checks are worth teaching:

- Check the ω convention. RV papers usually quote ω for the star; relative orbits (imaging, visual binaries) quote it for the companion, 180° away. Gaia's photocentre orbit is the star's. Mixing conventions makes a joint fit fail.
- Astrometry alone cannot tell which node is ascending; RVs can. So RVs fix Ω uniquely.

With joint fits, "planets" sometimes turn into brown dwarfs or stars. Kepler-1541's companion, previously validated as an Earth-sized planet, is better explained by a white dwarf in DR4 (Gaia Collaboration, Segransan et al. 2026).

## 5. What Gaia actually measures

Gaia measures one coordinate at a time: the star's position along the scan direction, called the abscissa w. Everything else follows from that.

![Each transit gives one number: the star's offset along the scan](figures/class1_scan_geometry.png)

The across-scan component (the dashed drop) is thrown away. Only the projection w onto the scan direction, set by the scan angle ψ, is measured.

- **Scanning.** Gaia spins every 6 hours with two fields of view 106.5° apart, so a star is usually seen in pairs of transits 106.5 minutes apart. The spin axis precesses, so the same star is revisited in clumps every few weeks, from a slowly changing direction. The scan angle ψ is the direction of motion on the sky (ψ = 0 toward north, 90° toward east).
- **One dimension.** Each transit crosses one SkyMapper CCD and nine Astrometric Field (AF) CCDs. Only the along-scan position is precise; DR4's epoch\_astrometry contains no across-scan centroids.
- **Irregular sampling.** About 100 to 150 usable transits per source over 66 months (25 July 2014 to 20 January 2020), clumped and unevenly spaced. Periodograms will have aliases.
- **DR4 epoch astrometry.** For the first time, the individual measurements are public for every source in the main astrometric solution: about 130 billion CCD-level along-scan positions (62 TB). Appendix B shows how they are combined into one measurement per transit, the data product the tutorial works with.

### The 1D model

Each transit gives one number, the abscissa w: the 2D offset of Section 4 projected onto the scan direction.

```math
w = \Delta\alpha^*\sin\psi + \Delta\delta\cos\psi
```

Substituting the single-star model and the orbit gives the model Gaia fits (Sahlmann et al. 2026, Sect. 3.1):

```math
w = (\Delta\alpha^*_0 + \mu_{\alpha^*} t)\sin\psi + (\Delta\delta_0 + \mu_\delta t)\cos\psi + \varpi f_w + a_0\left[(BX + GY)\sin\psi + (AX + FY)\cos\psi\right]
```

The along-scan parallax factor f\_w = f\_α sin ψ + f\_δ cos ψ is provided by the archive for every transit, so students never need Gaia's orbit around the Sun. The parameters are the same 12 as in 2D, so nothing new needs to be learned about the physics.

### Why 1D is harder

- **You can't see the orbit.** Each residual is a different projection of the ellipse, so the residuals against time look like scatter, not a wobble. The trick of reading the period and size off the residuals fails.
- **Periodograms use the wrong template.** A Lomb-Scargle periodogram looks for a sinusoid, but a projected orbit is a sinusoid multiplied by a scan angle that jumps from transit to transit.
- **Local optimisers get lost.** Started from a random period, the 12-parameter least-squares fit of Section 4 rarely finds the orbit. Started near the right period, it does.

Tutorial Part 3 lets students discover all three, which motivates a proper search: one that explores every period, not just the neighbourhood of a guess.

## 6. Searching for orbits with harv

[harv](https://github.com/adrn/harv) (Price-Whelan et al.; [docs](https://harvey.readthedocs.io), [paper](https://arxiv.org/abs/2611.35085)) fits Keplerian orbits to radial velocities, Gaia astrometry, or both. It is the successor to The Joker (Price-Whelan et al. 2017), and its search is the most intuitive one possible: brute force.

1. **Draw** a huge number of orbits (a million in the tutorial) at random from the prior: period (log-uniform between limits you choose), eccentricity, phase and angles.
2. **Score** each one by its likelihood.
3. **Keep** each with probability proportional to its likelihood. This is **rejection sampling**, and what survives is a fair sample from the posterior, even when the posterior has several separate peaks at different periods.
4. **Refine** with MCMC (harv uses NUTS via numpyro), starting from the survivors.

Brute force in 12 dimensions would never work. harv makes it work by noticing that, once the period, eccentricity, phase and angles are fixed, the model is a plain weighted sum of the other parameters (position, proper motion, orbit size), and those can be solved for, and integrated out, exactly with linear algebra (Appendix A). Only the non-linear parameters are drawn at random.

Two things are worth discussing with students:

- **A strong signal leaves few survivors.** The likelihood is so narrow that only a handful of a million random orbits land on it. The survivors locate the peak; the MCMC measures its width.
- **What a non-detection looks like.** For a single star, the survivors are spread over all periods: the data cannot rule out much. A detection collapses them onto one period.

harv also fits a **jitter** term, extra scatter added in quadrature to the formal uncertainties. Real Gaia data need it: Gaia's formal per-transit errors are slightly optimistic, and calibration and attitude errors add a floor.

### Real DR4 data in the tutorial

Tutorial Part 5 downloads per-transit DR4 data for a few stars, prepared by the harv team from the DR4 pre-release, and searches them blind with periods from 10 to 2000 days. Each star tells a different story:

| Star | What students find |
| --- | --- |
| Gaia-4 | Reduced χ² of 21 for a single star. The search finds P ≈ 574 ± 6 d and a true mass of about 10.5 ± 0.5 M\_Jup around a 0.644 M⊙ M dwarf, close to the published 11.8 ± 0.7 M\_Jup from astrometry plus RVs (Stefansson et al. 2025) |
| plx-G9 (control) | Reduced χ² of 0.96: a single star fits. The search output shows what a non-detection looks like |
| HD 114762 | The first RV "brown dwarf" (M sin i ≈ 11 M\_Jup, 84 d). Astrometry shows a nearly face-on orbit and a stellar mass |
| Gaia BH3 | A star orbiting a 33 M⊙ dormant black hole, with a period longer than the DR4 baseline |

The same code works for any star: students can fetch raw epoch astrometry from the Gaia archive and turn it into per-transit data (Appendix B).

## 7. Degeneracies and false positives

Most astrometric "planets" that fail do so for one of four reasons. Each is a property of the model above, not just bad luck.

| Problem | Why it happens | What breaks it |
| --- | --- | --- |
| Periods near 1 year | The orbit looks like extra parallax: both repeat yearly | RVs; a well-sampled orbit with e > 0; a planet clearly away from 1 yr |
| Periods longer than the baseline | A partial orbit is absorbed by proper motion and shows up as acceleration | Hipparcos-Gaia proper-motion differences (Class 2); a longer baseline (DR5 covers about 10.5 years) |
| Photocentre versus star | A luminous companion pulls the light centre back toward the barycentre, so a₀ is smaller than the star's orbit | Photometry: excess flux on the CMD; spectroscopy (double lines) |
| Scan-angle signals | Marginally resolved pairs shift the centroid depending on scan direction, which can mimic an orbit | Scan-angle terms in the model (DR4 tests these) |

**The photocentre equation.** For a binary with fractional mass B = M₂/(M₁+M₂) and fractional light β = L₂/(L₁+L₂), the photocentre semi-major axis is

```math
a_0 = a_{\rm rel}\,(B - \beta)
```

![A bright companion pulls the light centre toward the barycentre](figures/class1_photocentre.png)

Gaia follows the light centre, which circles the fixed barycentre at a distance (B − β) a. As the companion gets brighter, that distance shrinks, and for a twin it vanishes.

For a planet, β ≈ 0 and a₀ is the star's orbit. For two identical stars, B = β = 1/2 and the photocentre does not move at all. For two nearly identical stars, B − β is small, so a₀ is small. A **twin binary** therefore produces a tiny, planet-like photocentre orbit around a star that has twice the expected flux. Gaia Collaboration (Segransan et al. 2026) find these are the main false positive among DR4 low-mass companions. That is the starting point for Class 2.

**DR3 cautionary tales.** Several DR3 exoplanet candidates turned out to be stellar or brown-dwarf companions. In DR4, the data for HIP 66074 show no excess signal at all (Sahlmann et al. 2026). The DR3 candidate Gaia-4b, on the other hand, was confirmed with RVs in 2025 and recovered in DR4 with P ≈ 581 days.

## 8. What DR4 changed

|  | DR3 (2022) | DR4 (Dec 2, 2026) |
| --- | --- | --- |
| Data span | 34 months | 66 months |
| Epoch astrometry public | No | Yes, for every source in the main solution |
| Exoplanet pipeline orbits | Dozens of known-planet orbits plus candidates | 150,830 solutions in four tables; about 1% with planet-like mass functions |
| Models | Single Keplerian | Adds acceleration, jerk, scan-angle terms and two-Keplerian (triple) models |
| Vetted planets | A few confirmed later (e.g. Gaia-4b) | A gold sample of 566 giant planets around G9–M1.5 dwarfs within 200 pc, 300 to 3000 day periods |

The most important change for this course is the public epoch astrometry: students can refit, re-vet and re-count, rather than trusting the catalogue.

## Discussion questions

1. Gaia is most sensitive to giants at 1 to 5 au around nearby low-mass stars. Which of the course's big questions does that population answer, and which can it not touch?
2. Why is astrometry poor at 1-year periods, and why does that matter for finding Earth analogs even with a future, far more precise astrometric mission?
3. If an RV survey and Gaia disagree on a planet's period, which would you trust, and what would you check first?
4. Flat priors on Thiele-Innes constants versus flat priors on a₀ and isotropic inclinations: which is right, and does it matter for a population study?
5. The brute-force search draws a million orbits from the prior. How does the choice of prior on the period change what you find, and what you would conclude from a non-detection?

## Readings

- A: [Perryman et al. 2014](https://arxiv.org/abs/1411.1173), the predicted Gaia planet yield (original syllabus paper)
- B: Sahlmann et al. 2026, *Gaia DR4: Astrometric orbit determination for exoplanet discovery* (A\&A; shared PDF). Sections 2 and 3 cover everything in this lecture.
- C (seminal): [Casertano et al. 2008](https://arxiv.org/abs/0802.0515), the double-blind test of planet detection with Gaia
- Background for Class 2: Gaia Collaboration, Segransan et al. 2026, *Gaia DR4: Exploring the brown-dwarf desert and the architectures of multiple systems* (A\&A; shared PDF), Sections 1 to 3
- Code for the tutorial: the harv paper ([arXiv:2611.35085](https://arxiv.org/abs/2611.35085)) and its predecessor, The Joker ([Price-Whelan et al. 2017](https://arxiv.org/abs/1610.07602)), which introduced the rejection-sampling search

## Appendix A. Making the fit fast

The main text fits all 12 parameters as physical quantities, because that is the clearest way to learn. Production codes (the DR4 pipeline, harv) do much less work, by spotting that most of the model is linear. This appendix goes with tutorial Appendix A. Following Sahlmann et al. (2026), Sect. 3.1:

**Single-source model** (5 parameters: offsets Δα\*, Δδ; proper motions μα\*, μδ; parallax ϖ). Here t is time since J2017.5 and fϖ is the along-scan parallax factor, set by Gaia's position relative to the solar-system barycentre.

```math
w_{\rm ss} = (\Delta\alpha^* + \mu_{\alpha^*} t)\sin\psi + (\Delta\delta + \mu_\delta t)\cos\psi + \varpi f_\varpi
```

**Keplerian orbit** (7 parameters: P, e, T₀, a₀, i, ω, Ω). The photocentre moves on an ellipse. Solve Kepler's equation for the eccentric anomaly E, then

```math
E - e\sin E = \frac{2\pi}{P}(t - T_0), \qquad X = \cos E - e, \qquad Y = \sqrt{1-e^2}\,\sin E
```

```math
w_{\rm K} = (B X + G Y)\sin\psi + (A X + F Y)\cos\psi
```

**The Thiele-Innes trick.** The four constants A, B, F, G repackage a₀, i, ω and Ω:

```math
\begin{aligned}
A &= a_0(\cos\omega\cos\Omega - \sin\omega\sin\Omega\cos i) & B &= a_0(\cos\omega\sin\Omega + \sin\omega\cos\Omega\cos i)\\
F &= -a_0(\sin\omega\cos\Omega + \cos\omega\sin\Omega\cos i) & G &= -a_0(\sin\omega\sin\Omega - \cos\omega\cos\Omega\cos i)
\end{aligned}
```

Once P, e and T₀ are fixed, X and Y are known numbers at every epoch, and w = w\_ss + w\_K is **linear** in nine parameters (Δα\*, Δδ, μα\*, μδ, ϖ, A, B, F, G). A 12-parameter non-linear fit becomes a 3-parameter search wrapped around a weighted least-squares solve. Afterwards, a₀, i, ω and Ω are recovered from A, B, F, G in closed form (the tutorial provides the inversion). Note the A, B, F, G here include the factor a₀, unlike the unit rotation coefficients of Section 3.

**Model hierarchy in DR4.** The pipeline tries models of increasing complexity and keeps the one with the lowest BIC: single star; single star plus acceleration (quadratic) and jerk (cubic) terms for long-period companions; one Keplerian; one Keplerian plus acceleration; two Keplerians. It also tests scan-angle-dependent terms, which flag marginally resolved binaries (Section 7). The DR4 pipeline fits frequency ν = 1/P and the mean anomaly at J2017.5 rather than P and T₀, which behaves better for long periods; harv uses the phase of periastron, t\_p/P, for the same reason.

### The fast fitting recipe

With the linear trick, the fit of Section 4 becomes:

1. **Fit a single star first.** Solve the 5-parameter linear model in one step and look at χ².
2. **Search periods.** For a grid of periods, fit the 9-parameter linear model with circular orbits at two phases, and plot the drop in χ² against period. That is the astrometric periodogram, a periodogram with the right template for 1D data. The DR4 pipeline uses an analytic false-alarm probability, which assumes roughly regular sampling; combining CCDs into transits helps meet that assumption.
3. **Refine and sample.** Starting from the periodogram peak, optimise over (P, e, T₀) only, solving the linear part at each step. Then sample the posterior in 3 dimensions.

**Marginalising the linear parameters.** With flat priors on the nine linear parameters, they can be integrated out exactly. With M the design matrix and C the data covariance,

```math
\ln\mathcal{L}_{\rm marg}(P, e, M_{\rm ref}) = -\tfrac{1}{2}\chi^2_{\min} - \tfrac{1}{2}\ln\det\!\left(M^{\top} C^{-1} M\right) + \text{const}
```

MCMC then runs in 3 dimensions instead of 12, and the linear parameters are drawn afterwards from their Gaussian conditional distribution. A useful discussion point: flat priors on A, B, F, G are not flat priors on a₀ and i. What do they imply?

**Model selection.** DR4 compares models with the Bayesian information criterion, BIC = χ² + k ln N, and adds a jitter term to absorb unmodelled noise. Ask students why a jitter term matters more for bright stars than faint ones.

## Appendix B. From CCD measurements to one point per transit

This appendix goes with tutorial Appendix B. As a star crosses the focal plane it passes one SkyMapper CCD (which detects it) and nine Astrometric Field CCDs (which measure it). The DR4 epoch\_astrometry table has one row per transit, and its measurement columns are arrays with one entry per CCD, the SkyMapper first. The key columns are obs\_time\_tcb and obs\_time\_bary\_corr (time, in ns from 2010.0 TCB, and its barycentric correction), centroid\_pos\_al and centroid\_pos\_error\_al (along-scan position and error, mas), scan\_pos\_angle, used\_by\_agis\_al (whether the Gaia astrometric solution used that CCD) and parallax\_factor\_al.

**The recipe the tutorial uses**, following the harv team's preparation of the DR4 pre-release data:

1. Drop the SkyMapper entry and keep CCDs with used\_by\_agis\_al true.
2. Convert times to days since J2017.5 at the barycentre.
3. Combine the CCDs into one inverse-variance weighted mean, with uncertainty (Σ 1/σₖ²)^(−1/2), and average their times and scan angles.

Nine CCDs give a transit about three times more precise than one CCD, if the CCD errors are independent. They are not quite: CCDs in one transit share attitude and calibration errors, which is one reason a jitter term is needed.

**The recipe used by the DR4 exoplanet pipeline** (Sahlmann et al. 2026, Sect. 2.2.1) is a little different. Students can try both and compare:

1. Drop the SkyMapper measurement; keep the nine AF CCDs.
2. Keep only ccd\_proc\_flags of 0 or 8192 (removes saturated and otherwise suspect centroids).
3. Within each transit, reject points more than 3 MAD from the median; drop transits with fewer than 5 points.
4. Combine each transit into a single weighted-mean abscissa. This cuts the data volume by about 10, hides CCD-to-CCD correlations, and makes the sampling less clumpy.

The pipeline also dropped data before 29 November 2014, but the authors now recommend that users keep it. For nearby stars (parallax above 5 mas) with a known RV, the data were corrected for perspective acceleration.
