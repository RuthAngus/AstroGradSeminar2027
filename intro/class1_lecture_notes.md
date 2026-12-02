# Class 1: Where are the Earths, and how do we fit a model?

*Lecture notes for week 1 (Jan 19, 2027), about 45 minutes.* The companion tutorial is the [Class 1 notebook](class1_state_of_the_field.ipynb) ([open in Colab](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/intro/class1_state_of_the_field.ipynb)).

This course follows five surveys that are starting, or about to start: Gaia DR4, Roman, PLATO, the Terra Hunting Experiment and the Habitable Worlds Observatory. Together they are trying to answer one question: **where are the Earths, and which ones can we characterise?** This opening class sets up that question in two halves. The first half is a tour of what we know, told through the physics of each detection method, so that the gaps in our knowledge appear as gaps in sensitivity. The second half is a refresher on the statistics we will use every week: likelihoods, priors, posteriors, χ² and MCMC.

Each section sets up one part of the companion notebook:

| Notes | Tutorial | Data |
| --- | --- | --- |
| Sections 1 and 2 | Part 1a and 1b: the archive, mass–period and radius–period diagrams | NASA Exoplanet Archive |
| Sections 3 and 4 | Part 1c and 1d: code each detection limit, find where Earth 2.0 sits | archive plus your own curves |
| Section 5 | Part 2a to 2e: Bayes, χ², intrinsic scatter, your own MCMC, emcee | simulated mass–radius data |
| Section 5 | Part 2f and 2g *(if time, or homework)*: the real mass–radius relation, model comparison | NASA Exoplanet Archive |

The core of the 50-minute tutorial is Part 1 and Parts 2a to 2e.

---

## 1. The census

The NASA Exoplanet Archive [passed 6,000 confirmed planets in September 2025](https://www.jpl.nasa.gov/news/nasas-tally-of-planets-outside-our-solar-system-reaches-6000/). In just over thirty years the field went from the first planets around a pulsar and the first hot Jupiter around a Sun-like star (51 Pegasi b, [Mayor & Queloz 1995](https://ui.adsabs.harvard.edu/abs/1995Natur.378..355M/abstract)) to a population large enough to do statistics on.

The main populations, as they appear in the archive:

- **Hot Jupiters.** Giant planets on orbits of a few days. The first to be found, because they are the easiest to find, but they orbit only about 1% of Sun-like stars.
- **Super-Earths and sub-Neptunes.** Planets between 1 and 4 Earth radii on orbits of days to months. They have no counterpart in the Solar System, yet they are the most common planets we know of. Kepler showed they split into two groups with a gap between them near 1.5 to 2 Earth radii ([Fulton et al. 2017](https://arxiv.org/abs/1703.10375)): rocky super-Earths below, and planets with a few percent of their mass in gas or volatiles above.
- **Cold giants.** Jupiter- and Saturn-mass planets beyond about 1 au, found mostly by long-running RV surveys and microlensing.
- **Wide-orbit giants.** Young, hot, massive planets tens of au from their stars, seen directly in thermal emission.

The archive is a **high-level data product**: someone has already turned light curves, spectra and images into periods, masses and radii. That is where we start today. Over the term we will strip back step by step to the data each survey actually takes.

*Tutorial Part 1a: download the archive and count discoveries by method and year.*

## 2. Five ways to see a planet

Each method measures a different signal, and each signal scales differently with the planet's mass, size and orbit. Those scalings, not the number of planets, set the shape of the plots you will make.

**Radial velocities.** The star orbits the centre of mass, and its line-of-sight velocity varies with semi-amplitude

$$K = \left(\frac{2\pi G}{P}\right)^{1/3}\frac{M_p \sin i}{M_\star^{2/3}} \quad (M_p \ll M_\star,\ e = 0).$$

Jupiter makes the Sun move at about 12.5 m/s, and Earth at about 9 cm/s. RVs measure $M_p \sin i$, a minimum mass, and the signal falls slowly with period, as $P^{-1/3}$.

**Transits.** A planet crossing its star blocks a fraction $\delta = (R_p/R_\star)^2$ of the light: 1% for Jupiter, 84 ppm for Earth across the Sun. Transits measure radius, not mass. Two things make long periods hard. The planet must transit at all, with probability about $R_\star/a$ (0.5% for Earth), and there are fewer transits per year to average over.

**Astrometry.** The star traces a small ellipse on the sky, of angular size

$$\alpha = \frac{M_p}{M_\star}\frac{a}{d}.$$

Jupiter seen from 10 pc moves the Sun by 0.5 mas; Earth, by 0.3 μas. Astrometry measures true mass and the full 3D orbit, and the signal *grows* with period (as $P^{2/3}$), so it is best at wide orbits, up to the length of the mission. This is the subject of the Gaia classes.

**Microlensing.** A foreground star lenses a background star when they line up, and any planet near the lens's Einstein radius,

$$R_E = \sqrt{\frac{4GM_L}{c^2}\frac{D_L(D_S - D_L)}{D_S}},$$

adds a short anomaly to the light curve. For a typical lens toward the Galactic bulge, $R_E$ is a few au, just beyond the snow line. The signal depends only weakly on planet mass, so microlensing can find planets of Mars mass and below. It also finds planets that are not bound to any star.

**Direct imaging.** Block the starlight with a coronagraph and look for the planet beside it. In reflected light, the planet-to-star contrast is roughly

$$C \approx \frac{A_g}{\pi}\left(\frac{R_p}{a}\right)^2,$$

about $10^{-10}$ for Earth at quadrature and $10^{-9}$ for Jupiter. Imaging is limited at small separations by the inner working angle (about $3\lambda/D$), so it works for the nearest stars only. It is the only method that collects the planet's own light, so it is the route to spectra of temperate rocky planets.

*Tutorial Part 1b: plot mass–period and radius–period diagrams coloured by method.*

## 3. The archive is a map of selection effects

The densest regions of a mass–period plot are where planets are *easiest to find*, not necessarily where they are most common. Three warnings for reading the archive:

1. **Each method sees a different slice.** RV and transit planets crowd at short periods because the signals are biggest and the surveys were shortest there. Microlensing planets cluster near a few au because that is where $R_E$ is. Imaged planets are young and massive because they glow brightest.
2. **Different methods measure different things.** Transits give radius, RVs give $M \sin i$, astrometry and microlensing give mass. Putting them on one plot mixes quantities.
3. **Composite tables fill gaps.** The `pscomppars` table fills a missing mass or radius with a value calculated from a mass–radius relation. Plot those, and you will "discover" the relation you put in.

To turn counts into how common planets really are, we need to know what each survey could have found, which is the topic of the injection-recovery and occurrence-rate classes later in the term.

*Tutorial Part 1c: code each method's detection limit from the formulas above.*

## 4. The empty box, and the five surveys

Draw a box around an Earth twin: about one Earth mass or radius, on a 200 to 600 day orbit, around a Sun-like star. **No planet in the archive is in it.** RVs today reach about 1 m/s, ten times too large. Kepler found Earth-sized planets, but mostly around smaller stars or on shorter orbits, and the ones near the box orbit stars too faint to weigh. Astrometry, microlensing and imaging are not yet sensitive there.

Each survey in this course attacks the box, or the context around it, from a different side:

| Survey | Technique | Status | The question it answers |
| --- | --- | --- | --- |
| Gaia DR4 | Astrometry | Released Dec 2, 2026 | How common are Jupiter analogs and cold giants, and how are planetary systems arranged in 3D? |
| Roman | Microlensing | Launched 2026; first data 2027 | What are planets like beyond the snow line, down to Mars mass, and how many float free? |
| PLATO | Transits, asteroseismology, rotation | Launch planned for 2027 | How common are Earth-sized planets in the habitable zones of bright Sun-like stars, and how old are they? |
| Terra Hunting | Radial velocities | 10-year survey began Dec 2025 | Can we weigh an Earth twin around one of the nearest Sun-like stars, despite stellar activity? |
| HWO | Direct imaging | Concept and technology maturation; launch 2040s | Can we take a spectrum of a nearby Earth-like planet, and does it show signs of life? |

They also depend on each other. Gaia's giant planets show where Earths could survive; PLATO's ages and Terra Hunting's masses tell us which planets are worth imaging; and HWO needs a list of nearby targets that those surveys will supply. The 2020 Astronomy and Astrophysics Decadal Survey (reading A) set this up as a national priority.

*Tutorial Part 1d: draw every survey's limit on one plot and find where Earth 2.0 sits.*

## 5. Fitting models to data

Every class this term ends with fitting a model to data. The tutorial follows [Hogg, Bovy & Lang (2010)](https://arxiv.org/abs/1008.4686), which builds up from the simplest case, a straight line, and is honest about what goes wrong.

### Bayes' theorem

For parameters $\theta$ and data $D$,

$$p(\theta \mid D) = \frac{p(D \mid \theta)\, p(\theta)}{p(D)},$$

posterior = likelihood × prior / evidence. The likelihood is a model of how the data were generated, including the noise. The prior is what we believed before. The evidence normalises the posterior; we can ignore it when fitting one model, but not when comparing models.

Two habits matter more than any formula. **Write down the generative model first**: what would you need to simulate the data? And **test on fake data**: if you can't recover the truth from data you made yourself, you can't trust a fit to real data.

### The Gaussian likelihood and χ²

If each measurement $y_i$ has independent Gaussian noise $\sigma_i$ around a model $f(x_i; \theta)$,

$$\ln p(D\mid\theta) = -\frac{1}{2}\sum_i\left[\frac{(y_i - f(x_i;\theta))^2}{\sigma_i^2} + \ln(2\pi\sigma_i^2)\right] = -\frac{\chi^2}{2} + \text{const}.$$

So with flat priors, maximising the posterior is minimising χ². For a model that is linear in its parameters (a straight line, a polynomial, a sum of sines at fixed frequencies), the minimum has a closed form (Hogg et al. equation 14):

$$\theta = [A^{\mathsf T}C^{-1}A]^{-1}[A^{\mathsf T}C^{-1}Y],$$

with parameter covariance $[A^{\mathsf T}C^{-1}A]^{-1}$. But the most intuitive approach, and the one the tutorial starts with, is to compute χ² on a grid and look at it.

**Is the fit good?** If the model and error bars are right, $\chi^2_{\min}$ follows a χ² distribution with $N - k$ degrees of freedom ($k$ parameters), so it should be about $N - k \pm \sqrt{2(N-k)}$. A much larger value means the model is wrong, the errors are underestimated, or there is real scatter the model leaves out.

### Intrinsic scatter

Planets of the same radius do not all have the same mass: their compositions differ. Add a parameter $s$ for that scatter, so each point has variance $\sigma_i^2 + s^2$. Now the $\ln(2\pi(\sigma_i^2 + s^2))$ term in the likelihood is no longer constant, and it is essential. Without it, a huge $s$ would drive the χ² term to zero and always "win". The log term penalises a model that is too vague. This is why we need the whole likelihood and not just χ².

### Priors

Flat priors are a choice, not an absence of a choice. A prior flat in $s$ and a prior flat in $\ln s$ say different things about how big the scatter could be. When the data are informative the choice hardly matters; when they are not, it can dominate the answer. Reading B (Sandberg, Drexler & Ord 2018) is a dramatic example: priors spanning many orders of magnitude on the Drake equation's factors change the conclusion entirely.

### Sampling the posterior: MCMC

A grid needs $n^k$ evaluations for $k$ parameters: fine for 2, painful for 3, impossible for the 12 of an astrometric orbit. Markov chain Monte Carlo draws samples from the posterior instead. The **Metropolis** algorithm is a random walk: propose a step, always accept it if it goes uphill in probability, and accept it with probability $p(\theta')/p(\theta)$ if it goes downhill. The walker spends time in each region in proportion to its probability, so a histogram of where it has been is the posterior. Things to check: that the chain has forgotten its start (burn-in), that the acceptance fraction is sensible (roughly 0.2 to 0.5), and how many steps it takes to produce an independent sample (the autocorrelation time).

[emcee](https://arxiv.org/abs/1202.3665) (Foreman-Mackey et al. 2013) runs an ensemble of walkers that choose their steps from each other's positions, so it adapts to correlated parameters without hand-tuning. It needs only a function that returns the log-posterior, which is exactly what you write by hand first.

### Comparing models: Δχ²

A model with more parameters always fits at least as well. For nested models with Gaussian noise, if the simpler model is true, the improvement

$$\Delta\chi^2 = -2(\ln\mathcal{L}_{\max,\,\rm simple} - \ln\mathcal{L}_{\max,\,\rm complex})$$

follows a χ² distribution with as many degrees of freedom as extra parameters. This is the same test the Gaia classes use to decide whether a star's motion needs a planet. Two cautions, both of which come back later: it does not apply when the extra parameter has no meaning in the simple model (a planet's period when there is no planet), and searching over many periods makes large Δχ² values more likely by chance. That is where false-alarm probabilities and injection-recovery come in.

*Tutorial Part 2: Bayes in one dimension; a line fit by grid and by linear algebra; intrinsic scatter; your own Metropolis sampler; emcee; then the real mass–radius relation and a Δχ² test for a break in it.*

### Where these tools come back

| Tool | Where it returns |
| --- | --- |
| Gaussian likelihood, least squares | Gaia orbit fitting, Keplerian RV fits, transit fits |
| MCMC and emcee | Every module |
| Δχ² and false-alarm thresholds | Gaia planet search, transit search |
| Intrinsic scatter, jitter terms | Gaia (`harv`'s jitter), RV stellar activity |
| Injection-recovery | Transit search, Terra Hunting detection limits |

---

## Discussion questions

1. Which corner of the mass–period plane is empty because planets are rare there, and which because we can't see there yet? How would you tell the difference?
2. Kepler found thousands of planets but left the Earth-twin box empty. Was that a failure of the telescope, of the stars, or of the follow-up? What does PLATO change?
3. Of the five surveys, which one's big question would you most like answered, and which survey would you bet on to answer it first?
4. When you fit the mass–radius relation, which planets were included in your sample, and which were left out because they were too hard to weigh? How might that bias the answer?
5. A colleague says, "My χ²/dof is 4, so I multiplied my error bars by 2." What would you ask them?

## Readings

No student presentation this week.

- A: [Astro2020 Decadal Survey](https://nap.nationalacademies.org/read/26141), *Pathways to Discovery in Astronomy and Astrophysics for the 2020s* (original syllabus reading): the "Pathways to Habitable Worlds" priority and the recommendation that led to HWO.
- B: [Sandberg, Drexler & Ord 2018](https://arxiv.org/abs/1806.02404), *Dissolving the Fermi Paradox* (original syllabus reading): a lesson in what honest priors do to a conclusion.
- Guide for the tutorial: [Hogg, Bovy & Lang 2010](https://arxiv.org/abs/1008.4686), *Data analysis recipes: Fitting a model to data*. Read Sections 1 and 2 before class.
- C (seminal): [Winn & Fabrycky 2015](https://arxiv.org/abs/1410.4199), *The Occurrence and Architecture of Exoplanetary Systems* (ARA&A), the best single review of what the census tells us.
- Background:
  - [Fulton et al. 2017](https://arxiv.org/abs/1703.10375), *The California-Kepler Survey. III. A Gap in the Radius Distribution of Small Planets* (AJ 154, 109)
  - [Foreman-Mackey et al. 2013](https://arxiv.org/abs/1202.3665), *emcee: The MCMC Hammer* (PASP 125, 306)
  - [Chen & Kipping 2017](https://arxiv.org/abs/1603.08614), *Probabilistic Forecasting of the Masses and Radii of Other Worlds* (ApJ 834, 17), a full Bayesian treatment of the mass–radius relation you fit in Part 2f
