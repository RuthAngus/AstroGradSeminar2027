# Gaia DR4 Class 2: Is it really a planet?

*Lecture notes for week 3, about 45 minutes.* The companion tutorial is the [Class 2 notebook](class2_searching_gaia.ipynb) ([open in Colab](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/gaia/class2_searching_gaia.ipynb)).

## Overview

In Class 1 we fitted an orbit to Gaia-4, a star we already knew had a planet. That is the easy case. Gaia DR4 contains epoch astrometry for well over a billion sources, and almost none of them have a detectable planet. The question for this class is: **if you didn't know the answer, how would you know you had found a planet?**

That question has two halves. First, is there a signal at all, or did the search find a pattern in the noise? Second, if there is a signal, is it a planet, or something else that moves the photocentre in the same way? By the end of the class you should be able to set a detection threshold from data with nothing in it, search a sample of stars blind, recognise the main impostors, and confirm a planet by fitting astrometry and radial velocities together.

| Notes | Tutorial | Data |
| --- | --- | --- |
| Section 1: from one star to a catalogue | (context for the whole tutorial) |  |
| Section 2: when is a detection real? | Part 1: calibrate a detector | real DR4 quasars and single stars |
| Section 3: impostors | Part 2: blind search; Part 3: HD 114762 | mock targets on real DR4 noise; real DR4 |
| Section 4: confirmation with RVs | Part 4: Gaia-4b | real DR4 astrometry and RVs |

## 1. From one star to a catalogue

The DR4 exoplanet pipeline (Sahlmann et al. 2026) did what we did in Class 1, but for every source within about 200 pc, with no human looking at the fits. Three things have to change when you go from one star to millions.

**Speed.** A 12-parameter MCMC per star is out of the question. The pipeline uses the linear trick from Class 1's Appendix A: for a fixed period (and eccentricity and periastron time), the model is linear in the other parameters, so each trial orbit is a single matrix solve. The first step is a **periodogram** of circular orbits, on a grid of 50,000 periods from 1 to 50,000 days. Only the best peaks are followed up with full Keplerian fits.

**A model ladder.** The pipeline does not only ask "orbit or no orbit". For each source it fits a ladder of models (up to 21 of them):

- no Keplerian: single star, single star plus acceleration, plus acceleration and jerk;
- one Keplerian, with or without acceleration or jerk terms;
- two Keplerians;
- each of the above with extra **scan-angle harmonic** terms, which soak up spurious signals that depend on the direction Gaia scans the star (Section 3).

It keeps the model with the lowest **Bayesian information criterion**, BIC = −2 ln L + k ln n, which rewards a better fit but charges ln n for each of the k parameters.

**Decisions by threshold.** Each surviving solution must pass a series of filters (Sahlmann et al. 2026, Sect. 4): a significant parallax (ϖ/σ\_ϖ > 2); a periodogram false-alarm probability below 0.5; a significant orbit size (a₀/σ\_a₀ > 0.5, deliberately loose); a period that doesn't move when scan-angle terms are added; a small **astrometric mass function**; and a Keplerian model that beats the best non-Keplerian one on BIC.

The astrometric mass function is what you can compute from the photocentre orbit alone, without knowing either mass:

```math
f_m = \frac{(a_0/\varpi)^3}{P^2} = \frac{M_p^3}{(M_\star + M_p)^2}\quad (\text{in } M_\odot,\ a_0/\varpi \text{ in au},\ P \text{ in yr})
```

The second equality holds when the companion is dark. The pipeline kept everything with f\_m < 0.5 M☉.

**What came out.** Orbital solutions for **150,059** sources (Gaia Collaboration, Ségransan et al. 2026). Most are binary stars: f\_m < 0.5 M☉ is a generous cut. Sahlmann et al. treat solutions with f\_m < 10⁻⁶ M☉ as planet candidates, which corresponds to a dark companion below 16.7, 10.5 and 6.7 M\_Jup around a 2, 1 and 0.5 M☉ star. After further cuts, Ségransan et al. built a **gold sample** of 1,800 companions around G9 to M1.5 dwarfs with periods of 300 to 3,000 days, including **566 giant planets** below 13 M\_Jup that they consider as good as confirmed.

**The catalogue is a starting point, not an answer.** Ségransan et al. state plainly that the published catalogue still contains "a significant fraction of spurious solutions, precluding reliable population studies". Every entry passed thresholds; that doesn't make it a planet. Sections 2 and 3 are about the two ways an entry can be wrong.

## 2. When is a detection real?

*Sets up tutorial Part 1.*

### The detection statistic

For each trial period P, fit two models by linear least squares, the single star (5 parameters) and the single star plus a circular orbit (9 parameters), and record

```math
\Delta\chi^2(P) = \chi^2_{\rm single} - \chi^2_{\rm orbit}(P)
```

Plotted against P this is the **astrometric periodogram** (Class 1, Appendix A). For a circular orbit the signal is

```math
w_{\rm orbit} = A\, X\cos\psi + B\, X\sin\psi + F\, Y\cos\psi + G\, Y\sin\psi, \qquad X = \cos\tfrac{2\pi t}{P},\ Y = \sin\tfrac{2\pi t}{P}
```

This is linear in (A, B, F, G), so any orbital phase and orientation is covered by one solve. Our detector is the height of the highest peak.

If the noise were Gaussian with correctly estimated errors, and you tested just **one** period, Δχ² for a star with nothing there would follow a χ² distribution with 4 degrees of freedom (one for each extra parameter). Its 99th percentile is 13.3. So a Δχ² of 20 at a period you chose in advance would be a convincing detection.

### The look-elsewhere effect

But we don't choose the period in advance. We search thousands of trial periods and report the best one. Neighbouring periods give almost the same fit, but periods far apart are roughly independent, and the more independent tries you get, the higher the best one will be by chance. This is the **look-elsewhere effect**.

A rough count: two periods are independent when their phases drift apart by a full cycle over the baseline T, so the number of independent frequencies between 1/P\_max and 1/P\_min is about T/P\_min. For DR4 (T ≈ 1,900 days) and P\_min = 10 days, that is about 200. For the best of 200 independent tries to exceed a threshold only 1% of the time, each try must exceed it only 0.005% of the time, which for a χ² with 4 degrees of freedom means Δχ² ≈ 25. Almost double the single-period value.

### Thresholds from nulls

The honest way to set a threshold is empirical: run exactly the same search on data that you know contain nothing, and see how high the peak gets by chance. Two kinds of null data:

- **Quasars.** They are so distant that they have no measurable parallax or proper motion, and certainly no planets. Gaia observes them with the same instrument and scanning law as stars, so their periodograms show the real noise, systematics included.
- **Scrambled data.** Fit a single-star model to a real star, then shuffle its normalised residuals among the transits and add them back. This keeps the real noise level and scanning pattern but destroys any orbit. One star gives you as many fake nulls as you like.

In the tutorial, nine real nulls from the DR4 pre-release (three quasars, six single stars) plus 40 shuffles of each give a 99th-percentile threshold of Δχ² ≈ 24, close to the rough estimate above. The nine real nulls alone have peaks between 9 and 19.

![Periodograms and null distribution](figures/class2_null_threshold.png)

*Left: the periodogram of a star with a planet (Gaia-4) and of a quasar, with the threshold set from nulls. Right: the peak Δχ² of 369 null periodograms. The look-elsewhere effect pushes the 1% threshold from 13.3 to about 24.*

Two cautions. First, a 1% false-alarm rate is far too high for a survey: applied to 10⁹ stars it gives 10⁷ false candidates. Surveys need false-alarm rates of 10⁻⁷ or smaller, far out in the tail, where you can't measure the distribution with a few hundred nulls. That is why the DR4 pipeline uses an analytic false-alarm probability (Baluev 2008), which extrapolates the tail under the assumption of white noise. Second, both the analytic and the shuffling approach assume that the noise in each transit is independent. Real Gaia noise is not quite: errors that depend on the scan direction repeat whenever Gaia scans the star the same way, which is why scan-angle terms are in the model ladder.

### Underestimated errors make everything significant

Δχ² scales as 1/σ². If the per-transit uncertainties are 20% too small, every Δχ² is 56% too big, and thresholds set from simulations with the nominal errors are wrong. Real DR4 stars show excess scatter (reduced χ² of the single-star fit above 1, larger for bright stars). The pipeline fits a **jitter** term, an extra variance added to every transit, before computing the periodogram. `harv` does the same.

### Thresholds in practice

| Source | Threshold | Notes |
| --- | --- | --- |
| Perryman et al. (2014), simulations | Δχ² = 30 / 50 / 100 | "marginal" / "reliable" / "well-determined" |
| Lammers & Winn (2026), DR4 yield prediction | Δχ² > 50 (≈ ΔBIC > 19) | predicts 7,500 ± 2,100 giant planets |
| DR4 exoplanet pipeline, in effect | most solutions have Δχ² > 100 | not imposed directly; the result of all the filters |

The gap between the last two rows is one reason the DR4 catalogue contains far fewer planets than predicted: the pipeline is conservative, and many weaker signals are left for the community to find (Sahlmann et al. 2026, Sects. 5.3 and 6.3).

### Significance of the orbit size

A big Δχ² says a single star doesn't fit. It does not say the orbit is well measured. A second, complementary statistic is the **significance of the semi-major axis**, a₀/σ\_a₀. The DR3 orbit catalogue required it to be above about 5 (Halbwachs et al. 2023). The DR4 pipeline kept it deliberately loose (above 0.5) so that partly covered long-period orbits stay in the catalogue, and Ségransan et al. apply stricter cuts on top. Orbits with periods much longer than the baseline can have a huge Δχ² and a tiny a₀/σ\_a₀: the star clearly moves, but we can't tell how far.

## 3. Impostors

*Sets up tutorial Parts 2 and 3.*

Suppose the signal is real. A photocentre that moves on a Keplerian ellipse is not automatically a star with a planet. Here are the main impostors.

| Impostor | What it looks like | How to catch it | Example |
| --- | --- | --- | --- |
| Near-equal binary star | small photocentre orbit, planet-like mass function | star sits up to 0.75 mag above the main sequence; RVs show a stellar companion | the main false positive among DR4 low-mass companions (Ségransan et al. 2026) |
| Face-on stellar companion | RV M\_p sin i looks planetary | astrometry gives a nearly face-on orbit and a stellar true mass | HD 114762 (tutorial Part 3) |
| Period near one year | orbit trades off against the parallax | flag periods near 365 d; parallax disagrees with the photometric distance; RVs | spurious DR4 solutions cluster there (Ségransan et al. 2026) |
| Period longer than the baseline | partial orbit, absorbed into proper motion; looks like an acceleration | acceleration model fits nearly as well; periodogram peaks at the longest period; a₀/σ\_a₀ small | Gaia BH3 |
| Scan-angle signal | marginally resolved pair or calibration error moves the centroid depending on scan direction | scan-angle harmonic terms win on BIC, or move the period | spurious orbits mostly at P ≲ 100 d (Holl et al. 2023) |
| White dwarf companion | a dark companion of the "right" mass | mass too high for a planet once i is known; UV excess | Kepler-1541 (Ségransan et al. 2026) |
| Background source | no parallax | parallax consistent with zero | quasars |

### Twin binaries

The most important impostor. Gaia measures the **photocentre**, the light-weighted centre of everything in its window. For a binary with relative orbit size a, mass fraction B = M₂/(M₁ + M₂) and flux fraction β = F₂/(F₁ + F₂), the photocentre's orbit has size

```math
a_0 = a\,(B - \beta)
```

For a planet, β ≈ 0 and a₀ = aB = a★, as in Class 1. For two identical stars, B = β = 1/2 and the photocentre **doesn't move at all**. For two nearly identical stars, B − β is small but not zero, so a binary star with a period of a few years can produce a photocentre orbit of a fraction of a milliarcsecond, exactly like a giant planet. Its mass function then looks planetary.

The giveaway is the brightness. Two equal stars at the same distance are twice as bright as one, so the system sits 2.5 log₁₀ 2 = 0.753 mag **above the main sequence** at the same colour. Ségransan et al. (2026) see this directly in DR4: hosts of low-mass-function orbits split into a main-sequence ridge and a parallel "twin sequence" 0.75 mag brighter. Their gold planet sample keeps only stars where the twin scenario can be ruled out on the colour-magnitude diagram, which works best for K dwarfs (G9 to M1.5), where the two sequences are cleanly separated.

![Twin binaries](figures/class2_twin_binaries.png)

*Left: near-equal binaries sit up to 0.75 mag above the main sequence. Right: the photocentre orbit, in units of the relative orbit, for main-sequence pairs (L ∝ M⁴). It vanishes for equal twins, so near-twins can mimic a planet's small orbit.*

### Face-on orbits: the HD 114762 story

Radial velocities measure only the line-of-sight motion, so they give M\_p sin i, a **minimum** mass. If we happen to see an orbit nearly face-on, sin i is small and the true mass can be far larger.

HD 114762 b was found with RVs in 1989 (Latham et al.): an 84-day orbit with M\_p sin i ≈ 11 M\_Jup. It was one of the first substellar companion candidates, six years before 51 Peg b, and for three decades it sat in exoplanet catalogues. Kiefer et al. (2019) used early Gaia data to show the orbit is nearly face-on (i ≈ 6°), with a true mass of about 108 M\_Jup, and Winn (2022) found about 0.3 M☉ from the DR3 orbit. In the tutorial you fit the DR4 epoch astrometry yourself and find a companion of about 0.2 M☉ (about 200 M\_Jup): a low-mass star.

Astrometry measures the true mass robustly because the orbit's size a₀ doesn't depend on how it is tilted. The tilt itself is hard to measure when the orbit is nearly face-on, because a circle tilted by 5° and one tilted by 20° look almost the same on the sky (cos 5° = 0.996, cos 20° = 0.940). In the tutorial, the DR4 astrometry alone gives i = 19° ± 10° from face-on, while combining the astrometric mass with the RV M\_p sin i gives sin i ≈ 11/206, so i ≈ 3°. The two together pin down the inclination much better than either alone.

How often does this happen? For randomly oriented orbits, cos i is uniformly distributed, so the probability that an orbit is within i₀ of face-on is 1 − cos i₀: 0.4% for 5°, 1.5% for 10°. Rare for any one planet, but among the \~1,000 known RV giants, a handful should be impostors like this.

### Periods near one year

The parallax motion repeats every year, and so does Gaia's view of the star relative to the Sun, so many systematic errors leak into a one-year signal. A real one-year orbit also partly trades off against the parallax: the fitted parallax absorbs some of the orbit and vice versa. Ségransan et al.'s strict selection removes a "concentration near one year" of spurious solutions. A one-year signal is not impossible, but it needs independent confirmation.

### Periods longer than the baseline

With a period of, say, 15 years and a 5.5-year baseline, Gaia sees a short arc of the orbit. Most of it is absorbed into the proper motion; what's left looks like a curvature, an **acceleration**. The model ladder handles this: the acceleration model often wins on BIC. If a Keplerian is fitted anyway, the periodogram piles up at the longest period, and the period, eccentricity and a₀ become strongly degenerate, so the mass is poorly constrained. In the DR4 catalogue, 81 solutions sit at the pipeline's 50,000-day upper limit (Ségransan et al. 2026). The spectacular example is Gaia BH3, a star orbiting a dormant 33 M☉ black hole with an 11.6-year period, found in the DR4 pre-processing (Gaia Collaboration, Panuzzo et al. 2024).

Combining Gaia with Hipparcos, 25 years earlier, measures the change in proper motion over a much longer baseline and helps with these long-period companions.

### The vetting checklist

Used in tutorial Part 2:

1. **Detection:** peak Δχ² above the threshold set from nulls.
2. **Is it a star?** Parallax significantly positive.
3. **Is the orbit closed?** The orbit model beats an acceleration model; the period is shorter than the baseline; a₀/σ\_a₀ is large.
4. **Is the period suspicious?** Not within a few percent of one year (or its harmonics).
5. **Is the star single?** It sits on the main sequence, not up to 0.75 mag above it.
6. **Is the mass planetary?** Companion mass below \~13 M\_Jup, with the star's mass from photometry.
7. **Follow-up:** RVs, which confirm the orbit independently and measure M\_p sin i (Section 4).

## 4. Confirmation with radial velocities

*Sets up tutorial Part 4.*

### What each technique measures

|  | Radial velocities | Astrometry |
| --- | --- | --- |
| Shared | P, e, ω, time of periastron | P, e, ω, time of periastron |
| Size | velocity semi-amplitude K | photocentre semi-major axis a₀ |
| Orientation | none (only sin i, through K) | i and Ω, up to a 180° flip |
| Mass | M\_p sin i | M\_p (with the star's mass) |
| Best at | short periods, high precision on K | long periods, nearby stars |

The RV semi-amplitude for M\_p ≪ M★ is

```math
K = 28.4329\ {\rm m\,s^{-1}}\ \frac{M_p\sin i}{M_{\rm Jup}}\,\frac{1}{\sqrt{1-e^2}}\left(\frac{P}{1\,{\rm yr}}\right)^{-1/3}\left(\frac{M_\star}{M_\odot}\right)^{-2/3}
```

so

```math
M_p\sin i = \frac{K}{28.4329\ {\rm m\,s^{-1}}}\,\sqrt{1-e^2}\,\left(\frac{P}{1\,{\rm yr}}\right)^{1/3}\left(\frac{M_\star}{M_\odot}\right)^{2/3} M_{\rm Jup}
```

### The joint model

The two datasets see the same orbit, so a joint fit uses **one** set of orbital elements (P, e, ω, t\_p, i, Ω, and a₀ or the masses) to predict both. Each dataset keeps its own nuisance parameters: for Gaia the reference position, proper motion, parallax and a jitter; for the RVs a systemic velocity, a zero-point **offset for each spectrograph** (different instruments don't agree on the absolute velocity scale), and an RV jitter that absorbs stellar activity and instrumental noise. The likelihood is the product of the two.

One trap: astrometry alone cannot tell an orbit from its **mirror**, the same orbit with ω and Ω both shifted by 180°. The two trace the same ellipse on the sky, but the star moves towards us in one and away from us in the other, so the RVs strongly prefer one of them. A joint fit started from an astrometric solution should therefore try both; `harv`'s `with_astrometric_mirror()` adds the mirror copy of each astrometric sample. (Published papers also differ on whether ω refers to the star or the companion, which differ by 180°: check before comparing numbers.)

### Why the joint fit beats either alone

RVs measure P, e and ω very precisely, because velocity changes are sharpest near periastron. Pinning those removes the degeneracies that widen the astrometric posterior, especially in e, so the inclination and mass sharpen. Astrometry, in turn, gives the inclination, turning M\_p sin i into M\_p. And the RVs break the mirror ambiguity, so the full 3D orientation of the orbit is known.

### Worked example: Gaia-4b

Gaia-4b was a DR3 astrometric candidate, confirmed with RVs from the FIES, HPF and NEID spectrographs (Stefansson et al. 2025): a giant planet on a 571-day orbit around a 0.64 M☉ M dwarf, with a published mass of 11.8 ± 0.7 M\_Jup. In the tutorial you fit the DR4 astrometry alone and then jointly with the RVs:

|  | Astrometry only | Astrometry + RVs |
| --- | --- | --- |
| P (days) | 578 ± 4 | 575.6 ± 1.1 |
| e | 0.40 ± 0.08 | 0.325 ± 0.021 |
| cos i | −0.52 ± 0.04 | −0.50 ± 0.03 |
| M\_p (M\_Jup) | 10.8 ± 0.45 | 10.85 ± 0.27 |
| M\_p sin i (M\_Jup) |  | 9.3 ± 0.3 |

The RVs shrink the eccentricity uncertainty by a factor of four and the period uncertainty by three, and the mass uncertainty nearly halves. Differences from the published value come from the adopted stellar mass and from the fact that Stefansson et al. combined their RVs with the DR3 orbit solution, not the DR4 epoch data.

### When RVs demote a planet

Joint fits work both ways. RVs can reveal that a planet candidate's companion is far more massive than the astrometry suggested, because a twin binary has a large K (a stellar-mass companion) despite its small photocentre orbit. Several DR3 astrometric planet candidates turned out to be brown dwarfs or stars (Class 1, Section 8), and in DR4 Ségransan et al. use joint fits with Gaia's own RVS velocities to measure flux ratios and expose a stellar triple whose outer companion mimics a circumbinary brown dwarf.

## Discussion questions

1. A colleague says: "the DR4 catalogue has 150,000 orbits and about 1% have planetary mass functions, so Gaia found 1,500 planets." What is wrong with this argument?
2. You set your threshold so that 1 star in 100 without a planet is flagged. Is the fraction of your candidates that are false alarms 1%? What else would you need to know?
3. Which impostor would you most worry about for an M-dwarf host, and which for an F star? Why?
4. Why are Gaia and RVs a particularly good match for each other, compared with, say, Gaia and transits?

## Readings

- **Main reading:** Sahlmann et al. 2026, *Gaia DR4: Astrometric orbit determination for exoplanet discovery* (A&A), Sections 3 and 4 (the pipeline, model selection and filters) and 5.3 (detection thresholds).
- Gaia Collaboration, Ségransan et al. 2026, *Gaia DR4: Exploring the brown-dwarf desert and the architectures of multiple systems*, Sections 1 to 3 (twin binaries and the strict selection). The rest is for Class 3.
- Stefansson et al. 2025, the RV confirmation of Gaia-4b (the joint-fit example).
- **Seminal:** Latham et al. 1989, *The unseen companion of HD 114762: a probable brown dwarf* (Nature 339, 38). Read it alongside [Kiefer et al. 2019](https://www.aanda.org/articles/aa/abs/2019/12/aa36942-19/aa36942-19.html) (A&A 632, L9), which used Gaia to show the companion is a star.
- **Optional:** Perryman et al. 2014 (ApJ 797, 14), the classic prediction of Gaia's planet yield and detection thresholds; Lammers & Winn 2026 for the updated DR4 prediction.
