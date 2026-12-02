# Class 1: material cut or moved in the December 2026 restructure

An instructor's note, so anything here can be added back later. The restructure put orbit physics first, started from 2D (Δα\*, Δδ) data, used the most intuitive fitting approach (least squares on physical parameters, then emcee), added the `harv` code for the search, and ended with real DR4 data.

## Moved to Appendix A (speeding up the fit)

- The Thiele-Innes linearisation: the design matrix, weighted linear least squares, and the 9 linear plus 3 non-linear parameter split. Previously the main fitting method in Part 3.
- The astrometric periodogram (Δχ² against period from linear solves). Previously Exercise 3.2.
- Analytic marginalisation of the linear parameters, and the formula for the marginal likelihood. Previously the basis of Part 4's 3-parameter emcee run.
- The inversion from Thiele-Innes constants to (a₀, i, ω, Ω).

## Moved to Appendix B (CCD measurements to per-transit data)

- Turning DR4 CCD-level epoch astrometry into one measurement per transit. It now follows the harv team's recipe (`used_by_agis_al`, weighted mean), and is tested on a mock DR4 table.
- The Sahlmann et al. (2026) pre-processing recipe (`ccd_proc_flags` 0 or 8192, 3-MAD clip, at least 5 CCDs per transit) is described in the notes' Appendix B as an alternative, but is no longer coded in the notebook.

## Cut from the notebook

- The 3-parameter Nelder-Mead fit over (log P, e, M_ref) with the linear part solved inside (old Exercise 3.3). Replaced by a 12-parameter multi-start least-squares fit.
- The 3-parameter emcee run on the marginal likelihood and `draw_linear` (old Part 4). Replaced by a 12-parameter emcee run in Part 2 and harv's sampler in Parts 4 and 5.
- The iterative solve of the full mass function (`true_mass_mjup`). Replaced by the M_p ≪ M★ formula, which students code, plus harv's `companion_mass`.
- Old Exercise 4.1 (RV semi-amplitude K and M_p sin i for the simulated planet). Partly kept as a question in Part 2e and as the HD 114762 exercise in Part 5.
- Old Exercise 4.3 (photocentre motion for a luminous companion). Kept as a wrap-up question; the physics stays in Section 7 of the notes.
- The `COLUMN_MAP` placeholder loader for the Gaia archive. Replaced by downloading per-transit DR4 data from the harv repository, plus a short, untested archive loader in Part 5c.
- The time parameterisation by mean anomaly at the reference epoch (as in the DR4 pipeline). The notebook now uses the time of periastron t_p, which is easier to picture; the notes mention the DR4 and harv choices in Appendix A.

## Cut from the lecture notes

Nothing was deleted outright. The old Sections 4 (astrometric model) and 5 (fitting) became Appendix A; the old pre-processing list in Section 3 moved to Appendix B; the old Section 7 (orbit to true mass) became part of Section 4. The sentence quoting tutorial accuracy ("recovers P to a few percent, i to about 5°, mass to about 30%") was removed because the numbers changed.
