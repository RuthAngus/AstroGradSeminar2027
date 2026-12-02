# AstroGradSeminar2027
Notebooks and code for the 2027 Columbia Astronomy Graduate Seminar Class

## Running the notebooks

Every notebook runs in Google Colab, so there is nothing to install. Click a notebook's **Open in Colab** badge below, then choose **File > Save a copy in Drive** before you start editing, so you work on your own copy.

The first cell of each notebook installs any packages Colab doesn't ship with. To run locally instead: `pip install -r requirements.txt` (the `harv` package needs Python 3.12 or later).

## Introduction

| Class | Lecture notes | Notebook | Topic |
| --- | --- | --- | --- |
| 1 | [Notes](intro/class1_lecture_notes.md) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/intro/class1_state_of_the_field.ipynb) [`class1_state_of_the_field.ipynb`](intro/class1_state_of_the_field.ipynb) | Where are the Earths? Plot the known planets from the NASA Exoplanet Archive, code each detection method's limit, and see where the five surveys can reach; then a Bayesian refresher on fitting models to data (χ², intrinsic scatter, a hand-written Metropolis sampler, emcee, Δχ²), following Hogg, Bovy & Lang (2010) |

## Gaia DR4 module

| Class | Lecture notes | Notebook | Topic |
| --- | --- | --- | --- |
| 1 | [Notes](gaia/class1_lecture_notes.md) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/gaia/class1_astrometric_orbits.ipynb) [`class1_astrometric_orbits.ipynb`](gaia/class1_astrometric_orbits.ipynb) | Weighing a planet with Gaia astrometry: Keplerian orbits on the sky, fitting a star's 2D positions, Gaia's 1D along-scan data, a planet search with `harv`, and a search of real DR4 data for Gaia-4b's true mass |
