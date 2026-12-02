# AstroGradSeminar2027
Notebooks and code for the 2027 Columbia Astronomy Graduate Seminar Class

## Running the notebooks

Every notebook runs in Google Colab, so there is nothing to install. Click a notebook's **Open in Colab** badge below, then choose **File > Save a copy in Drive** before you start editing, so you work on your own copy.

The first cell of each notebook installs any packages Colab doesn't ship with. To run locally instead: `pip install -r requirements.txt` (the `harv` package needs Python 3.12 or later).

## Gaia DR4 module

| Class | Lecture notes | Notebook | Topic |
| --- | --- | --- | --- |
| 1 | [Notes](gaia/class1_lecture_notes.md) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/gaia/class1_astrometric_orbits.ipynb) [`class1_astrometric_orbits.ipynb`](gaia/class1_astrometric_orbits.ipynb) | Weighing a planet with Gaia astrometry: Keplerian orbits on the sky, fitting a star's 2D positions, Gaia's 1D along-scan data, a planet search with `harv`, and a search of real DR4 data for Gaia-4b's true mass |
| 2 | [Notes](gaia/class2_lecture_notes.md) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RuthAngus/AstroGradSeminar2027/blob/main/gaia/class2_searching_gaia.ipynb) [`class2_searching_gaia.ipynb`](gaia/class2_searching_gaia.ipynb) | Is it really a planet? Detection thresholds from stars with nothing there, a blind search of mock targets with planted impostors, unmasking HD 114762 b, and confirming Gaia-4b with a joint astrometry and RV fit |
