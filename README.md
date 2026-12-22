# GALIB: Librations of the Galilean satellites

Code and browser tool for

> Macrì, G. & Casotto, S. (2026). *Cassini states and librations of the Galilean satellites: A numerical approach in Euler angles.* Astronomy & Astrophysics.

The rotation of Io, Europa, Ganymede and Callisto is integrated in Euler angles as that of rigid triaxial bodies under the torques of Jupiter and the Sun, with the orbits of the JPL JUP365 ephemerides from 1600 to 2200. A differential correction based on the state transition matrix finds the initial conditions that suppress the free rotational modes, and a frequency analysis (NAFF) of the libration parameters ρ, ισ and τ gives Tables D.1–D.4 of the paper.

**[Open the libration explorer](https://giuliomacri.github.io/GALIB/)**: the libration series and their spectra, the spin axis and the orbit normal in the Laplace frame, the Cassini state at true scale or exaggerated, with a globe of each satellite oriented by the model, and the orientation of the pole (α, δ, W) at any date from 1600 to 2200, all computed in the browser. Angles are shown in µrad or arcsec, with the displacement on the surface in metres.

The integrated Euler angles and Tables D.1–D.4 are on Zenodo: [doi:10.5281/zenodo.21440076](https://doi.org/10.5281/zenodo.21440076).

## The paper in brief

<p align="center">
  <img src="images/galib_cassini_states.png" width="480" alt="Spin axis, orbit normal and Laplace pole in Cassini states I and II, with the obliquity, the inclination and the precession paths">
  <br>
  <em>Cassini states I and II (Fig. 2 of the paper).</em>
</p>

The spin axis **ω** of each satellite, its orbit normal **n** and the normal **p** of its Laplace plane stay nearly coplanar and precess together about **p**: this is a Cassini state. The four Galilean satellites are in Cassini state I, with **n** between **p** and **ω**. The obliquity ε is the angle between **n** and **ω**, the inclination i the angle between **n** and **p**.

<p align="center">
  <img src="images/galib_spectra.png" width="100%" alt="Amplitude spectra of the Euler angles of Io, Europa, Ganymede and Callisto, with the free frequencies marked by dashed lines">
  <br>
  <em>Spectra of the Euler angles φ, θ, ψ (Fig. 3 of the paper).</em>
</p>

The rotation is integrated with the full triaxial equations of motion in Euler angles. Started from the IAU rotation model, the integration excites the free modes (free precession, libration, nutation and wobble), seen as peaks at the free frequencies (dashed lines) in the faint spectra. For Io the free libration reaches about 8000 µrad, more than 50 times the forced libration at the orbital period. A differential correction based on the state transition matrix adjusts the six initial conditions, the Euler angles and their rates, until the free modes vanish; it converges in a few iterations. The solid spectra are the corrected solutions.

<p align="center">
  <img src="images/galib_librations.png" width="620" alt="Obliquity, inclination and libration parameters of the four satellites from 1600 to 2200">
  <br>
  <em>Obliquity ε (yellow), inclination i (green), θ′ = ι + ρ (red), ισ (blue) and τ (purple), with t in years from J2000 (Fig. 5 of the paper).</em>
</p>

The corrected solutions give the latitudinal librations ρ and ισ and the longitudinal libration τ from 1600 to 2200. A frequency analysis splits each into 40 periodic terms, identified with combinations of the orbital frequencies: these are Tables D.1–D.4 of the paper, which the browser page evaluates.

<p align="center">
  <img src="images/galib_spin_axis.png" width="100%" alt="Paths of the spin axis and of the orbit normal on the Laplace plane of each satellite from 1600 to 2200">
  <br>
  <em>Spin axis ω (blue) and orbit normal n (orange) projected on the Laplace plane from 1600 to 2200, radius in radians (Fig. 6 of the paper).</em>
</p>

Over the six centuries the spin axis and the orbit normal precess together about the Laplace pole, retrograde with respect to the orbital motion. The pole right ascension, declination and prime meridian (α, δ, W) follow from these angles in the form used by the IAU. They give a reference rotation model for a rigid satellite, to compare with the librations and obliquities that Juice and Europa Clipper will measure at Ganymede and Europa in the 2030s.

## Contents

| Path | What it is |
|---|---|
| `matlab/MAIN_TRIBITES.m` | Main script: differential correction, integration, libration parameters, frequency analysis, figures and LaTeX tables |
| `matlab/paper_config.m` | Run configuration of the paper (satellites, arc length, iterations, flags) |
| `matlab/TRIBITES_MATHEMATICA.m` | Equations of motion and variational equations, generated with Mathematica; builds `TRIBITES_MATHEMATICA.mat` on the first run |
| `matlab/Satellite.m` | Physical and orbital parameters of the four satellites and the SPICE kernels they use |
| `matlab/*_LP.tf` | SPICE frame kernels of the Laplace frames of the four satellites |
| `matlab/convert_to_csv.m` | Writes saved integrations (`X_<satellite>.mat`) in the CSV format of the Zenodo dataset |
| `images/` | Figures of the paper shown in this README |
| `docs/` | The browser page, served by GitHub Pages |
| `docs/tools/make_gui_data.py` | Builds `docs/data` from the Zenodo files and JUP365 |
| `docs/tools/make_textures.py` | Builds the surface maps in `docs/data/textures` from the USGS global mosaics |

## Requirements

- MATLAB with the Signal Processing, Optimization and Mapping toolboxes, and the Symbolic Math Toolbox for the first run only (to build `TRIBITES_MATHEMATICA.mat`).
- [MICE](https://naif.jpl.nasa.gov/naif/toolkit_MATLAB.html), the MATLAB toolkit of SPICE, on the MATLAB path.
- These SPICE kernels from the [NAIF generic kernels](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/), in `matlab/kernels/` or in the folder named by the environment variable `TRIBITES_KERNELS`:

| Kernel | Folder on the NAIF server | Content |
|---|---|---|
| `naif0012.tls` | `lsk/` | Leap seconds |
| `pck00011.tpc` | `pck/` | IAU rotation models and radii |
| `gm_de440.tpc` | `pck/` | GM values |
| `de440.bsp` | `spk/planets/` | Sun and planets (114 MB) |
| `jup365.bsp` | `spk/satellites/` | Jupiter and its satellites, 1600–2200 (1.1 GB) |

For the paper, these ephemerides were loaded through a JUICE mission meta-kernel together with `jup365.bsp`; the list above is the minimal set of generic kernels the code needs.

## Usage

```matlab
cd matlab
setenv('TRIBITES_KERNELS', '/path/to/kernels')   % only if the kernels are not in matlab/kernels
MAIN_TRIBITES
```

Edit `paper_config.m` to choose the satellites, the arc of the differential correction and the number of iterations. For each satellite the script

1. takes the initial conditions at J2000 (from the IAU rotation model, or from `ICJ2000` in `Satellite.m` when it is set) and corrects the six of them, Euler angles and rates, with the differential correction, on a 5-year arc with a 1-hour step, removing the free modes from the synthetic observations at each iteration;
2. integrates the corrected initial conditions from 1600 to 2200;
3. computes the mean elements and the libration parameters ρ, ισ and τ in the Laplace frame and, with `compute_lsfit = true`, fits them with NAFF and prints Tables D.1–D.4 in LaTeX;
4. exports the figures to `matlab/images/`.

## Browser page

The page in `docs/` evaluates, for the selected satellite and date,

- θ′ = ι + ρ, φ′ = Ω̄ + σ, ψ′ = ū + π − σ + τ from the 40 terms of each parameter in Tables D.1–D.4 and the mean elements Ω̄, ū, ι of the paper;
- the rotation to the ICRF through the Laplace frame (the matrices of `matlab/*_LP.tf`), and from it α = φ − 90°, δ = 90° − θ, W = ψ;
- the orbit normal from JUP365, sampled once a day (`docs/data/orbit_<satellite>.bin`);
- displacements on the surface as the angle times the radius of Table 1 of the paper (Io 1821.6 km, Europa 1565.0 km, Ganymede 2631.2 km, Callisto 2410.3 km);
- the globe of the Cassini panel, a USGS Voyager–Galileo global mosaic (`docs/data/textures`) oriented by θ′, φ′, ψ′. When the animation runs faster than one day per second it is drawn as at each passage through the ascending node (ū = 0), so that it turns only with the precession and the librations.

The tables print periods to five significant digits. That is enough near J2000, but the short-period terms drift out of phase over centuries (for Io, τ would be off by about 110 µrad RMS within ten years of J2000). The page therefore uses periods and phases refined against the integrated Euler angles, each kept within the last printed digit of the table, and a quadratic polynomial fitted to the same data. The tables on the page show the published values. RMS difference from the integrated Euler angles, in µrad:

| | Pole, ±10 yr | Pole, 1600–2200 | W, ±10 yr | W, 1600–2200 |
|---|---|---|---|---|
| Io | 3.8 | 16.3 | 6.0 | 27.3 |
| Europa | 3.0 | 15.5 | 5.9 | 19.3 |
| Ganymede | 16.2 | 56.7 | 26.3 | 99.1 |
| Callisto | 17.5 | 155.3 | 17.9 | 248.9 |

To open the page locally, serve the `docs` folder, for example with `python -m http.server -d docs`, and open http://localhost:8000. To rebuild its data (Python 3 with `numpy` and `spiceypy`):

```
python docs/tools/make_gui_data.py --zenodo path/to/zenodo/csv --jup365 path/to/jup365.bsp
```

The surface maps are the 1024 × 512 browse images of the USGS mosaics listed in `docs/tools/make_textures.py` (Python 3 with `numpy` and `Pillow`):

```
python docs/tools/make_textures.py IO.jpg EUROPA.jpg GANYMEDE.jpg CALLISTO.jpg
```

## Citation

```bibtex
@article{Macri2026,
  author  = {Macr{\`\i}, Giulio and Casotto, Stefano},
  title   = {Cassini states and librations of the {Galilean} satellites: A numerical approach in {Euler} angles},
  journal = {Astronomy \& Astrophysics},
  year    = {2026}
}

@dataset{Macri2026data,
  author = {Macr{\`\i}, Giulio and Casotto, Stefano},
  title  = {Data for ``Cassini states and librations of the {Galilean} satellites: A numerical approach in {Euler} angles''},
  year   = {2026},
  doi    = {10.5281/zenodo.21440076}
}
```

## License

The code is released under the MIT License (see `LICENSE`). The Zenodo dataset is released under CC-BY-4.0; the files in `docs/data` are derived from it, except the surface maps in `docs/data/textures`, which come from the global mosaics of the USGS Astrogeology Science Center (public domain).
