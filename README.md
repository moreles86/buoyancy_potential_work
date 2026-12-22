# Buoyancy Potential Work

<a href="https://github.com/moreles86/buoyancy_potential_work"><img src="https://shields.io/github/v/release/moreles86/buoyancy_potential_work" alt="Release"></a>
<a href="https://github.com/moreles86/buoyancy_potential_work/blob/main/LICENSE"><img src="https://shields.io/github/license/moreles86/buoyancy_potential_work" alt="License"></a>
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14531829.svg)](https://doi.org/10.5281/zenodo.14531829)

This repository provides Python, MATLAB and R implementations of buoyancy potential work (WB) for ocean density profiles with uniform or irregular depth spacing.

## Installation

### Python

Version 0.1.1 requires Python 3.9 or later. To install the published package from PyPI, run

```bash
python -m pip install buoyancy-potential-work
```

### MATLAB

[![Download MATLAB toolbox (ZIP)](https://img.shields.io/badge/Download_MATLAB_toolbox-ZIP-0076A8?style=for-the-badge)](/downloads/bpw-matlab.zip)

The ZIP includes the toolbox, both MATLAB demos and their data. You can install it without Git or a GitHub account.

1. Click **Download MATLAB toolbox** above to open the ZIP file page on GitHub.
2. Click **Download raw file** (↓) in the upper right of the file view, then extract the ZIP to a folder you plan to keep.
3. In MATLAB, open **Home → Set Path → Add Folder**.
4. Select the extracted folder itself. It contains `+bpw`, `demo1.m` and `demo2.m`.
5. Click **Save** and **Close**.

#### GSW for Demo 2

[Demo 2](/demo/matlab/demo2.m) computes potential density and instrumental noise from the profile and requires the [TEOS-10 Gibbs SeaWater (GSW) Oceanographic Toolbox](https://www.teos-10.org/software.htm).

## Demos

Run each example from its language directory. Demo 1 uses Argo data. Both versions of Demo 2 read the same [synthetic profile](/demo/data/demo2.csv) at 45° N, 30° W.

| Language | Demo 1 | Demo 2 |
| --- | --- | --- |
| Python | [Buoyancy work and fixed-threshold MLD](/demo/python/demo1.ipynb) | [Noise-adapted MLD](/demo/python/demo2.ipynb) |
| MATLAB | [Buoyancy work and fixed-threshold MLD](/demo/matlab/demo1.m) | [Noise-adapted MLD](/demo/matlab/demo2.m) |
| R | [Buoyancy work](/demo/r/demo1.R) | |

## How to cite

> [!IMPORTANT]
> _If you calculate **buoyancy potential work** (`buoyancy_potential_work`) or estimate mixed layer depth using the **fixed density threshold** (`delta_rho`), please cite **Moreles et al. (2025)**._
>
> Moreles, E., Romero, E., Ramos-Musalem, K., and Tenorio-Fernandez, L.: The global ocean mixed layer depth derived from an energy approach based on buoyancy work, Ocean Sci., 21, 2019–2039, [https://doi.org/10.5194/os-21-2019-2025](https://doi.org/10.5194/os-21-2019-2025), 2025.
>
> _The manuscript describing **EBM Noise-Adapted** (`noise_adapted`) is currently under review at a scientific journal. In the meantime, please also cite **Moreles et al. (2025)** when using this method._

## Argo data acknowledgment
Argo data were collected and made freely available by the International Argo Program and the national programs that contribute to it. ([http://www.argo.ucsd.edu](http://www.argo.ucsd.edu), [http://argo.jcommops.org](http://argo.jcommops.org)). The Argo Program is part of the Global Ocean Observing System.

## License
  
<a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">  <img alt="GNU General Public License v3.0" style="border-width:0" src="https://www.gnu.org/graphics/gplv3-88x31.png" /></a><br />This work is licensed under the <a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">GNU General Public License v3.0</a>.
