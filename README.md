# FE-Project

## What is this project?
[FE-Project](https://ywkawai.github.io/FE-Project_web/) develops a library for fluid simulations
using the discontinuous Galerkin method (DGM).
We also provide sample programs and an atmospheric model for meteorological simulations (SCALE-DG).

### Examples of simulation results from SCALE-DG

![A simulation of density current](https://github.com/ywkawai/FE-project/wiki/gallery/atm_nonhydro2d/density_current/density_current.gif)

![A simulation of idealized baroclinic instability](https://github.com/ywkawai/FE-project/wiki/gallery/atm_nonhydro3d/baroc_wave/BarocWave.gif)

For more animations, see the [FE-project gallery](https://www.youtube.com/channel/UCO17OQtKHwkkQwmHD9y9mQg/featured) channel on YouTube.

## Models with FE library
### Nonhydrostatic atmospheric model
- Regional and global models (SCALE-DG)
  - Coupled with physical parameterizations
    - Turbulence: Smagorinsky-Lilly-type SGS model, MYNN level 2.0 boundary layer scheme
    - Cloud microphysics: Kessler-type warm rain scheme, 6-class single-moment bulk scheme (Tomita, 2008), large-scale condensation
    - Cloud macrophysics: Sundqvist-type cloud scheme (experimental)
    - Cumulus convection: moist convective adjustment
    - Radiation: simplified (gray / two-band) radiation schemes for idealized experiments
    - Surface: simplified bulk surface flux, slab ocean or fixed SST
  - Various idealized test cases
- Simple 2D model (dynamical core only)

### Shallow water model
- Global shallow water model on a cubed-sphere mesh

## Simple samples for an introduction to DGM
### 1D problems
- Linear advection equation
  - Various profiles of the advected quantity
  - Eigenvalue analysis
- Linear advection-diffusion equation

### 2D problems
- Linear advection equation in a rectangular domain
  - Various profiles of the advected quantity and flow
- Linear advection equation in a cubed-sphere domain
- Poisson equation in a rectangular domain with a multigrid method
- Poisson equation in a cubed-sphere domain with a multigrid method

### 3D problems
- Linear advection equation in a cubic domain
  - Various profiles of the advected quantity
- Linear advection equation in a cubed-sphere domain
- Euler equations in a cubic domain
  - Sound wave propagation test with HEVI time integration schemes
- Poisson equation in a cubic domain with a multigrid method
- Poisson equation in a cubed-sphere domain with a multigrid method

## C++ version (experimental)
An experimental C++17 version of the FE library and SCALE-DG, which also runs on GPUs with OpenACC, is under development.
It supports only a part of the functions of the Fortran version.
See [FElib/src_cpp/README.md](FElib/src_cpp/README.md) for details.

## Building the FE library and models
See [INSTALL.md](INSTALL.md).


## Contributors
- Yuta Kawai
- Xuanzhengbo Ren
- Seiya Nishizawa
- Hirofumi Tomita

## Acknowledgements
This project is supported by
[Developing strategies for coupling high-order dynamical core and physics processes considering future high-resolution atmospheric simulations](https://kaken.nii.ac.jp/ja/grant/KAKENHI-PROJECT-25K17471/) (MEXT KAKENHI Grant Number 25K17471; FY2025-),
[Generative AI Spec-Driven Breakthrough of SCALE Modeling](https://spec-to-science.riken.jp/en/index.html) (MEXT Next-Generation Computational Science Global Reach & Innovation Program; Grant Number JPMXP1920260210; FY2026-),
JICA and JST SATREPS (Grant Number JPMJSA2109; FY2021-),
and the Foundation for Computational Science (FOCUS) Establishing Supercomputing Center of Excellence.
The project was also supported by
[Moonshot Goal 8: Realization of a society safe from the threat of extreme winds and rains by controlling and modifying the weather by 2050](https://www.jst.go.jp/moonshot/program/goal8/) ([Development of an atmospheric simulation model for probability estimation for local atmospheric phenomena](https://moonshot8-modeldev.riken.jp); FY2022-FY2024),
[the Transformative Research Areas B: DNA Climate Science](https://dna-climate.org/) (MEXT KAKENHI Grant Number JP20H05731; FY2020-FY2023),
and JST AIP Grant Number JPMJCR19U2.

Model development and validation experiments were performed on the supercomputers Oakbridge-CX and Wisteria at the University of Tokyo and Fugaku at RIKEN (Project IDs: ra000005, hp200271, hp230278).

## General references
- Kawai, Y. and H. Tomita, 2025: Development of a high-order global dynamical core using the discontinuous Galerkin method for an atmospheric large-eddy simulation (LES) and proposal of test cases: SCALE-DG v0.8.0. *Geosci. Model Dev.*, **18**, 725–762, https://doi.org/10.5194/gmd-18-725-2025.
- Kawai, Y. and H. Tomita, 2023: Numerical accuracy necessary for large-eddy simulation of planetary boundary layer turbulence using the discontinuous Galerkin method. *Mon. Wea. Rev.*, **151**, 1479–1508, https://doi.org/10.1175/MWR-D-22-0245.1.
