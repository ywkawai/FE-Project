# FElib C++ implementation (experimental)

This directory holds an experimental C++17 port of FElib. The library is
`libScaleFECoreCpp`, with OpenACC for GPUs. **The Fortran FElib
(`FElib/src`) is still the reference implementation**, and the models and
samples in the top directory do not use the C++ code, except
`model/atm_nonhydro3d_cpp`, the C++ version of the regional and global atmospheric model.
The C++ API may change without notice.

This document is for co-developers and experienced users. It describes the
layout, how to build and test, and the conventions of the C++ code.

## What is ported

| Fortran (`FElib/src/`) | C++ (`FElib/src_cpp/`) | Status |
|---|---|---|
| `common/` | `common/` | Sparse matrices (CSR/ELL), polynomials, part of linear algebra, Runge-Kutta time integrators, constants, coordinate conversions of the cubed sphere, Coriolis parameter, time steps of the model components, uniform random numbers |
| `element/` | `element/` | Line, quadrilateral and hexahedral elements; element operations (tensor-product and general 3D); modal filters |
| `mesh/` | `mesh/` | 1D line domain, 2D rectangular domain, 3D box domain (with boundary information and topography and terrain-following vertical coordinate), 2D/3D cubed sphere (shallow atmosphere; with topography) |
| `data/` | `data/` | Mesh fields (1D/2D/3D); halo exchange (1D, rectangular, box, 2D/3D cubed sphere with horizontal vectors and tensors; GPU-aware MPI) |
| `file/` | `file/` | History output (1D/2D/3D, through the SCALE FILE_HISTORY), monitor, netCDF files of mesh fields and restart files (through the SCALE FILE), also on the cubed sphere, and optionally aggregated into one file with PnetCDF (`FILE_HISTORY_AGGREGATE`, and `IN_AGGREGATE`/`OUT_AGGREGATE` in `PARAM_RESTART`), numerical error analysis (1D/2D/3D) |
| `fluid_dyn_solver/` | `fluid_dyn_solver/` | Regional and global (cubed sphere, shallow atmosphere) nonhydrostatic dynamical cores (HEVE and HEVI, `rhot` form): tendencies, vertically implicit solver, boundary conditions, modal filter, hydrostatic base states, a driver, also without the dynamics (`EQS_TYPE = NONE`: only the tendencies of the physics); advection of tracers, passive or with mass, with a limiter; numerical diffusion (regional only) |
| `model_framework/` | `model_framework/` | Redesigned, not ported as it is: `VarSet` owns the variables of a component (for `ModelVarManager`). There are no base classes of components and processes. The time steps of a component are in `common/scale_time_manager` |
| `turbulence/` | `turbulence/` | Sub-grid scale turbulence: DNS (constant coefficients) and Smagorinsky on the regional domain, and Smagorinsky on the cubed sphere (shallow atmosphere), with the modal filter of the coefficients. Not ported: the quasi-global filters |
| `bl_turbulence/` | `bl_turbulence/` | The vertical eddy viscosity and diffusivity of the MYNN Level 2 closure, and the tendencies by the vertical diffusion (implicit; without the delta form) |
| `surface/` | `surface/` | Regional and global surface fluxes of the momentum, the sensible and latent heat and the water vapor: constant fluxes (`CONST`, of the SCALE library) and constant bulk coefficients (`SIMPLE`, also for the input on 2D meshes), with the tendencies due to them (in the model in Fortran) |
| (SCALE library) | `atmosphere/` | Moist thermodynamics at a node, used in the kernels: saturation vapor pressure, latent heat of vaporization, specific heats of the moist air |
| `cloud/` | `cloud/` | The negative fixer of the tracers, the sedimentation of the hydrometeors, and the tendencies of the cloud microphysics (`KESSLER` and `TOMITA08`: the phase changes and the terminal velocities by the SCALE library called through the C binding, also on GPUs) and macrophysics (`LSCOND`: the large-scale condensation, whose cloud water is removed at once). Not ported: `SUNDQVIST` and the evaporation of the precipitation in the macrophysics |
| `radiation/` | `radiation/` | Simplified radiation (gray, and two longwave bands and one shortwave band), the idealized insolation (constant, annual mean, Frierson et al. 2006; the orbit by the SCALE library) and the heating |
| other physics | — | Not ported |

Some functions of the SCALE library are called from C++ through C bindings
(`bind(C)` wrappers in `FElib/src/common/scale_cbind_scalelib.F90`,
`FElib/src/file/scale_cbind_file{,_history,_monitor}.F90`,
`FElib/src/cloud/microphysics/scale_cbind_atm_phy_mp.F90` and
`FElib/src/radiation/scale_cbind_atmos_solarins.F90`, which are part of
`libScaleFECore`). These functions are the setup of MPI and the I/O, the log,
the profiler (PROF), constants, the registration of tracers and of the water
vapor, the calendar, the orbit for the insolation, the time manager, the history
output, the monitor and the netCDF files (SCALE FILE). The configuration file is shared with the Fortran code: C++ reads its
own namelist groups with `common/scale_namelist`.

## Layout

```
FElib/src_cpp/          the library
  utility/              View, DualArray (host/device arrays), ParallelFor (OpenACC / OpenMP)
  common/ element/ mesh/ data/ file/ fluid_dyn_solver/ model_framework/
                        follow the directories of FElib/src
  atmosphere/           moist thermodynamics (formulas of the SCALE library)
  bl_turbulence/ cloud/ radiation/ surface/ turbulence/
                        physics
  felib/                umbrella headers for programs: common, mesh_1d/2d/3d,
                        meshfield, meshfield_comm, file, model_framework
FElib/test_cpp/
  unit/<dir>/<module>/  unit tests (C++ only, no Fortran needed)
  cbind/                tests of the C bindings (with SCALE and FElib Fortran)
  compare/              numerical comparisons with the Fortran version
  bench/                performance comparisons with the Fortran version
FElib/sample_cpp/
  advect1d/ advect2d/ advect3d/
                        C++ versions of sample/advect1d, 2d, 3d (history output, numerical errors)
  advect2dGlobal/ advect3dGlobal/
                        C++ versions of sample/advect2dGlobal, 3dGlobal (cubed sphere, history output)
  auxiliary/            helpers shared by the samples
  tools/                nccompare (netCDF files), numerrcompare (LOG_NUMERROR.peall)
model/atm_nonhydro3d_cpp/
                        C++ version of the model model/atm_nonhydro3d, regional and global
                        (scale-dg_cpp_init, scale-dg_cpp; dynamics of the atmosphere
                        with passive tracers and water, and the cloud
                        microphysics, the radiation, the surface fluxes, the turbulence and the
                        boundary layer)
  src/                  the model; user/user_base.hpp: the interface of the user part
  test/case/            test cases, each with its user part (user.cpp)
  test/unit/            unit tests of the model (make && make run in each directory)
```

## Requirements and supported systems

- A C++17 compiler (`CXX`) and MPI. With OpenACC, nvc++ (NVIDIA HPC SDK).
- BLAS/LAPACK (`SCALE_MATHLIB_LIBS`).
- The SCALE library and FElib (Fortran) are needed for the C bindings, the
  file I/O, the comparison tests and the samples. The library and its unit
  tests need neither.

The C++ settings (`CXX`, `CXXFLAGS_*`, `CXX_RUNTIME_LIBS`,
`LDFLAGS_CXXMAIN`) are only defined in two Makedef files:

| `SCALE_FE_SYS` | Compiler | Tested on |
|---|---|---|
| `Linux64-gnu-ompi` | GCC + Open MPI (OpenMP optional) | Wisteria/BDEC-01 login node (CPU) |
| `Aquarius` | NVIDIA HPC SDK (nvc++, OpenACC) | Wisteria/BDEC-01 Aquarius (A100) |

On other systems, add these variables to `sysdep/Makedef.<system>`, using the
two files above as examples. The Fortran build does not need them.

## Build

```sh
export SCALE_FE_SYS=Linux64-gnu-ompi     # or Aquarius (with SCALE_ENABLE_OPENACC=T)
make -C FElib/src                         # FElib (Fortran): needed by cbind/compare/samples
make -C FElib/src_cpp build install       # -> lib/libScaleFECoreCpp.a
```

`SCALE_DEBUG=T` builds the debug version (`libScaleFECoreCpp_debug.a`, with
bounds checks of the views: `-DFELIB_BOUNDS_CHECK`).

## Tests

Run these in `FElib/src_cpp`:

```sh
make -j6 test        # build the library and run every unit test (FElib/test_cpp/unit)
make test_cbind      # C binding tests (needs FElib Fortran and SCALE)
make test_compare    # comparisons with the Fortran version (same inputs, same outputs)
make test_compare TEST_FULL=T    # also all the combinations of the file comparisons (before a release or after changing file/)
make bench_build     # build the benchmarks (run them with `make -C <dir> run`)
```

`TEST_RUN_JOBS=N` runs N tests at the same time (default: 1); each test uses up to 24 MPI processes. The
output and the result of each test are written in `.libs/test_logs`.

The MPI unit tests run with a few processes. With OpenACC, run the tests on
a GPU node (for example in a batch job).

`compare/numdiff` and `compare/turbulence` are for the CPU only: the Fortran numerical
diffusion and sub-grid scale turbulence schemes have no OpenACC directives, and the tests
stop in the halo exchange when they are built with OpenACC. On the GPU, compare the C++
results with those on the CPU instead.

## Samples

```sh
cd FElib/sample_cpp/advect1d     # also advect2d, advect3d, advect2dGlobal, advect3dGlobal
make && make run     # test.conf is the same as that of sample/advect1d
make compare         # compare history.pe000000.nc and LOG_NUMERROR.peall with
                     # those of ../../../sample/advect1d (run with the same test.conf)
```

## Model

```sh
make build-model-atm3d-cpp       # in the top directory: FElib, the C++ library and the model
                                 # (not included in `make all`)

cd model/atm_nonhydro3d_cpp/test/case/inertia_gravity_wave
make && make run     # build with user.cpp, then run scale-dg_cpp_init and scale-dg_cpp
                     # with init.conf and run.conf (4 processes), the files of
                     # model/atm_nonhydro3d/test/case/inertia_gravity_wave
make compare         # compare the init, topography, restart and history files with those of
                     # scale-dg in that directory (run with the same files)
```

The other test cases are `rising_thermal_bubble/dry` (8 processes), `rising_thermal_bubble/moist_mp_kessler`
and `moist_mp_tomita08` (10 processes; with the cloud microphysics and the Smagorinsky scheme), `baroclinic_wave`
(8 processes; HEVI), `density_current` (4 processes; with the numerical diffusion),
`sound_wave` (1 process) and `isentropic_vortex` (4 processes), both without gravity,
`radiation` (1 process; the radiative equilibrium of the air at rest, with `EQS_TYPE = 'NONE'`),
`boundary_layer` (1 process; the vertical mixing of the wind and the water vapor, with `EQS_TYPE = 'NONE'`),
`coupling/atm_ocn` (1 process; the radiation over a slab ocean, with `EQS_TYPE = 'NONE'`),
`tracer_advection` (4 processes; a passive tracer in a prescribed wind),
`Kelvin_Helmholtz_wave` (8 processes; with the Smagorinsky scheme),
`RB_convection` (16 processes; with the heat fluxes at the bottom and the top, given by `user.cpp`, and the
Smagorinsky scheme) and the three of
`mountain_wave` (`linear_hydrostatic_case`: 4 processes, `linear_nonhydrostatic_case` and
`Schaer_case`: 8 processes; one `user.cpp` for the three). In `mountain_wave`,
`scale-dg_cpp_init` also makes the topography file (`PARAM_MKTOPO`).

The cases `*_global` are those of the global mode (`ATMOS_MESH_TYPE = 'GLOBAL'`):
`sound_wave_global`, `inertia_gravity_wave_global`, `mountain_wave_global` and
`tracer_advection_global` (6 processes, one for each panel of the cubed sphere), and
`baroclinic_wave_global` and `equatorial_wave_global` (24 processes), `Held_Suarez_1994`, `Menou_Rauscher_2009` and
`moist_Held_Suarez_TJ2016` (with the surface fluxes, the large-scale condensation and a boundary layer mixing) in
`Earth_like_atm/dyncore_test` (24 processes), and `Heng_et_al_2011` (a tidally locked planet) in
`tidally_locked_planet_atm/dyncore_test` (24 processes). `Nprc` in the configuration files must be the number of processes.

The random numbers in the initial state of `Kelvin_Helmholtz_wave` differ from those of Fortran. To
compare the two, set `RANDOM_U = 0` in both `init.conf`, or use the same initial data.

A test case adds tracers by registering them to the SCALE library in
`UserBase::RegisterTracers` (see `tracer_advection/user.cpp`). `ATMOS_USE_QV = .true.` in `PARAM_ATMOS`
adds the water vapor QV, which changes the specific heats and the pressure of the air. `ATMOS_PHY_MP_DO = .true.`
adds the tracers of the cloud microphysics `MP_TYPE` in `PARAM_ATMOS_PHY_MP` (`KESSLER` or `TOMITA08`), and
`ATMOS_PHY_MAC_DO = .true.` those of the cloud macrophysics `MAC_TYPE` in `PARAM_ATMOS_PHY_MAC` (`LSCOND`,
without `evap_precip = .true.`), in both `init.conf` and `run.conf`. Only one of the two can be used. The surface
fluxes of the precipitation (`PREC`, `RAIN`, `MP_SFLX_RAIN`, `MAC_SFLX_RAIN`, ...) are negative for rain, as in Fortran. Choose `ntmax_sedimentation` so that the rain falls not more than about half the node spacing in
each of the steps.

`ATMOS_PHY_RD_DO = .true.` (with `ATMOS_PHY_SF_DO = .true.`, which gives the surface temperature) adds the simplified
radiation: `RD_TYPE = 'SIMPLE'` in `PARAM_ATMOS_PHY_RD`, the scheme in `PARAM_ATMOS_PHY_RD_DGM_SIMPLE` and the insolation in
`PARAM_ATMOS_SOLARINS_SIMPLE`. The surface albedo is 0 unless `UserBase::SetupVars` sets it (`AtmosPhySfc::SfcAlb`).

`ATMOS_PHY_BL_DO = .true.` adds the turbulence of the planetary boundary layer: `BL_TYPE = 'MYNN_LEVEL2'` in
`PARAM_ATMOS_PHY_BL` (`C_IP`: the penalty of the vertical diffusion) and the mixing length in
`PARAM_ATMOS_PHY_BL_DGM_MYNN_LV2`. The diffusion is implicit over `TIME_DT` of the group. Its history items `TKE`, `NU`
and `KH` have the same names as those of `ATMOS_PHY_TB_DO`, as in Fortran.

The tracer advection is always explicit, and the diffusion by its stabilization term has the speed of sound (with HEVI,
only in the horizontal direction), so `TINTEG_TYPE_TRACER` needs to be stable for `TIME_DT`. With HEVE, use the same scheme as
`TINTEG_TYPE` (the default of both is `ERK_SSP_10s4o_2N`): one of fewer stages, such as `ERK_SSP_3s3o`, can be unstable
for the same `TIME_DT`, and with QV the whole model then fails. With HEVI, give an `IMEX_*` scheme for `TINTEG_TYPE`
and an explicit one for `TINTEG_TYPE_TRACER`, such as `ERK_SSP_4s3o`.

The C++ and Fortran results agree to rounding, not always bit for bit:
gfortran vectorizes `exp`, `sin` and `pow` with libmvec, which rounds
differently (in the inertia gravity wave, relative differences of 1e-7 after 700 s).

## Conventions

- **Indices are 0-based.** This applies to arrays, node maps (`VMapM`/`VMapP`)
  and IDs. Arrays are column-major as in Fortran: in `A(i, j)`, the first
  index varies fastest.
- **Memory.** `utility::DualArray` holds a host copy and a device copy, which
  are synchronized explicitly (`UpdateDevice`/`UpdateHost`). Kernels take
  trivially copyable `View`s of device memory. Objects expose them through
  `DeviceData()`.
- **Kernels.** Kernels are lambdas run by `utility::ParallelFor`. They are
  asynchronous on the device, so call `utility::Fence()` before reading the
  results on the host. Capture by value (`[=]`). Small accessor lambdas
  that capture by reference and only read values (such as
  `[&](std::size_t n) { return qe[n]; }`, passed to element operators) are
  used in kernels and are checked against Fortran on the GPU. However, inside a
  kernel, do not call a lambda that captures by reference from another lambda
  that captures by reference. nvc++ (OpenACC) has miscompiled this two-level
  form, twice: an accessor lambda that called a face-flux lambda defined in
  the same kernel (see `FElib/sample_cpp/advect1d/advect1d_kernel.cpp`), and
  accessor lambdas passed on to the lambdas of partial sums (now
  `TensorProd3DOp::DivFortranGpuOrder`, written with pointers and loops).
  Compute such values into local arrays first, or pass pointers. We have not
  found the exact conditions of this miscompilation.
- **Ownership.** Construction does the work of the Fortran `Init` (and
  `Generate` for the meshes), and destruction does the work of `Final`.
- **Results.** On the CPU, results are meant to match the Fortran version bit
  for bit where the order of the operations allows it. The `compare` tests
  check this.

## Known limitations

- On the cubed sphere, only the shallow atmosphere is supported, and horizontal vectors and tensors
  are exchanged only with a halo of one element.
- The Fortran 1D history output (which the C++ code calls) supports only one
  process.
- Of the dynamical cores, only HEVE and HEVI in the `rhot` form are ported, not the `etot` and split
  forms. The global shallow water model is not ported. The numerical diffusion is not supported
  in the global mode.
- With topography, the regional cores are compared with the Fortran version only in short runs of
  the mountain wave cases (HEVE: up to 960 s, HEVI: 12 s). The baroclinic wave
  (HEVI) is compared for the first 2 hours. The global cases are compared for up to 1 hour
  (`baroclinic_wave_global`: 6 hours without topography, `Held_Suarez_1994`: 2 hours,
  `moist_Held_Suarez_TJ2016`: 20 minutes, `tracer_advection_global`: 12 days). The climate of the two Held-Suarez
  cases has not been checked.
- On GPUs, the halo exchange between several GPUs has not been tested.
- Of the physics, only the surface fluxes (`ATMOS_PHY_SF_DO`), the cloud microphysics (`ATMOS_PHY_MP_DO`, `KESSLER`
  and `TOMITA08`), the cloud macrophysics (`ATMOS_PHY_MAC_DO`, `LSCOND`), the simplified
  radiation (`ATMOS_PHY_RD_DO`), the boundary layer (`ATMOS_PHY_BL_DO`,
  `MYNN_LEVEL2`) and the turbulence
  (`ATMOS_PHY_TB_DO`; in the global mode, `TB_TYPE` must be `SMAGORINSKY_GLOBAL`) are supported. No
  test case uses the turbulence in the global mode; it is compared with the
  Fortran version for 10 minutes of a baroclinic wave. No test case uses the radiation or the boundary layer
  in the global mode; they are compared for 1 day of `moist_Held_Suarez_TJ2016` with both of them, `LSCOND` and the
  surface process, without the forcing of the case (`USER_do = .false.`, coarse mesh).
- The slab ocean (`PARAM_OCEAN`) needs the surface process, the radiation and QV of the atmosphere, and the same
  horizontal mesh as the atmosphere; other settings stop with an error. As in the Fortran version, the energy of the
  precipitation is not given to the ocean, and the fluxes are those of constant bulk coefficients. No test case uses
  the ocean in the global mode; it is compared for 1 day with the radiation, the boundary layer, `LSCOND` and the surface
  process.
- If all the tracers are passive and coupled with the dynamical core with the limiter on, the negative
  values are removed in a different way from Fortran (which always uses the negative fixer of the
  cloud processes), but the results agree to rounding (`tracer_advection`).
- Only `Linux64-gnu-ompi` and `Aquarius` have C++ settings in their Makedef.
