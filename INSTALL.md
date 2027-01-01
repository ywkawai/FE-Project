# Installation Guide

## Requirements

The FE library requires the following software and libraries:
- Fortran compiler supporting Fortran 2008
- MPI library
- LAPACK
- NetCDF
- [SCALE library](https://scale.riken.jp)

Visualization scripts require a Python environment with several libraries, such as Xarray and netCDF4.
Matplotlib 3.8 or later is assumed.

### Tested environments

The code has been built successfully in the following environments:
- Ubuntu 24.04 LTS (GNU compiler)
  - GNU Fortran 13.3.0
  - GNU C++ 13.3.0 (for the experimental C++ version)
  - Open MPI 4.1.6
  - LAPACK 3.12.0
  - NetCDF 4.9.2
  - SCALE library 5.5.5
- Ubuntu 22.04 LTS (GNU compiler)
  - GNU Fortran 11.4.0
  - Open MPI 4.1.2
  - LAPACK 3.10.0
  - NetCDF 4.8.1
  - SCALE library 5.5.5
- Ubuntu 22.04 LTS (Intel oneAPI HPC Toolkit 2025.0)
  - Intel Fortran Compiler
  - Intel MPI Library
  - Intel oneAPI Math Kernel Library
  - NetCDF 4.8.0
  - SCALE library (develop version)
- Ubuntu 22.04 LTS (NVIDIA HPC SDK 26.1, for OpenACC/GPU execution)
  - NVIDIA Fortran compiler (nvfortran)
  - NVIDIA Performance Libraries (NVPL)
  - CUDA-aware Open MPI, or another MPI library compatible with nvfortran
  - NetCDF 4.8.1
  - SCALE library (develop version)
- macOS Tahoe
  - GNU Fortran 16.1.0
  - Open MPI 5.0.9
  - LAPACK 3.12.1
  - NetCDF 4.10.1
  - SCALE library (develop version)

The code has also been tested on Fugaku and Odyssey (Fujitsu compilers)
and on Miyabi-G (NVIDIA HPC SDK, GPU execution).

## Building the FE library

1. Set the environment variables.

   - `SCALE_FE_SYS`: the name of the system-dependent settings.
     Available settings are listed as `Makedef.*` files in the [sysdep](sysdep/) directory
     (e.g., `Linux64-gnu-ompi`, `Linux64-llvm-intel-impi`, `Linux64-nvidia`, `MacOSX-gnu-ompi`, `FUGAKU`, `Odyssey`, `Miyabi-g`).
     ```sh
     export SCALE_FE_SYS=MacOSX-gnu-ompi
     ```
   - `SCALE`: the directory containing the SCALE library.
     ```sh
     export SCALE=$HOME/workspace/scale-5.5.5
     ```
   - `NETCDF`: the directory containing the NetCDF library (if necessary).
     ```sh
     export NETCDF=/ap/netcdf4-fortran/4.7.3
     ```
   - `SCALE_DEVELOP`: set to `T` if a development version of the SCALE library is used.
     ```sh
     export SCALE_DEVELOP=T
     ```

   See [Compilation switches](#compilation-switches) for optional settings such as OpenMP and OpenACC.

2. Build the library in the FElib source directory.
   ```sh
   cd <rootdir>/FElib/src
   make
   ```

## Compiling and running sample programs

For example, for `sample/advect1d`:
```sh
cd <rootdir>/sample/advect1d
make
make run
```

## Compiling and running atmospheric models

To build the 3D nonhydrostatic atmospheric model (SCALE-DG) and run an idealized test case,
such as the density current case:
```sh
cd <rootdir>/model/atm_nonhydro3d/test/case/density_current
make
make run
```

To visualize the results with the Python scripts in the `visualize` directory, run:
```sh
make vis
```

## Compilation switches

The following switches are set as environment variables and are enabled only when the value is `T`:
```sh
export OPTION_NAME=T
```

- `SCALE_ENABLE_OPENMP`: enable thread parallelization with OpenMP
- `SCALE_ENABLE_OPENACC`: enable OpenACC directives for GPU execution in supported programs and components (experimental)
- `SCALE_ENABLE_PNETCDF`: use Parallel NetCDF, which is needed to aggregate the history or restart files into one file (the SCALE library must also be built with this switch)
- `SCALE_DEBUG`: build with debug options
- `SCALE_QUICKDEBUG`: build with optimization plus lightweight debug options (e.g., bounds checking)
- `SCALE_USE_AGGRESSIVEOPT`: add aggressive optimization options defined in the `Makedef` file
- `SCALE_IGNORE_SRCDEP`: ignore source dependencies during compilation
