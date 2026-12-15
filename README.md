# fstrack v.1.1

Finite strain and lattice preferred orientation (LPO) tracking in mantle
flow, plus tools to analyze elastic anisotropy tensors and to predict
seismic anisotropy, in particular shear wave splitting.

Thorsten Becker, thwbecker@post.harvard.edu

## Overview

The package has two parts.

**Flow tracking.** `fstrack` advects tracers in precomputed,
time-dependent or steady-state 3-D spherical mantle flow fields and
keeps track of finite strain along their paths. Optionally, it computes
LPO textures of olivine/enstatite aggregates with a modified version of
the D-Rex method of Kaminski & Ribe, and the resulting elastic stiffness
tensors. Velocities are read from GMT netCDF grd files or a native
binary format. This part needs GMT (version 6 by default, or 4) and HC
(see below).

**Anisotropy tools.** A set of programs to analyze elastic stiffness
tensors (e.g. decomposition into symmetry components, rotation,
conversion between formats), and to compute shear wave splitting
predictions for single tensors or layered models. This part includes
splitting codes by Vera Schulte-Pelkum (`src/single_layer`,
`src/multi_layer`, including the anisotropic reflectivity code
`anicake` and the synthetic seismogram code `spectoseis`) and Bill
Menke's cross-convolution routines (`src/menke_splitting`). These tools
do not need GMT, netCDF, or HC.

All programs print usage information when called with `-h`, or with no
or wrong arguments. For programs that read from stdin, try `-h`.

## Example applications

The approach and different parts of the code were used in, for
example:

- Wang, W. and Becker, T. W.: Upper mantle seismic anisotropy as a
  constraint for mantle flow and continental dynamics of the North
  American Plate. Earth Planet. Sci. Lett., 514, 143-155, 2019.
- Becker, T. W., Chevrot, S., Schulte-Pelkum, V., and Blackman, D. K.:
  Statistical properties of seismic anisotropy predicted by upper
  mantle geodynamic models. J. Geophys. Res.-Sol. Earth, 111, B08309,
  2006.
- Becker, T. W., Schulte-Pelkum, V., Blackman, D. K., Kellogg, J. B.,
  and O'Connell, R. J.: Mantle flow under the western United States
  from shear wave splitting. Earth Planet. Sci. Lett., 247, 235-251,
  2006.
- Becker, T. W., Kustowski, B., and Ekström, G.: Radial seismic
  anisotropy as a constraint for upper mantle rheology. Earth Planet.
  Sci. Lett., 267, 213-227, 2008.

If you use the package, please cite one of the relevant papers above, and those
for the contributed codes listed under "Credits".

## Repository layout

| Directory | Contents |
|---|---|
| `src/` | fstrack and anisotropy tool sources, main makefile |
| `src/eispack/` | EISPACK eigensystem routines, needed by everything else |
| `src/d-rex/` | modified D-Rex LPO routines |
| `src/single_layer/` | single layer splitting routines (Schulte-Pelkum) |
| `src/multi_layer/` | layered reflectivity (`anicake`), seismogram (`spectoseis`), and splitting routines |
| `src/menke_splitting/` | Menke cross-convolution splitting routines |
| `src/prem/` | PREM utilities |
| `src/dkb_plotpole/`, `src/donna_averaging/`, `src/sws_kernel/` | additional Fortran codes, not built by the makefiles |
| `scripts/` | shell and awk scripts, e.g. for splitting predictions; `scripts/processing_and_plotting/` has processing and plotting scripts |
| `data/tensors/` | example elastic stiffness tensors |
| `data/sw_sens/` | surface wave sensitivity kernels |
| `bin/` | created by the build, holds the programs in `bin/$ARCH/` (e.g. `bin/x86_64/`) |

Many of the scripts were written for a particular setup and refer to
paths such as `$HOME/progs/src/fstrack/`. They will likely need to be
adjusted before use.

## Installation

### Prerequisites

For all parts:

1. A C compiler and a Fortran compiler that handles F77 and F90 code.
2. LAPACK and BLAS libraries.
3. For `src/menke_splitting`: the TI-RPC library and headers (on
   Debian/Ubuntu, package `libtirpc-dev`), because the XDR routines are
   no longer part of glibc. `src/menke_splitting/makefile` expects the
   headers in `/usr/include/tirpc`; adjust `INCS` there if they are
   installed elsewhere.

Only for the flow tracker (`fstrack`, `extract_strain_field`, and the
debugging and testing programs built by `make really_all`):

4. GMT 6 (the default), or GMT 4. For GMT 6, the compiler and linker
   flags are taken from `gmt-config --cflags` and `gmt-config --libs`,
   so `gmt-config` has to be in the path (on Debian/Ubuntu, package
   `libgmt-dev`); only GMT's public API is used. GMT 4 is selected
   with `make GMT=4` and needs `GMT4HOME` and `NETCDFDIR`, see below.
5. HC, https://github.com/geodynamics/hc, which provides the ggrd grid
   interpolation library, compiled for the same GMT version (HC's
   `make` for GMT 6, `make GMT=4` for GMT 4), since the layout of the
   ggrd grid structure depends on it.

The makefile reads the locations from these environment variables:

| Variable | Meaning |
|---|---|
| `HC_HOME` | HC source directory, with `src/` and `objects/$ARCH/` |
| `GMT4HOME` | only for `make GMT=4`: base directory of the GMT 4 installation (with `include/` and `lib/`) |
| `NETCDFDIR` | only for `make GMT=4`: base directory of netCDF (with `include/` and `lib/`), e.g. `/usr` (HC's own makefile uses `NETCDFHOME` instead) |

With GMT 4, the programs need GMT 4's share directory at run time
(e.g. `GMT_SHAREDIR` set to the `share/` directory of the GMT 4
installation); GMT 6 finds its own.

### Compiler settings

The makefiles take compilers and flags from environment variables. In
addition, `src/machine_dependent.$ARCH` (e.g.
`src/machine_dependent.x86_64`), if present, is included and overrides
the environment for the variables set there; the version in this
repository sets `LDFLAGS` and `F90FLAGS`. Some F90 code needs the C
preprocessor (gfortran: `-x f95-cpp-input`, Intel: `-fpp`), and some
F77 code as well (gfortran: `-x f77-cpp-input`). The `.f` files in
`src/multi_layer/` are compiled with `F77FLAGS` rather than `FFLAGS`.

Example GNU setup:

```bash
export F77=gfortran
export F90=$F77
export CC=gcc
export LDFLAGS="-lm"
export CFLAGS="-O3 -Wall -DLINUX_SUBROUTINE_CONVENTION"
export CFLAGS_DEBUG="-g -Wall -DLINUX_SUBROUTINE_CONVENTION"
export FFLAGS="-O3 -Wall -x f77-cpp-input"
export FFLAGS_DEBUG="-g -Wall -x f77-cpp-input"
export F77FLAGS="-O3 -Wall"
export F90FLAGS="-O3 -Wall -x f95-cpp-input"
export F90FLAGS_DEBUG="-g -Wall -x f95-cpp-input"
export F_EXT_SOURCE_FLAG=-ffixed-line-length-132
export FTRN_LIB=-lgfortran
export MATHLIBS="-llapack -lblas"
```

Example Intel setup (from earlier versions of this README, not
re-tested recently):

```bash
export F77=ifort
export F90=$F77
export CC=icc
export LDFLAGS="-lm"
export CFLAGS="-O3 -DLINUX_SUBROUTINE_CONVENTION"
export CFLAGS_DEBUG="-g -DLINUX_SUBROUTINE_CONVENTION"
export FFLAGS="-O3 -fpp -nofor-main"
export FFLAGS_DEBUG="-g -fpp -nofor-main"
export F90FLAGS=$FFLAGS
export F90FLAGS_DEBUG=$FFLAGS_DEBUG
export F_EXT_SOURCE_FLAG=-extend_source
export FTRN_LIB="-lifcore"
export MATHLIBS="-mkl"
```

When gcc and gfortran are used together, they should be from the same
GCC version, else the linker may not find `libgfortran`.

### Building

In the top level directory:

```bash
make tools        # anisotropy and splitting tools only, no GMT/netCDF/HC needed
make              # everything, including the flow tracker fstrack
make really_all   # additionally debugging versions and test programs
```

All three first build the EISPACK and D-Rex libraries. Note that plain
`make` includes `fstrack` and therefore fails if GMT and HC are not
available. For GMT 4, add `GMT=4` (e.g. `make GMT=4 really_all`).
Programs are placed in `bin/$ARCH/`, D-Rex test programs in
`src/d-rex/bin/$ARCH/`. Running `make` again only rebuilds what has
changed.

The programs in `src/menke_splitting/` other than
`ah_cross_conv_spectoseis` are not built by the top level makefile.
They can be built individually, e.g. `make -C src/menke_splitting
ah_cross_conv_1`. `make really_all` in that directory also tries to
build programs that need the SAC libraries (`SACAUX`).

If argument lists of C functions in `src/` are changed, the prototypes
can be regenerated with `make -C src proto` (needs `cproto`).

### Runtime files

- Programs that use PREM read the model file whose name is compiled in
  via `PREM_MODEL_FILE`. `src/makefile` sets this to `src/prem.dat`,
  which is not part of this repository; the programs in `src/prem/` use
  `$HC_HOME/prem/prem.dat`. Check that the file exists where expected
  before using these programs.
- Programs that use surface wave sensitivity kernels look for them
  relative to `$HOME`, by default in
  `$HOME/progs/src/fstrack/data/sw_sens/PREMb/fsens` (`SW_SENS_FILE` in
  `src/filenames.h`). For `fstrack`, the location can be changed with
  the `-sws` option.

### Tested configuration

Tested in December 2026 with gcc/gfortran 13.3 and 14.2 on Ubuntu 24.04
(also with `gcc -std=gnu23`), GMT 6.5.0 and GMT 4.5.18, netCDF 4.9.2,
and the HC version on GitHub at that time. With these, the build
completes without compiler warnings at `-O2` and `-O3` with `-Wall`.
Other compilers and versions were not tested. In tests with synthetic
3-D velocity fields (backward and forward advection, strain
thresholds, ISA, Lyapunov exponents, `-er_diff`, D-Rex textures and
stiffness tensors, velocity statistics), the output files of the GMT 6
build were identical to those of the GMT 4 build and of the previous
GMT 4 only version.

## Programs

Brief descriptions, based on the programs' usage messages. Run a
program with `-h` for details.

### Flow tracking and strain (need GMT and HC)

| Program | Purpose |
|---|---|
| `fstrack` | advect tracers in 3-D spherical flow, track finite strain, optionally compute LPO (D-Rex) and stiffness tensors, ISA, Lyapunov exponents |
| `extract_strain_field` | read velocities and print the strain-rate matrix |
| `cFfromdiscreteG` | testing program: strain from a velocity gradient history by forward Euler integration |

### LPO and strain tools

| Program | Purpose |
|---|---|
| `calc_lpo_from_streamline` | compute LPO with D-Rex for velocity gradient histories read from stdin |
| `generate_vgm` | generate a synthetic velocity gradient matrix streamline |
| `average_tracers` | average strains in tracer output files over depth levels |
| `average_rphi_tracers` | average 2phi and 4phi Rayleigh wave anisotropy terms (needs sensitivity kernels) |
| `cvec2ellipsoid` | convert strain ellipsoids in eigenvector form into point clouds |
| `tracerl2cevec` | convert tracer strain output into Cartesian eigenvectors |
| `polvgm2cartvgm` | convert velocity gradient matrices from spherical to Cartesian coordinates |
| `calc_cornerflow` | corner flow test program (`make really_all`) |

### Tensor analysis

Tensors are mostly given in "sav" format: longitude, latitude, depth,
followed by the 21 upper triangle components of the 6x6 Voigt stiffness
matrix (see the comments in the source files for details).

| Program | Purpose |
|---|---|
| `sav2decompose` | decompose stiffness tensors into symmetry components |
| `sav2rotate`, `cijklrotate` | rotate tensors |
| `sav2cijkl`, `cijkl2sav`, `c6x6to81_dens` | convert between tensor formats |
| `sav2afactor` | 2phi and 4phi surface wave anisotropy terms for a given period (needs sensitivity kernels) |
| `sav2max_ani` | maximize anisotropy of tensors |
| `make_random_tensors` | tensor generation using random numbers (see the source for details) |
| `make_var_tensor` | create tensors from depth, temperature and angle variations read from stdin |
| `plot_kernel` | surface wave sensitivity kernel output |

### Shear wave splitting

| Program | Purpose |
|---|---|
| `sav2splitting` | splitting predictions for tensors, several output modes |
| `split_fit` | match a splitting observation with asthenosphere and lithosphere tensors |
| `fazi2splitstat` | splitting statistics from backazimuth, fast azimuth, and delay time data |
| `tensor_phase` | splitting parameters as a function of incidence for single tensors |
| `anicake` | anisotropic reflectivity response of a layer stack; input can be generated with `scripts/produce_splitting_layers.awk` |
| `spectoseis`, `spectoseis_stream` | synthetic seismograms from `anicake` output |
| `skssplit_xcorr`, `skssplit_xcorr_stream` | splitting measurement by cross-correlation |
| `ah_cross_conv_spectoseis` | Menke & Levin cross-convolution splitting for `spectoseis_stream` output |
| `ah_cross_conv_*`, `ah_est*pulse` | Menke & Levin cross-convolution routines for AH format data (built separately, see above) |

### PREM

| Program | Purpose |
|---|---|
| `readprem`, `readprem_z` | PREM values for radii or depths read from stdin |
| `premtable`, `premtable_z` | tables of PREM values |
| `prem_compute_gp` | gravity and pressure in PREM by numerical integration |

## Credits

Copyright for the contributed routines remains with the original
authors:

- D-Rex texture routines by Eduard Kaminski, Neil Ribe, Jules
  Browaeys, and Sebastien Chevrot, slightly modified to allow for 3-D
  and with some bug fixes. See Kaminski et al. (GJI, 157, 1, 2004) and
  Browaeys & Chevrot (GJI, 159, 667, 2004).
- Single and multi layer splitting routines by Vera Schulte-Pelkum. See
  Schulte-Pelkum & Blackman (GJI, 154, 166, 2003).
- Cross-convolution routines by Bill Menke (see
  `src/menke_splitting/README`).
- EISPACK eigensystem routines (see `src/eispack/README`).
- HC, used for the flow tracker: Becker, T. W., O'Neill, C., and
  Steinberger, B. (2009): HC, a global mantle circulation solver.
  https://github.com/geodynamics/hc

For the rest: (c) Thorsten Becker 2004 - 2026, thwbecker@post.harvard.edu.
See `COPYING` for the license.

Starting with the December 2026 revisions (updates for current
compilers, reorganization of the repository, and this documentation),
some of the coding was done with Claude (Anthropic).

## Status

Experimental.
