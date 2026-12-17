# libEMMI_MGFD

`libEMMI_MGFD` is a 3D marine controlled-source electromagnetic (CSEM) modelling and inversion code based on a finite-integration frequency-domain solver with geometric multigrid (GMG) preconditioning/solution. The main executable supports:

- forward modelling (`mode=0`)
- electromagnetic inversion (`mode=1`)
- misfit/gradient evaluation only (`mode=2`)

The implementation is written in C99 (using complex arithmetic and MPI) so that different shots can be distributed across processes.

## Reference

Pengliang Yang and An Ping, "libEMMI MGFD: A program of marine controlled-source electromagnetic modelling and inversion using frequency-domain multigrid solver", *Computer Physics Communications* 305 (2024) 109327.
DOI: [10.1016/j.cpc.2024.109327](https://doi.org/10.1016/j.cpc.2024.109327)

## Repository Layout

- `src/`: core solver, inversion, and I/O code (`src/Makefile` builds `../bin/main`)
- `include/`: public headers for model, acquisition, and optimization structures
- `bin/`: compiled executable (`main`)
- `run_modelling/`: forward-modelling example and plotting scripts
- `run_inversion/`: inversion example and plotting scripts
- `run_layered/`: layered-model helper scripts
- `create_model3d/`: utilities for preparing simple 3D models
- `doc/`: paper-related notes and documentation sources
- `GUI/`: separate GUI prototype

## Requirements

- MPI C compiler and runtime, for example OpenMPI or MPICH (`mpicc`, `mpirun`)
- standard C math library
- optional: Python 3 for plotting and comparison scripts in the example folders

The build uses `mpicc` by default with `-O3 -g -Wall`.

## Build

Compile the main program from [`src/Makefile`](src/Makefile):

```bash
cd src
make
```

This creates [`bin/main`](bin/main). To remove objects and the executable:

```bash
make clean
```

## Running The Solver

The executable reads parameters from command-line `key=value` pairs. Parameter names are case-sensitive, and list-valued parameters are comma-separated:

```bash
mpirun -n <nproc> ../bin/main key=value key=value ...
```

### MPI And Shot Assignment

- Each MPI rank handles one shot/source (`nsrc=1` per rank).
- By default, rank `iproc` processes shot `iproc+1`. Therefore `nproc` must not exceed the number of sources in `fsrc`.
- An explicit `shots=` list can be provided; its length must equal `nproc`, and entries are 1-based source indices in `fsrc`.
- `reciprocity=1` swaps the source and receiver roles using the `fsrc`/`frec` tables.

Example:

```bash
# run shots 1, 3, and 5 on three ranks
mpirun -n 3 ../bin/main shots=1,3,5 ...
```

## Required Inputs

At minimum, the solver expects:

- a resistivity model for `rho11`, `rho22`, and `rho33` via `frho11=`, `frho22=`, `frho33=`
- source geometry file `fsrc=`
- receiver geometry file `frec=`
- source-receiver connection table `fsrcrec=`
- mesh and survey extents (`nx`, `ny`, `nz`, `dx`, `dy`, `dz`, `ox`, `oy`, `oz`)
- at least one frequency in `freqs=`
- for inversion (`mode=1`): a bathymetry file `fbathy=`

### Resistivity Model Format

`frho11`, `frho22`, and `frho33` are raw binary files of `float32` values with exactly `nx*ny*nz` samples each. The code reads them in C order as one value per cell, matching the internal array layout `rho[i3][i2][i1]` with `i1` varying fastest.

For isotropic runs, point all three parameters to the same file.

### Acquisition File Formats

The example files in [`run_modelling/`](run_modelling) and [`run_inversion/`](run_inversion) show the expected ASCII layout. The first line of each file is treated as a header and skipped.

`sources.txt` (`fsrc`):

```text
x y z azimuth dip isrc
```

`receivers.txt` (`frec`):

```text
x y z azimuth dip irec
```

`src_rec_table.txt` (`fsrcrec`):

```text
isrc irec
```

Coordinates are in meters. `azimuth` and `dip` are in degrees and describe source/receiver orientation. Source and receiver indices in the connection table are 1-based.

The domain parameters must be consistent with the acquisition extent:

```text
x1max - x1min = nx * dx
x2max - x2min = ny * dy
x3max - x3min = nz * dz
```

where `x1min/x1max`, `x2min/x2max`, and `x3min/x3max` default to the model domain unless overridden.

## Parameter Reference

The code accepts many runtime parameters. The most commonly used ones are grouped below.

### General And Output

- `mode`: `0` modelling, `1` inversion, `2` misfit/gradient evaluation
- `verb`: `1` verbose output, `0` silent (default: `1` on rank 0, `0` on other ranks)
- `freqs`: comma-separated frequencies in Hz
- `chsrc`: active source channels, for example `Ex`, `Ey`, `Ez` (default `Ex`)
- `chrec`: active receiver channels, for example `Ex,Ey,Hx,Hy` (default `Ex`)
- `reciprocity`: `0` normal source/receiver assignment, `1` common-receiver/reciprocal mode (default `0`)
- `icheck`: `1` compute and dump full 3D fields when supported by the driver (default `0`)

### Model And Grid

- `nx,ny,nz`: number of cells in the input uniform model
- `dx,dy,dz`: input cell sizes in meters
- `ox,oy,oz`: model origin in meters (default `oz=0`)
- `n1,n2,n3`: multigrid mesh dimensions (default `128` each)
- `d1min,d2min,d3min`: minimum cell sizes for stretched GMG grids (defaults `100`, `100`, `20`)
- `lextend`: padding distance on each side for the extended input model (default `50000` m)
- `nb`: number of padding/air layers above each grid face (default `10`)
- `rho_air`: air resistivity in ohm-m (default `1e8`)

### Acquisition Controls

- `fsrc`, `frec`, `fsrcrec`: source, receiver, and connection-table file names
- `x1min,x1max,x2min,x2max,x3min,x3max`: survey bounds (default to model bounds)
- `nsubsrc`,`nsubrec`: subsource/subreceiver discretization counts (default `1`)
- `lensrc`,`lenrec`: source/receiver antenna lengths in meters (defaults `275` and `8`)
- `shots`: optional explicit 1-based list of source indices, one per MPI rank

### Multigrid Solver

- `cycleopt`: `1` V-cycle, `2` F-cycle (default), `3` W-cycle
- `ncycle`: maximum number of multigrid cycles (default `30`)
- `v1`,`v2`: number of pre- and post-smoothing sweeps (default `1` each)
- `tol`: relative residual tolerance (default `1e-6`)
- `isemicoarsen`: `1` semi-coarsening with line relaxation, `0` full coarsening with point relaxation (default `1`)

### Inversion And Optimization

- `niter`: maximum number of optimization iterations (default `30`)
- `nls`: maximum line-search trials per iteration (default `5`)
- `npair`: l-BFGS memory length (default `5`)
- `c1`,`c2`: Armijo/Wolfe line-search constants (defaults `1e-4`, `0.9`)
- `alpha`: initial step length (default `1.0`)
- `bound`: `1` enable bounds, `0` disable (default `0`)
- `method`: `0` l-BFGS, `1` Gauss-Newton/CG (default `0`; `method=1` is currently rejected because the Hessian-vector product is not implemented; see limitations below)
- `ncg`: CG iteration count for the Gauss-Newton method (default `5`)
- `preco`: preconditioning mode: `0` none, `1` pseudo-Hessian/depth preconditioner, `2` depth weighting, `3` triangle smoothing (default `1`)
- `npar`: number of inverted parameter fields (default `2`)
- `idxpar`: comma-separated parameter identifiers; `1` updates `rho11` (and mirrors to `rho22` in the forward map), `2` updates `rho33`
- `minpar`,`maxpar`: comma-separated lower/upper bounds in physical resistivity when `bound=1`

### Inversion Data, Noise, And Regularization

- `fbathy`: raw binary `float32` bathymetry file of size `nx*ny`
- `addnoise`: `1` add Gaussian noise to observed data, `0` not (default `1`)
- `amp_perc`: relative amplitude uncertainty (default `0.03`)
- `delta_phi`: azimuth uncertainty in radians (default `0`)
- `delta_theta`: dip uncertainty in radians (default `0`)
- `noisefloorE`,`noisefloorH`: absolute E/H noise floors (defaults `1e-15`, `1e-13`)
- `dsmute`,`drmute`: source/receiver gradient muting radii in meters (defaults `800`, `200`)
- `gamma1`: Tikhonov regularization weight (default `10`)
- `gamma2`: total-variation regularization weight (default `0`)
- `r1,r2,r3`: triangle-smoothing radii for preconditioning (defaults `3`, `3`, `1`)
- `repeat`: number of triangle-smoothing repetitions (default `1`)

Additional modelling and inversion logic is implemented in [`src/emf_init_free.c`](src/emf_init_free.c), [`src/acq_init_free.c`](src/acq_init_free.c), [`src/do_modelling.c`](src/do_modelling.c), and [`src/do_fwi.c`](src/do_fwi.c).

## Output Files

### Forward Modelling (`mode=0`)

Data are written as ASCII files named `emf_XXXX.txt`, where `XXXX` is the 1-based shot index assigned to the rank:

```text
emf_0001.txt
emf_0002.txt
...
```

Each file contains a header line followed by:

```text
iTx  iRx  chrec  frequency/Hz  Real{E/H}  Imag{E/H}
```

With `icheck=1`, full-field binary volumes `Ex.bin`, `Ey.bin`, `Ez.bin`, `Hx.bin`, `Hy.bin`, and `Hz.bin` are also written when the `verb` flag is active (by default only rank 0). Each file contains `nfreq*nx*ny*nz` `float32` complex values ordered as `[frequency][z][y][x]`.

### Inversion (`mode=1`) And Gradient Mode (`mode=2`)

Inversion reads observed data from shot-based ASCII files named `emf_XXXX.txt` (same layout as forward-modelling output). Typical generated files include:

- `obs_XXXX.txt`: observed data including added noise
- `syn_XXXX.txt`: synthetic predicted data
- `rmse_XXXX.txt`: per-shot, per-channel, per-frequency residual summaries
- `rmse_misfit.txt`, `iterate.txt`: iteration history when `verb=1`
- `gradient_dat_Rv`, `gradient_dat_Rh`: data-gradient binary files in `float32`
- `gradient_tikhonov_Rv`, `gradient_tikhonov_Rh`: Tikhonov-gradient components when `gamma1>0`
- `gradient_tv_Rv`, `gradient_tv_Rh`: TV-gradient components when `gamma2>0`
- `Rh_iteration_XX`, `Rv_iteration_XX`: binary resistivity snapshots at each iteration

For `mode=2`, the code evaluates the initial misfit and gradient once and writes any active gradient/regularization outputs without running the optimization loop.

## Forward-Modelling Example

[`run_modelling/run.sh`](run_modelling/run.sh) is the simplest starting point:

```bash
cd run_modelling
bash run.sh
```

The script configures a small test setup, runs `mpirun -n 1 ../bin/main ...`, and writes `emf_0001.txt`.

### Layered-Model Benchmark Note

When comparing this example with a 1D semi-analytical code such as `empymod`, make the layered-model interfaces consistent with the finite-volume grid. The bundled model generator assigns resistivity from cell-center depths with `dz=40 m`; therefore the intended `1500 m` interface falls at a cell center, and the gridded `100 ohm-m` layer effectively starts at the `1480 m` cell boundary. For this bundled example, use `empymod` depths `[0, 1000, 1480, 1600]` to match the generated `frho` model. More generally, choose benchmark layer depths that lie on cell boundaries, or adjust the analytical reference to the grid-effective interface depths. (Figure 6 of the CPC publication is not correct because the grid interface was placed at `1500 m` instead of `1480 m`.)

## Inversion Example

[`run_inversion/run.sh`](run_inversion/run.sh) demonstrates a multi-shot inversion:

```bash
cd run_inversion
bash run.sh
```

The bundled directory includes observed data `emf_XXXX.txt`, initial/true resistivity files (`frho_init`, `frho`), and bathymetry (`fbathy`). The script runs 25 MPI ranks with 25 sources, 3 frequencies, and 2 inverted parameters.

Important inversion inputs are listed in the parameter reference above. In particular:

- `fbathy=` must match the model grid and place the source in the water column.
- `npar=2` with `idxpar=1,2` inverts `rho11` (mirrored to `rho22`) and `rho33`.
- When `bound=1`, `minpar` and `maxpar` give physical resistivity bounds for cells below bathymetry; cells above bathymetry remain fixed.

### Reproducing An Observation/Inversion Test

To regenerate synthetic observations from a truth model, run forward modelling with the truth resistivities and then run inversion with the initial model. Note that both forward modelling and inversion write/read `emf_XXXX.txt` in the working directory, so preserve or rename observed files between runs:

1. Generate observed data into a separate run directory using `mode=0` with `frho11=frho`, `frho22=frho`, `frho33=frho`.
2. Copy the generated `emf_XXXX.txt` files into the inversion working directory (or use a separate run directory).
3. Run `mode=1` with `frho11=frho_init`, `frho22=frho_init`, `frho33=frho_init`.

## Implementation Notes And Known Limitations

### Robustness Notes

The source has been hardened in several places that previously could overflow buffers, read out of bounds, leak memory, or fail silently:

- `src/acq_init_free.c`: source/receiver geometry arrays grow dynamically instead of using fixed `5000`-element stack buffers. Acquisition files are checked for malformed lines, missing files, empty tables, out-of-range source/receiver indices, and invalid `shots=` assignments (including reciprocity mode).
- `src/read_write_data.c`: observed-data parsing validates `irec` as 1-based and within `[1, nrec]`, bounds channel-name reads, rejects malformed lines, and checks output files. Shot-based filenames use safe formatting for shot indices beyond four digits.
- `src/do_modelling.c` and `src/fg_fwi.c`: shot-based output filenames use bounded formatting and checked file opens.
- `src/gmg.c`: the line Gauss-Seidel y stencil clamps to `n2` instead of `n1`; `n1,n2,n3 >= 2` is enforced during EMF initialization.
- `src/emf_init_free.c`: channel-name strings owned by `chsrc`/`chrec` are freed together with their pointer arrays.
- `src/precondition.c` and `src/fg_fwi.c`: zero-gradient safeguards avoid `0/0` and `inf` scaling when the gradient or preconditioned gradient vanishes.
- `src/find_index.c`, `src/create_nugrid.c`, `src/cstd.c`, `src/frannor.c`, and `src/triangle_smoothing.c`: boundary clamping, bounded nonlinear iteration with bisection fallback, checked array-size multiplications/allocation failures, parser file-open checks and token-table sizing, and warning-clean helper code were added.

### Remaining Limitations

- `src/fg_fwi.c`: `Hv_fwi` (Gauss-Newton Hessian-vector product) is not implemented. Setting `method=1` fails immediately with a clear error message instead of running a no-op CG solve; use the default l-BFGS method (`method=0`).
- `src/gmg.c`: `gmg_apply` rebuilds and frees coarse GMG levels inside every multigrid cycle, and `gauss_seidel`/line-relaxation routines allocate temporary matrices on every smoothing call. This is a major avoidable runtime and allocation hotspot for large grids.
- `src/fg_fwi.c` and `src/opt.c`: gradient/optimization routines repeatedly allocate large frequency/grid workspaces per iteration and copy/shift l-BFGS history arrays; reusing workspace and using a ring buffer would reduce memory churn.

### Performance Tips

- Start with `verb=0` or redirect logs on large runs; verbose progress/output can dominate I/O for many frequencies/iterations.
- Prefer `isemicoarsen=1` with `cycleopt=2` (the defaults) unless the problem is known to need full coarsening.
- The full-field dump (`icheck=1`) stores six complex volumes of size `nfreq*nx*ny*nz`, which can be very large; enable it only for diagnostics.
- Run one MPI rank per shot and size the job to the number of shots to process.

## Acknowledgements

Pengliang Yang acknowledges Dieter Werthmüller for sustained feedback during the development of the multigrid CSEM code and for the related `emg3d` ecosystem used for comparison.

## Contact

Pengliang Yang
Email: `ypl.2100@gmail.com`
