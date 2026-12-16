# mHM v6: Build and run <!--! {#v6_getting_started} -->

<!--! [TOC] -->

The v6 implementation runs independent domains through Input, MPR, meteo, mHM,
mLM, and mRM containers. Each domain owns its exchange and component state.
The execution entrypoint is `app/driver.F90`.

For the architecture and a practical workflow for extending components, see the
[v6 developer guide](v6-development-guide.md).

The CLI delegates to `run_forward` in `mo_mhm_runner`. Fortran callers can import it
with `use mo_mhm_runner, only: run_forward`. Its `main_file`, `para_file`, `out_file`,
and `cwd` arguments are optional, defaulting to `mhm.nml`, `parameters.nml`,
`outputs.nml`, and `.`. These defaults are defined in `mo_common_constants` and
shared with the CLI. Callers configure logging; `cwd` resolves relative paths
without changing the process working directory.

Run the commands below from the repository root.

## Build

Requirements: CMake 3.18+, a Fortran and C compiler, NetCDF support, and FORCES.
CMake uses a local `forces/` checkout when available; otherwise it downloads the
version selected in `version_forces.txt`.

```bash
cmake -S . -B debug -DCMAKE_BUILD_TYPE=Debug -DMHM_BUILD_TESTING=ON
cmake --build debug --parallel 4
ctest --test-dir debug --output-on-failure
```

pFUnit is optional for configuration, but required to run the `.pf` unit tests.
The standalone regression and failure-path tests run without pFUnit.

For a release build:

```bash
cmake -S . -B release -DCMAKE_BUILD_TYPE=Release
cmake --build release --parallel 4
cmake --install release --prefix ./install
```

The executable is `debug/app/mhm` or `release/app/mhm`, installed as `bin/mhm`.
Enable OpenMP with `-DMHM_WITH_OpenMP=ON`. MPI execution is currently unavailable.
Use `-DMHM_BUILD_DRIVER=OFF` for a library-only build.

## Run and validate

The [example domains](example-domains.md) describe the Moselle and Sava
catchments, their data, and their default simulation periods.

```bash
./debug/app/mhm examples/domain_01
./debug/app/mhm examples/domain_02
./debug/app/mhm examples/
./debug/app/mhm -n combine.nml examples/
./debug/app/mhm -n test_nml/mrm_minimal.nml \
  -p test_nml/mhm_parameter_v6_routing.nml -o mhm-output-template.nml
bash CI-scripts/run_v6_namelists.sh --log-dir logs_v6 ./debug/app/mhm
```

The positional directory is the run root for relative configuration, input,
output, and restart paths. Default files within it are `mhm.nml`,
`parameters.nml`, and `outputs.nml`. Use `mhm --help` for CLI options.

The curated smoke runner stages inputs in fresh run directories under its log
directory. CTest similarly uses separate build-tree run directories.

## Configuration and Python

`nml-schemas/*.yml` and `nml-config.toml` define the namelist interfaces.
Generated modules, templates, and reference documentation are updated with:

```bash
python -m pip install 'nml-tools==0.6.0'
nml-tools generate --config nml-config.toml
nml-tools check --config nml-config.toml --diff
```

GitLab installs nml-tools using `required-version` from `nml-config.toml` and runs
the generated-file check as an independent `code-analysis` job. All-optional output groups
may be omitted from an existing output file; omitted groups use the same defaults
as empty groups. Configured output paths still determine which streams are active.

The [namelist reference](nml/namelists.md) documents configuration, parameter,
and output settings. For HTML/PDF generation and GitLab/Read the Docs publishing,
see the [documentation workflow](documentation-guide.md). Developer validation
and [coverage reports](v6-development-guide.md#coverage-reports) are described
in the developer guide.

The Python package provides `mhm.run_forward`, `mhm.__version__`, `mhm.f_version`,
and `mhm.download_examples`. Its `mhm` console script and `python -m mhm` use the
same forward runner and default paths as the native driver. Use `mhm-download`
or `python -m mhm.download` to retrieve example domains; automatic downloads try
GitHub first and then UFZ GitLab. Stepwise model-control bindings and calibration
interfaces will be implemented against the v6 architecture later.
See [Python package guidance](../pybind/README.md).

mHM is distributed under LGPLv3+; see `LICENSE.md`, `COPYING`,
`COPYING.LESSER`, and `AUTHORS`.

## Soil horizons and layered output

The soil-depth namelist still specifies layer **bottoms** in millimetres. NetCDF
restart and output coordinates now specify layer **tops**, with bounds,
`units="mm"`, and `positive="down"`. In fixed-depth mode (`soil_db_mode=1`), all
interfaces are fixed. In mode 0, the terminal bound repeats the final layer top.
For example, layer tops `[0, 200, 500]` have vertices `[0, 200, 500, 500]`.
This is an **mHM-specific convention**: coincident final bounds indicate that mHM
does not provide the spatially variable bottom depth. They do not imply zero
physical thickness. Generic CF applications may interpret this marker as a zero-sized
cell, so these bounds must not be used to calculate bottom-layer thickness or volume.
The coordinate's `comment` explains the convention. No boundary-provenance attribute
or L1 `soil_depth` field is written. Capacities and root fractions continue to use
soil-specific depths. Both neutron formulations continue to exclude the last layer.

Existing v6 restarts with bottom-referenced coordinates are read through their
bounds. In mode 0, old nominal terminal depths are normalized to the repeated final
top; old `bottom_boundary_type` attributes are accepted and checked against the
configured soil mode. Layer counts and internal interfaces must match; fixed-depth
terminal bounds must also match. Mode-1 COSMIC restarts with invalid L3 must be regenerated.

The following outputs now share a `z` dimension rather than numbering variables:

| Previous names | Current field | Meaning |
| --- | --- | --- |
| `SWC_L01`, `SWC_L02`, … | `SWC` | Soil water storage [mm] |
| `SM_L01`, `SM_L02`, … | `SM` | Relative saturation [1] |
| `soil_infil_L01`, … | `soil_infil` | Accumulated infiltration [mm] |
| `aET_L01`, … | `aET_soil` | Accumulated soil evapotranspiration [mm] |

Select layer 1 with `SWC.isel(z=0)` in xarray, for example. CDL dimension order is
`(time,z,y,x)` or `(time,z,lat,lon)`, including `z=1` for one-layer models. Total
`aET`, `SM_Lall`, and other ordinary fields keep their horizontal dimensions.
Output switches, time bounds, precision, compression, state averaging, flux sums,
and pervious-area factors are unchanged.

## MPI land simulation with Zarr

Use the matching FORCES checkout with `mo_zarr`. CMake does not select
that checkout automatically on the default mHM dependency pin. Use a
Fortran 2018 compiler, NetCDF-C, OpenMPI with `mpi_f08` and CMake.

```sh
export MHM_BUILD_FORCES_PATH=/absolute/path/to/FORCES
cmake -S . -B build-wild -DMHM_BUILD_DRIVER=ON -DMHM_WITH_MPI=ON \
  -DMHM_WITH_OpenMP=ON -DMHM_WITH_ZARR=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-wild --parallel 4
```

The scripts under `examples/mpi_zarr` need NumPy, SciPy, xarray, netCDF4,
Zarr 3, Shapely 2.1 or later, pyproj, fsspec, aiohttp and requests. Configure
the ECMWF CDS key locally in `~/.cdsapirc` or `CDSAPI_KEY`. The fetcher
uses the ECMWF ARCO catalogue and two fixed ECMWF stores. Only the August
1984 time selection is materialized. Physical remote chunks can span a
longer period. The source subset is kept separately for repeatable offline
preparation. Choose new paths for every generated case and output store.

```sh
python examples/mpi_zarr/fetch_august.py ../august.nc
python examples/mpi_zarr/prepare.py ../august.nc ../moselle
OMP_NUM_THREADS=1 build-wild/app/mhm ../moselle/nc
OMP_NUM_THREADS=1 mpiexec -n 4 build-wild/app/mhm ../moselle/zarr
python examples/mpi_zarr/validate.py ../moselle/nc/output/mhm_output.nc \
  ../moselle/zarr/output/mhm_output.zarr
python examples/mpi_zarr/benchmark.py build-wild/app/mhm ../moselle ../measurements
python examples/mpi_zarr/benchmark.py build-wild/app/mhm ../moselle ../hourly \
  --cases CF --frequency 1
```

The generated namelists disable routing, lakes and restart I/O. They set
`hydro=500`, `time_step=1`, `chunking=-1`, `pet=1` and route precipitation
and daily temperature statistics to their respective files. The interval
from 1 August 00 UTC to 31 August 23 UTC has 743 hourly steps. The first
precipitation interval ends at 01 UTC. All 744 temperature samples enter
the daily statistics. The default `output_frequency=0` covers the whole
period in one record. For hourly results use `output_frequency=1` in both
output namelists. Daily output would omit the last 23 hours under the
existing complete-period rule.

For a 24 km hydrological grid, pass `--hydro 24000` to `prepare.py`.
This retains 500 m inputs and selects 48 by 48 input tiles. Each tile covers
one hydrological cell. The default 500 m case keeps 32 by 32 tiles.

The supported MPI case has one domain with matching L0 and L2 grids
and masks. A coarser L1 grid must be derived from L0, with whole L1 cells
in every input tile and no external runoff or separate hydro mask.
Use projected square cells, NetCDF static fields, Zarr forcing and
Zarr model output. Use a shared filesystem that supports directory stores.
The input store needs an integer `tile_cells(tile_y,tile_x)` array holding
the number of active cells per spatial chunk. Do not configure flow
direction, shared log files, distributed restarts or routing for this case.
The number of ranks must fit the nonempty tiles. Serial NetCDF builds keep
the existing default options.
