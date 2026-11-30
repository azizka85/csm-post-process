# CSM Post-Processing

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.txt)

**CSM Post-Processing** is a set of Python scripts for the analysis of the output of the [Caspian Sea Model (CSM)](https://github.com/azizka85/csm). The scripts read the VTK files written by the model, and external data where needed (coastal sea-level reports, ERA5 and the SZ-COMPAS reconstruction), and compute:

- vertical grid convergence of the idealised water-column runs;
- horizontal grid convergence of the Caspian Sea runs on nested grids;
- comparison of the modelled sea level with coastal gauge observations;
- daily diagnostics of a one-year simulation: volume conservation, kinetic energy, grid-scale noise and the validity of the model assumptions;
- comparison of the modelled near-surface currents with the SZ-COMPAS reconstruction, including the dependence of the current on the wind speed.

Each script is a stand-alone command-line program. Some scripts produce intermediate files that are the input of others; the [Workflows](#workflows) section gives the order.

## Project Structure

All scripts are in the [`src`](src/) folder.

### Model output

- [`vertical_convergence.py`](src/vertical_convergence.py): relative L2 error of the velocity profile, observed and apparent order of accuracy, grid convergence index and the largest Δz/ℓ of each grid, for one viscosity case per call.
- [`horizontal_convergence.py`](src/horizontal_convergence.py): differences between nested horizontal grids, apparent order of convergence and basin integrals relative to the finest grid.
- [`diagnostics_2003.py`](src/diagnostics_2003.py): daily diagnostics of the one-year simulation.

### Coastal sea level

- [`extract_zeta.py`](src/extract_zeta.py): hourly sea-surface elevation at the gauge cells.
- [`compare.py`](src/compare.py): comparison of the modelled sea level with the reported surge events and monthly sea-level ranges, with an optional inverse-barometer estimate.

### SZ-COMPAS comparison

- [`extract_szcompas_daily.py`](src/extract_szcompas_daily.py): extraction of one SZ-COMPAS record per day from the zipped NetCDF archives.
- [`davies_szcompas.py`](src/davies_szcompas.py): vector correlation, direction difference and speed ratio between the model and SZ-COMPAS, by region, level, day and season.
- [`current_wind_speed.py`](src/current_wind_speed.py): figure of the ratio of the near-surface current to the wind speed, with medians in wind-speed bins and power-law fits.

### Other files

- [`requirements.txt`](requirements.txt): Python packages required by the scripts.

## Getting Started

### Prerequisites

- [Python](https://www.python.org/downloads/) 3.9 or later, with `pip`.
- The output of the corresponding CSM simulations (see each workflow).

### Installation

Create a virtual environment in the root directory and install the packages listed in [`requirements.txt`](requirements.txt) (NumPy, netCDF4 and Matplotlib):

Windows:

```bat
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

Linux and macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

NumPy is needed by every script. netCDF4 is needed to read NetCDF files (`extract_szcompas_daily.py`, the `.nc` input of `davies_szcompas.py` and the pressure estimate of `compare.py`). Matplotlib is needed only for the figures; without it, the scripts still write their tables.

### Run

Each script writes its results to the current folder. The examples below run the scripts from the root directory, so the results appear there; to keep them apart, run a script from another folder with the path to it, for example `python ..\src\horizontal_convergence.py ...`.

Each script prints its usage when it is started without arguments or with wrong ones. The command examples below use the Windows line continuation `^`; on Linux and macOS, use `\` and forward slashes in the paths.

### Model output layout

The scripts read the VTK files written by CSM to its output folder:

| File | Content |
|---|---|
| `heights.vtk` | bathymetry of the grid (land cells have h = 0) and the longitude and latitude of the nodes |
| `surface/data.NNN.vtk` | surface fields of output NNN: elevation, surface and depth-mean currents, bed stress, 10 m wind |
| `volume/data.NNN.vtk` | three-dimensional currents of output NNN at the layer centres |

The output number NNN counts the output intervals from the start of the run; for example, with hourly output, `data.941.vtk` is written 941 h after the start.

## Workflows

### 1. Vertical grid convergence

**Model runs.** The idealised water-column case (uniform depth, horizontally uniform wind stress) on uniform grids of increasing resolution, on the 45-level surface-refined grid, and on a reference grid of 500 levels, with the volume output written at the evaluation time (for example output 300, t = 150 h with an output interval of 1800 s).

**Script.** One call per viscosity case:

```bat
python src\vertical_convergence.py --name "case 1" --mus 0.005 --mum 0.4 --ht 25 ^
    --ref  R1-500\data.300.vtk ^
    --grids R1-50\data.300.vtk R1-125\data.300.vtk R1-250\data.300.vtk ^
    --extra R1-45\data.300.vtk
```

| Option | Meaning |
|---|---|
| `--name` | label of the case in the output |
| `--mus`, `--mum`, `--ht` | viscosity at the surface, viscosity at depth `ht` and below (m² s⁻¹), and the depth `ht` (m, default 25); for constant viscosity give the same value to `--mus` and `--mum` |
| `--ref` | reference run (optional; without it only the apparent order and the grid convergence index are computed) |
| `--grids` | three or more uniform grids, in any order |
| `--extra` | non-uniform grids, reported with their error only (optional) |
| `--f`, `--h`, `--fs` | Coriolis parameter (default 1.2e-4 s⁻¹), depth (default 260 m), safety factor of the grid convergence index (default 1.25) |

**Output.** A summary on the screen, and one block of rows per call appended to `vertical_convergence.csv`: the L2 error of each grid (%), Δz₁/ℓ and the largest Δz_k/ℓ_k of each grid, the observed order from the two finest grids, the apparent order of Celik et al. (2008) and the grid convergence index of the finest grid.

### 2. Horizontal grid convergence

**Model runs.** The same Caspian Sea simulation on nested grids (52, 26, 13, 6.5 and 3.25 km), each with its own output folder, with hourly surface output. Every second node of a finer grid lies on the next coarser grid.

**Script.** One "spacing, heights file, surface file" triple per grid, from coarse to fine, all at the same output time:

```bat
python src\horizontal_convergence.py ^
    52000 "dx=52000\heights.vtk" "dx=52000\surface\data.941.vtk" ^
    26000 "dx=26000\heights.vtk" "dx=26000\surface\data.941.vtk" ^
    13000 "dx=13000\heights.vtk" "dx=13000\surface\data.941.vtk" ^
    6500  "dx=6500\heights.vtk"  "dx=6500\surface\data.941.vtk" ^
    3250  "dx=3250\heights.vtk"  "dx=3250\surface\data.941.vtk"
```

**Output.** `horizontal_convergence.csv`, with:

- the root-mean-square difference of the surface current, the depth-mean current and the elevation between successive grids at their shared sea points, relative to the finer grid (%);
- the apparent order of convergence of each triplet of grids;
- the basin integrals of each grid (kinetic energy, mean surface and depth-mean speeds, mean bed stress, standard deviation and largest absolute value of the elevation, sea area, volume, mean wind), in absolute values and relative to the finest grid.

To check the convergence at another time, run the script again with other output files (for example `data.984.vtk`).

### 3. Comparison with coastal gauges

This workflow has two steps: the elevation at the gauges is extracted from the model output, and then compared with the observations.

**Model run.** The Caspian Sea simulation for September–November 2025 on the 6.5 km grid, with hourly surface output (`data.NNN.vtk`, hour 0 = 1 September 2025, 00:00 UTC).

**Input files.** Four CSV files, prepared from the coastal sea-level reports and placed in the working folder:

| File | Columns | Content |
|---|---|---|
| `stations.csv` | `station, lat, lon, i, j, index, cell_depth_m, distance_km, cell_lon, cell_lat, note` | the gauges and the model sea cell used for each of them (`index` = position of the cell in the surface file) |
| `events.csv` | `station, start_local, end_local, obs_cm, wind_dir, wind_max_ms, from_m, to_m, flag` | reported rises (positive `obs_cm`) and falls (negative) of the sea level, with dates in local time (UTC+5) |
| `monthly_ranges.csv` | `station, month, max_cm, max_date, min_cm, min_date` | monthly highest and lowest sea level at each station |

The `flag` column of `events.csv` is empty for regular events and marks the events excluded from the main statistics: `spinup` (during the first days of the run), `station_far` (no sea cell near the gauge), and `repeated_values`, `date_conflict` or `inconsistent_with_monthly` (doubtful reports).

**Step 1: elevation at the gauges.**

```bat
python src\extract_zeta.py "run6500\surface" "run6500\heights.vtk" stations.csv
```

Output: `zeta_stations.csv`, one row per hour, with the time (UTC), the basin-mean and the largest absolute elevation, and the elevation at each station (cm).

**Step 2: comparison.** In the folder with `zeta_stations.csv`, `stations.csv`, `events.csv` and `monthly_ranges.csv`:

```bat
python src\compare.py
```

To add the inverse-barometer estimate of each event, give the ERA5 file that contains the mean sea-level pressure (`msl`):

```bat
python src\compare.py ecmwf_2025_09_11_n47_e56_s36_w46.nc
```

**Output.**

- `events_compared.csv`: for each event, the largest modelled change of the reported sign within the reported dates extended by 6 h on each side, the largest change of the opposite sign, whether the reported sign dominates in the model, the times of the modelled change and, optionally, the inverse-barometer estimate (cm);
- `ranges_compared.csv`: observed and modelled monthly ranges at each station;
- `surge_scatter.png`: modelled against observed changes;
- on the screen: bias, root-mean-square error, correlation and median ratio of the modelled to the observed changes, for the regular events and for all events except the spin-up and the distant station, and the same statistics for the monthly ranges.

### 4. Diagnostics of the one-year simulation

**Model run.** The Caspian Sea simulation for 2003 on the 6.5 km grid, with daily surface and volume output.

**Script.** The argument is the output folder that contains `heights.vtk`, `surface` and `volume`:

```bat
python src\diagnostics_2003.py "out\2003"
```

Reading the 365 volume files takes about 5–10 minutes. With `--surface-only`, the volume files are skipped (no kinetic-energy columns) and the script runs in about a minute.

**Output.**

- `daily_2003.csv`: one row per day with the basin-mean wind, the mean elevation and the relative change of the volume, the range of the elevation, the largest |ζ|/h and the percentage of cells with |ζ|/h > 0.1, the largest surface and depth-mean speeds, the median depth-mean speed in the deep basin (h > 200 m), at intermediate depths (50–200 m) and on the shelf (h ≤ 50 m), the median difference between the surface and depth-mean currents in the deep basin, the ratio of advection to the Coriolis acceleration (median and 95th percentile), the amplitude of the grid-scale (checkerboard) mode of the elevation and the depth-mean current (99th percentile and maximum), and the kinetic energy of each depth class and of its deviation from the depth mean (PJ);
- `table10_2003.csv`: the same columns for days 30, 60, …, 330 and 365.

### 5. Comparison with SZ-COMPAS

This workflow has three steps: the SZ-COMPAS records are extracted once, the model is compared with them, and the wind dependence is plotted.

**Data.** The model run of workflow 4, and the instantaneous SZ-COMPAS currents of 2003 (4-hourly records at the 1st, 4th and 8th σ-levels, that is at about 1, 7 and 15 m) as three zipped NetCDF files whose names contain `uv_at_<L>_m` (L = 1, 7, 15). The monthly-mean files (names containing `_mm`) are not used.

**Step 1: extraction of the daily records.** In a folder with at least about 15 GB of free space:

```bat
python src\extract_szcompas_daily.py "D:\SZ-COMPAS"
```

| Option | Meaning |
|---|---|
| `--keep-nc` | keep the unzipped NetCDF files (otherwise each is deleted after extraction) |
| `--every N` | record step: 6 = one record per day at 00:00 UTC (default), 1 = every 4 h |

Output, for each level L: `sz_daily_<L>m_u.npy`, `sz_daily_<L>m_v.npy` (cm s⁻¹, land = NaN, rows from south to north) and `sz_daily_<L>m_idx.npy` (record indices).

**Step 2: comparison.** `--run` is the 2003 output folder of workflow 4; `--sz` gives, for each level, the prefix of the files of step 1:

```bat
python src\davies_szcompas.py --run "out\2003" ^
    --sz 1:sz_daily_1m 7:sz_daily_7m 15:sz_daily_15m
```

By default, every day present in both the model output and the SZ-COMPAS files is compared. `--days` restricts the comparison to given days, for example `--days 30 60 90 120 150 180 210 240 270 300 330 365`. Instead of the prefix, each level can also be given as an unzipped `.nc` file or as an `.npz` file with the arrays `idx`, `u` and `v`.

On each day, the SZ-COMPAS currents at 00:00 UTC are averaged over 3 × 3 cells, interpolated bilinearly to the model grid, and compared with the model currents interpolated linearly in depth to the same levels and rotated to east–north components. The regions are the North Caspian shelf (h ≤ 10 m), the shelf (10–50 m), intermediate depths (50–200 m) and the deep basin (h > 200 m).

Output:

- `table11.csv`: for each region and level, the median, 10th and 90th percentiles, minimum and maximum of the vector correlation |c|, the median angle arg c (positive when the model current is anticlockwise of SZ-COMPAS) and the median speed ratio;
- `table11_seasons.csv`: the same by season (DJF, MAM, JJA, SON);
- `table11_instants.csv`: the values of every day, region and level, with the median speeds of both models;
- `figure11_points.csv`: for each day, the median wind speed on the North Caspian shelf and the ratio of the median 1 m current to it (%) for both models;
- `Figure11.png`, `Figure11.pdf`: a first plot of these points with power-law fits;
- on the screen: the summary table, the ratio of the median speed at 7 and 15 m to that at 1 m on the North Caspian shelf, and the fitted power laws.

**Step 3: current against wind speed.** In the folder with `figure11_points.csv`:

```bat
python src\current_wind_speed.py figure11_points.csv
```

Output: `Figure11.png` and `Figure11.pdf`, which replace the plot of step 2 with the daily points shown faintly, the medians and interquartile ranges in wind-speed bins, and the power laws fitted to all points; `figure11_bins.csv` with the bin statistics; and, on the screen, the power-law exponents with their 95% bootstrap confidence intervals.

## Contributing

Contributions are welcome. Please open an issue or a pull request.

## License

This project is licensed under the [MIT License](LICENSE.txt).
