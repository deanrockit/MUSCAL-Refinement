# MUSCAL: Refinement Weights and Weighted Velocity-Model Merging

This repository provides a focused demonstration of two operations in the MUSCAL framework:

1. **Generate a two-dimensional (2D) refinement weight** from station-level changes in ground-motion error.
2. **Merge one candidate 3D velocity model into a background model**, optionally applying that refinement weight to the geometric blending weight.

**Scope:** This package assumes that the combined station-level error metric, **xi (ξ)**, has already been calculated. The example grid resolution and domain are intended for demonstration, not necessarily for production model generation.

## Example application

The example incorporates the velocity model of **Lin et al. (2010)** into **CANVAS (Doody et al., 2023)** in northern California (NorCal). The first stage compares station-level ξ for the CANVAS reference and the model containing the Lin–Thurber candidate update. The second stage uses the resulting 2D refinement weights to control how much of that candidate update is retained in the merged 3D model.

For the methodological background, including the rationale for the merging and refinement parameters, see **Yeh et al. (2026), MUSCAL manuscript (preprint)**. Consult the manuscript for the authoritative methodological description; this README explains the demonstration scripts and their inputs.

## Requirements

- Python 3
- NumPy (`numpy`)
- pandas (`pandas`)
- SciPy (`scipy`)
- scikit-learn (`scikit-learn`), for `sklearn.neighbors.KDTree`
- xarray (`xarray`)
- NetCDF support, such as `netcdf4`
- PyGMT (`pygmt`) **and its underlying GMT installation**
- `tcsh`, to run the provided shell scripts

A Conda environment is recommended, particularly for installing GMT/PyGMT. For example:

```bash
conda create -n pygmt-env -c conda-forge python numpy pandas scipy scikit-learn xarray netcdf4 pygmt
conda activate pygmt-env
```

Ensure that `tcsh` is available on your system. The example shell scripts use `conda activate pygmt-env`; if your shell does not initialize Conda automatically, initialize it before running the scripts or activate the environment manually and execute the Python commands. GMT/PyGMT availability is required for the plotting stage.

## Input data

### Stage 1: station-level CSV files

Prepare **two CSV files**, one for the reference model and one for the updated/candidate model. Each must contain the following columns (with these exact names):

| Column | Meaning |
|---|---|
| `stanm` | Unique station identifier, used to match rows between the two files |
| `stalon` | Station longitude, decimal degrees |
| `stalat` | Station latitude, decimal degrees |
| `n_events` | Number of earthquake events used to estimate the station-level ξ |
| `xi` | Already-computed, combined station-level error metric ξ |

The included example file names are:

- Reference: `evtcomb_xi_dh150_topo_canvas.csv`
- Candidate update: `evtcomb_xi_dh150_topo_canvas_LinThurber.csv`

These are the filenames expected by the example Stage 1 shell script; include the files alongside the scripts or edit the paths accordingly. Both files must already have the five-column format above.

**Important input assumptions and handling:**

- Calculate ξ **before** running these scripts, using the performance metrics and aggregation appropriate to your study. This repository does not provide ξ-calculation code.
- The two ξ datasets should be based on **matching event–station observations** for a controlled comparison. The code matches stations by `stanm`, but cannot verify that the underlying events are identical.
- Station names must be unique within each file. The script removes rows containing missing values, merges on `stanm` using an inner join, and excludes stations with `n_events < Ndp_min` based on the **reference** CSV.
- The reference CSV supplies the station coordinates and `n_events` used downstream. Ensure the corresponding information in the updated CSV is consistent.
- Positive fitness change means the candidate update improves the chosen error metric:

  `fitness_change = xi_ref - xi_updated`

### Stage 2: model and refinement inputs

The example uses:
- Background velocity model: `model_canvas_filled.nc`
- Candidate velocity model: `model_LinThurber_filled.nc`
- Refinement weights: `refinement_weight_LinThurber_I2.5PT5MD50Wa35Wb30.nc` (created by Stage 1)



## Velocity Model NetCDF Format

The background and candidate velocity models used in Stage 2 must be provided as NetCDF (`.nc`) files following a consistent variable naming convention and dimensional structure.

Each NetCDF file must contain the following coordinate variables:

| Variable | Description | Units |
|---|---|---|
| `longitude` | Longitude coordinates | degrees_east |
| `latitude` | Latitude coordinates | degrees_north |
| `depth` | Depth coordinates, positive downward | meters |

The following three physical properties are required:

| Variable | Description | Units |
|---|---|---|
| `vp` | P-wave velocity | m/s |
| `vs` | S-wave velocity | m/s |
| `rho` | Density | kg/m³ |

All three physical-property variables must be three-dimensional arrays with the dimension order:

**(depth, latitude, longitude)**

The expected array shape is:

**(number of depth points, number of latitude points, number of longitude points)**

Coordinate variables must be one-dimensional and correspond to their respective dimensions. Coordinates should be ordered consistently along each axis.

The background and candidate models do not need to have identical spatial resolutions or grid coordinates. During Stage 2, both models are loaded onto the user-specified output grid before merging.

The output velocity model follows the same NetCDF structure and variable naming conventions as the input models.

**Important:** Users must ensure that their input NetCDF files follow these conventions. Files using different variable names, dimension orders, or physical units must be converted before running the merging script.


## Stage 1: generate a refinement weight

**Python script:** `make_refinement_weight.py`  
**Example shell script:** `run_make_refinement.csh`

Run the example shell script with `tcsh` (or use its Python command directly after activating the environment).

### Stage 1 parameters

| Shell variable | Example | Meaning |
|---|---:|---|
| `fpath_ref` | `evtcomb_xi_dh150_topo_canvas.csv` | Reference-model station ξ CSV |
| `fpath` | `evtcomb_xi_dh150_topo_canvas_LinThurber.csv` | Updated-model station ξ CSV |
| `modnm` | `LinThurber` | Label used in output filenames |
| `Ndp_min` | `2` | Minimum number of events per station (from reference CSV) |
| `idwpower` | `2.5` | Exponent in inverse-distance weighting |
| `max_dist_km` | `50` | Distance scale for the cosine taper; interpolated values beyond the cutoff are undefined before filling |
| `prctile_thre` | `5` | Percentile of station fitness changes **greater than 0.005** used as the selection threshold |
| `Wa_km` | `35` | Nominal width for smoothing the interpolated fitness-change field |
| `Wb_km` | `30` | Nominal width for smoothing the binary selection mask |
| `bndf` | `outline_LinThurber_ll.dat` | Candidate boundary coordinates (lon/lat), for plotting only |
| `outncf_fitchg` | `fitchg_${modnm}_${wnm}.nc` | Output smoothed fitness-change grid |
| `outncf_weight` | `refinement_weight_${modnm}_${wnm}.nc` | Output 2D refinement-weight grid |
| `opfn` | `fig_fitchg_weight_${modnm}_${wnm}.png` | Output diagnostic figure |



## Stage 2: merge one candidate model with refinement weight

**Python script:** `merge_model_with_rfweight.py`  
**Example shell script:** `run_merge_model_with_rfweight.csh`

Conceptually:

`W_final(lon, lat, depth) = W_all(lon, lat, depth) * W_refinement(lon, lat)`

`M_merged = (1 - W_final) * M_background + W_final * M_candidate`

The actual blending and missing-value behavior is governed by the supplied utility functions.


### Stage 2 parameters

| Shell variable | Example | Meaning |
|---|---:|---|
| `ncf_bg` | `model_canvas_filled.nc` | Background velocity-model NetCDF |
| `ncf_hr` | `model_LinThurber_filled.nc` | Candidate velocity-model NetCDF |
| `ncf_rf` | `refinement_weight_LinThurber_I2.5PT5MD50Wa35Wb30.nc` | Stage 1 refinement weight, or `none` |
| `ncf_out` | `model_canvas_LinThurber_I2.5PT5MD50Wa35Wb30.nc` | Merged output model |
| `lon_min`, `lon_max` | `-125.0`, `-118.0` | Output longitude range, degrees |
| `lat_min`, `lat_max` | `36.0`, `42.5` | Output latitude range, degrees |
| `dep_min`, `dep_max` | `0`, `50000` | Output depth range, **meters** |
| `dll` | `0.05` | Horizontal grid spacing, degrees |
| `dz` | `100` | Vertical grid spacing, **meters** |
| `taper_h_km` | `40` | Horizontal geometric blending taper, km |
| `taper_v_km` | `5` | Vertical geometric blending taper, km |
| `min_hr_dep_km` | `0` | Minimum candidate-model depth used, **km** |
| `max_hr_dep_km` | `25` | Maximum candidate-model depth used, **km** |

**Note the depth units:** output grid depths and `dz` are in **meters**, while candidate depth limits and taper widths are in **kilometers**. The Python script converts candidate depth limits to meters when loading the model.

The example uses a **local NorCal domain** and `dll = 0.05` degree for a manageable demonstration. These values are **not prescribed MUSCAL settings**. Choose domain, grid spacing, taper parameters, and depth limits appropriate to the models and application. The whole idea is that users can choose a specific region to build the model, a range appropriate for constructing a simulation domain, at a user-defined grid resolution.  


## Recommended order of use

1. Prepare comparable reference and updated station-level ξ CSV files.
2. Run **Stage 1** to create the refinement-weight NetCDF and inspect the diagnostic maps.
3. Run **Stage 2** with that NetCDF to update the 3D model using the refinement weight.

The two stages are deliberately separate. You can adjust or regenerate refinement weights independently of model construction, and you can merge a single candidate model per run. To update a model sequentially, use the preceding merged model as the background in a subsequent run.

## Applying the Workflow to Other Velocity Models
When applying this workflow to other velocity models, users must ensure that the two station-level ξ CSV files correspond to the velocity models being evaluated. The reference CSV (fpath_ref) contains ξ values calculated from ground-motion simulations using the original background velocity model (ncf_bg in Stage 2). The updated CSV (fpath) contains ξ values calculated from simulations using the model obtained by merging the candidate velocity model (ncf_hr) into the background model without refinement. For example, if users wish to further improve MUSCAL by incorporating a new candidate velocity model, ncf_bg should be the existing MUSCAL model, and the reference CSV file (fpath_ref in stage 1) should contain ξ values calculated from ground-motion simulations using MUSCAL. Meanwhile, ncf_hr represents the proposed candidate velocity model, and the updated CSV file (fpath in stage 1) should contain ξ values calculated from simulations using the candidate model merged into MUSCAL without refinement. The python code (merge_model_with_rfweight.py) used in stage 2 can be used for this purpose by setting `ncf_rf=none`. The resulting refinement weights can then be used to selectively incorporate the candidate model into MUSCAL when the refinement weight is derived from stage 1.
