import sys
import numpy as np
import pygmt
import xarray as xr
from scipy.ndimage import gaussian_filter
import pandas as pd
from sklearn.neighbors import KDTree
from pathlib import Path


def idw_visualization_taper(x, y, values, xi, yi, taper_switch=True, p=2.0, max_dist=20, eps=1e-12):
    xy_data = np.column_stack([x, y])
    query_points = np.column_stack([xi, yi])

    tree = KDTree(xy_data)

    interpolated_values = np.full(len(query_points), np.nan)
    nearest_distances = np.full(len(query_points), np.nan)

    for i, pt in enumerate(query_points):
        dist, idx = tree.query([pt], k=len(x))
        dist = dist[0]
        idx = idx[0]

        nearest_distances[i] = dist[0]

        weights = 1.0 / (dist + eps) ** p
        interpolated_values[i] = (
            np.sum(weights * values[idx]) / np.sum(weights)
        )

    if taper_switch:
        taper = 0.5 * (
            1 + np.cos(
                np.pi * np.clip(nearest_distances / max_dist, 0, 1)
            )
        )

        taper[nearest_distances > max_dist] = 0

        interpolated_values *= taper

        # Exclude regions beyond the maximum distance
        interpolated_values[nearest_distances > max_dist] = np.nan

    return interpolated_values.reshape(xi.shape)


def plot_polygon_from_file(fig, filepath, pen="1p,black", fill=None):
    """
    Plot a polygon or polyline from a text file onto a PyGMT map.

    Parameters
    ----------
    fig : pygmt.Figure
        An existing PyGMT Figure object to plot on.
    filepath : str
        Path to the text file containing lon, lat coordinates (space or tab separated).
    pen : str, optional
        Outline style, e.g. "1p,black" or "2p,red".
    fill : str, optional
        Fill color, e.g. "yellow@50" for 50% transparent yellow.
    """
    filename = Path(filepath)
    if not filename.is_file():
        raise FileNotFoundError(f"File '{filepath}' not found.")

    # Load coordinates
    coords = np.loadtxt(filepath)
    lons, lats = coords[:, 0], coords[:, 1]

    # Close polygon if fill is provided
    if fill is not None and (lons[0] != lons[-1] or lats[0] != lats[-1]):
        lons = np.append(lons, lons[0])
        lats = np.append(lats, lats[0])

    # Plot
    fig.plot(x=lons, y=lats, pen=pen, fill=fill)




# ============================================================
# Main program
# ============================================================

args = sys.argv

fpath_ref = args[1]
fpath = args[2]

Ndp_min = int(args[3])
idwpower = float(args[4])
max_dist_km = float(args[5])
prctile_thre = float(args[6])

Wa_km = float(args[7])
Wb_km = float(args[8])

outncf_fitchg = args[9]
outncf_weight = args[10]

bndf = args[11]
opfn = args[12]



# ============================================================
# 1. Read station-level xi values
# ============================================================

df_ref = pd.read_csv(fpath_ref)
df_new = pd.read_csv(fpath)

required_cols = ["stanm", "stalon", "stalat", "n_events", "xi"]

# Check required columns
for name, df_input in [
    ("Reference", df_ref),
    ("Updated", df_new)
]:
    missing = set(required_cols) - set(df_input.columns)

    if missing:
        raise ValueError(
            f"{name} CSV is missing columns: {sorted(missing)}"
        )

    # Remove rows containing NaN
    n_before = len(df_input)
    df_input.dropna(inplace=True)
    n_removed = n_before - len(df_input)

    print(f"{name} CSV: removed {n_removed} rows containing NaN.")

    # Check duplicate station names
    if df_input["stanm"].duplicated().any():
        raise ValueError(
            f"{name} CSV contains duplicate station names."
        )

print(f"Reference stations: {len(df_ref)}")
print(f"Updated stations: {len(df_new)}")

# Rename reference xi
df_ref = df_ref.rename(columns={"xi": "xi_ref"})

# Merge by station name
df = pd.merge(
    df_ref,
    df_new[["stanm", "xi"]],
    on="stanm",
    how="inner",
    validate="one_to_one"
)

print(f"Matched stations before filtering: {len(df)}")

# Remove any remaining invalid numerical values
df = df.replace([np.inf, -np.inf], np.nan)
df = df.dropna().copy()

# Filter stations with insufficient events
df = df[df["n_events"] >= Ndp_min].copy()

if df.empty:
    raise ValueError(
        "No valid stations remain after filtering."
    )

# Extract station information
stanms = df["stanm"].to_numpy()

stalons = df["stalon"].to_numpy(dtype=float)
stalats = df["stalat"].to_numpy(dtype=float)

xis_ref = df["xi_ref"].to_numpy(dtype=float)
xis = df["xi"].to_numpy(dtype=float)

print(f"Stations used for refinement: {len(stanms)}")


# ============================================================
# 2. Compute fitness change
# ============================================================

# Positive values indicate improvement
fitchg = xis_ref - xis


# ============================================================
# 3. Define interpolation grid
# ============================================================

map_buff = 0.75

region = [
    min(stalons) - map_buff,
    max(stalons) + map_buff,
    min(stalats) - map_buff,
    max(stalats) + map_buff,
]

dll = 0.01
scale_fac = 111.139

Nlon = int(np.rint((region[1] - region[0]) / dll)) + 1
Nlat = int(np.rint((region[3] - region[2]) / dll)) + 1

lon_axis = region[0] + np.arange(Nlon) * dll
lat_axis = region[2] + np.arange(Nlat) * dll

lon_grid, lat_grid = np.meshgrid(lon_axis, lat_axis)

lon_gridf = lon_grid.flatten()
lat_gridf = lat_grid.flatten()


# ============================================================
# 4. Interpolate fitness change
# ============================================================

fitchg_gridf = idw_visualization_taper(
    stalons,
    stalats,
    fitchg,
    lon_gridf,
    lat_gridf,
    taper_switch=True,
    max_dist=max_dist_km / scale_fac,
    p=idwpower
)

fitchg_grid = fitchg_gridf.reshape(Nlat, Nlon)


# ============================================================
# 5. Convert fitness change to refinement weight
# ============================================================

# Step 1: Determine threshold from actual station data

positive_improvements = fitchg[fitchg > 0.005]

if len(positive_improvements) == 0:
    print("No stations exceed the minimum improvement.")
    threshold = np.inf
else:
    threshold = np.percentile(
        positive_improvements,
        prctile_thre
    )

print(f"Improvement threshold: {threshold}")


# Step 2: Replace NaNs before smoothing

fitchg_grid_filled = np.nan_to_num(
    fitchg_grid,
    nan=0.0,
    posinf=0.0,
    neginf=0.0,
)


# Step 3: Smooth interpolated fitness change

sigma_a = (Wa_km / scale_fac) / (dll * 3)

fitchg_grid_smoothed = gaussian_filter(
    fitchg_grid_filled,
    sigma=sigma_a
)


# Step 4: Generate binary selection mask

mask = np.zeros_like(fitchg_grid_smoothed)

mask[fitchg_grid_smoothed >= threshold] = 1.0


# Step 5: Smooth binary mask into continuous weights

sigma_b = (Wb_km / scale_fac) / (dll * 3)

weight_field = gaussian_filter(
    mask,
    sigma=sigma_b
)

weight_field = np.clip(weight_field, 0.0, 1.0)


# ============================================================
# 6. Save NetCDF outputs
# ============================================================

ds_fitchg = xr.DataArray(
    fitchg_grid_smoothed,
    coords={
        "latitude": lat_axis,
        "longitude": lon_axis
    },
    dims=("latitude", "longitude"),
    name="fitchg_smoothed"
)

ds_fitchg.to_netcdf(outncf_fitchg)
print(f"Fitness change saved to: {outncf_fitchg}")


ds_weight = xr.DataArray(
    weight_field,
    coords={
        "latitude": lat_axis,
        "longitude": lon_axis,
    },
    dims=("latitude", "longitude"),
    name="weight"
)

ds_weight.to_netcdf(outncf_weight)
print(f"Refinement weights saved to: {outncf_weight}")


# ============================================================
# 7. Plot fitness change and refinement weights
# ============================================================

pygmt.config(FORMAT_GEO_MAP="ddd.xx")
pygmt.config(MAP_FRAME_TYPE="plain")

fig = pygmt.Figure()

with fig.subplot(
    nrows=1,
    ncols=2,
    figsize=("8i", "5i"),
    frame=["af", "WSne"],
    margins=["0.5c"]
):

    for ifig in range(2):

        if ifig == 0:
            ncf_plot = outncf_fitchg
            cmap = "polar"
            crange = [-0.2, 0.2, "+n15"]
            cb_label = "Fitness Change"

        else:
            ncf_plot = outncf_weight
            cmap = "tempo"
            crange = [0, 1]
            cb_label = "Weight"

        with fig.set_panel(panel=ifig):

            fig.basemap(
                projection="M?",
                region=region,
                panel=ifig
            )

            pygmt.makecpt(
                cmap=cmap,
                series=crange,
                background=True,
                reverse=False,
                continuous=False
            )

            fig.grdimage(
                grid=ncf_plot,
                cmap=True,
                nan_transparent=True
            )

            with pygmt.config(
                FONT_LABEL="16p",
                FONT_ANNOT="12p"
            ):
                fig.colorbar(
                    frame=f"af+l{cb_label}"
                )

            fig.coast(
                shorelines="0.4p,black",
                resolution="f",
                area_thresh=500,
                borders=[
                    "1/0.3p,black",
                    "2/0.3p,black"
                ]
            )

            # Station locations
            fig.plot(
                x=stalons,
                y=stalats,
                style="c0.05c",
                pen="0.02c,black"
            )

            # Optional candidate model boundaries
            plot_polygon_from_file(
                fig,
                bndf,
                pen="0.5p,magenta,-",
                fill=None
            )

fig.savefig(opfn)
fig.show()
