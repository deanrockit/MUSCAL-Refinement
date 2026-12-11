import sys
import numpy as np

from utils import (
    build_mod_from_ncf,
    compute_3d_blend_weights_geo,
    load_refinement_weight,
    blend_models,
    write_vmod_to_ncf
)


# ============================================================
# 1. Read command-line arguments
# ============================================================

args = sys.argv

if len(args) != 17:
    print(
        f"Usage: python3 {args[0]} "
        "ncf_bg ncf_hr ncf_rf ncf_out "
        "lon_min lon_max lat_min lat_max "
        "dep_min dep_max dll dz "
        "taper_h_km taper_v_km "
        "min_hr_dep_km max_hr_dep_km"
    )
    sys.exit(1)

ncf_bg = args[1]
ncf_hr = args[2]
ncf_rf = args[3]
ncf_out = args[4]

lon_min = float(args[5])
lon_max = float(args[6])
lat_min = float(args[7])
lat_max = float(args[8])

dep_min = float(args[9])
dep_max = float(args[10])

dll = float(args[11])
dz = float(args[12])

taper_h_km = float(args[13])
taper_v_km = float(args[14])

min_hr_dep_km = float(args[15])
max_hr_dep_km = float(args[16])


# ============================================================
# 2. Define output grid
# ============================================================

lon_axis = np.arange(lon_min, lon_max + 1.0e-12, dll)
lat_axis = np.arange(lat_min, lat_max + 1.0e-12, dll)
dep_axis = np.arange(dep_min, dep_max + 1.0, dz)

print(
    f"Output grid: "
    f"{len(lon_axis)} x {len(lat_axis)} x {len(dep_axis)}"
)


# ============================================================
# 3. Load background velocity model
# ============================================================

vp_bg, vs_bg, rho_bg = build_mod_from_ncf(
    ncf_bg,
    lon_axis,
    lat_axis,
    dep_axis,
    min_dep=-1.,
    max_dep=-1.
)

nan_mask = (
    np.isnan(vp_bg) |
    np.isnan(vs_bg) |
    np.isnan(rho_bg)
)

vp_bg[nan_mask] = np.nan
vs_bg[nan_mask] = np.nan
rho_bg[nan_mask] = np.nan

print("Background model loaded.")


# ============================================================
# 4. Load candidate velocity model
# ============================================================

vp_hr, vs_hr, rho_hr = build_mod_from_ncf(
    ncf_hr,
    lon_axis,
    lat_axis,
    dep_axis,
    min_dep=min_hr_dep_km * 1000.,
    max_dep=max_hr_dep_km * 1000.
)

nan_mask = (
    np.isnan(vp_hr) |
    np.isnan(vs_hr) |
    np.isnan(rho_hr)
)

vp_hr[nan_mask] = np.nan
vs_hr[nan_mask] = np.nan
rho_hr[nan_mask] = np.nan

print("Candidate model loaded.")


# ============================================================
# 5. Compute geometric blending weights
# ============================================================

weights = compute_3d_blend_weights_geo(
    vp_hr,
    lon_axis,
    lat_axis,
    dep_axis,
    taper_h_km,
    taper_v_km
)

print("Geometric blending weights calculated.")


# ============================================================
# 6. Apply refinement weights (optional)
# ============================================================

if ncf_rf.lower() != "none":

    print(f"Loading refinement weights from {ncf_rf}")

    wrf = load_refinement_weight(
        ncf_rf,
        lon_axis,
        lat_axis
    )

    # Apply 2D refinement weights to 3D blending weights
    weights = weights * wrf[None, :, :]

    print("Refinement weights applied.")

else:
    print("No refinement weights applied.")


# ============================================================
# 7. Merge velocity models
# ============================================================

vp_merged = blend_models(
    vp_bg,
    vp_hr,
    weights
)

vs_merged = blend_models(
    vs_bg,
    vs_hr,
    weights
)

rho_merged = blend_models(
    rho_bg,
    rho_hr,
    weights
)

print("Velocity models merged.")


# ============================================================
# 8. Save merged model
# ============================================================

write_vmod_to_ncf(
    lon_axis,
    lat_axis,
    dep_axis,
    vp_merged,
    vs_merged,
    rho_merged,
    ncf_out
)

print(f"Merged model saved to: {ncf_out}")
