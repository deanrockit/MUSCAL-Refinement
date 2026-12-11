import numpy as np
import netCDF4 as nc
import xarray as xr
from scipy.interpolate import interpn
from scipy.ndimage import distance_transform_edt
from netCDF4 import Dataset
from scipy.interpolate import RegularGridInterpolator

def build_mod_from_ncf(ncf_path, lons, lats, deps, min_dep=None, max_dep=None):
    # Read model file
    ds = nc.Dataset(ncf_path)
    loni = ds['longitude'][:]
    lati = ds['latitude'][:]
    depi = ds['depth'][:]
    vpi = ds['vp'][:]
    vsi = ds['vs'][:]
    rhoi = ds['rho'][:]

    if(min_dep<0.):
        min_dep = depi[0]
    if(max_dep<0.):
        max_dep = depi[-1]

    dep_scale_factor = 111000.
    depi_scaled = depi / dep_scale_factor

    # Create interpolators once
    points = (depi_scaled, lati, loni)
    vp_interp = RegularGridInterpolator(points, vpi, method='linear', bounds_error=False, fill_value=np.nan)
    vs_interp = RegularGridInterpolator(points, vsi, method='linear', bounds_error=False, fill_value=np.nan)
    rho_interp = RegularGridInterpolator(points, rhoi, method='linear', bounds_error=False, fill_value=np.nan)

    # Prepare query points
    lonq_grid, latq_grid = np.meshgrid(lons, lats)
    lonq = lonq_grid.ravel()
    latq = latq_grid.ravel()

    vpq, vsq, rhoq = [], [], []
    for dep in deps:
        if((dep >= min_dep) and (dep <= max_dep)):
            print(f"Querying {dep} m depth from {ncf_path}")
            depq = np.full_like(lonq, dep / dep_scale_factor)
            query_pts = np.column_stack((depq, latq, lonq))

            vp2dq = vp_interp(query_pts).reshape(len(lats), len(lons))
            vs2dq = vs_interp(query_pts).reshape(len(lats), len(lons))
            rho2dq = rho_interp(query_pts).reshape(len(lats), len(lons))
        else:
            print(f"{dep} m depth is outside the valid depth range.")
            vp2dq = np.full((len(lats), len(lons)), np.nan)
            vs2dq = np.full((len(lats), len(lons)), np.nan)
            rho2dq = np.full((len(lats), len(lons)), np.nan)

        vpq.append(vp2dq)
        vsq.append(vs2dq)
        rhoq.append(rho2dq)

    vp_out = np.stack(vpq, axis=0)
    vs_out = np.stack(vsq, axis=0)
    rho_out = np.stack(rhoq, axis=0)

    return vp_out, vs_out, rho_out



def load_refinement_weight(ncf_path, lons, lats):
    ds = nc.Dataset(ncf_path)
    loni = ds['longitude'][:]
    lati = ds['latitude'][:]
    wi  = ds['weight'][:]
    lonq_grid, latq_grid = np.meshgrid(lons, lats)
    points = (lati, loni)
    pointq = np.vstack((latq_grid.reshape(-1), lonq_grid.reshape(-1))).T
    wq = interpn(points, wi, pointq, method='linear', bounds_error=False, fill_value=np.nan).reshape(len(lats), len(lons))
    wq[np.isnan(wq)] = 0.
    return wq



def compute_3d_blend_weights_geo(hr_var, lon, lat, depth,
                                 taper_radius_horiz_km,
                                 taper_radius_vert_km):
    """
    Compute 3D anisotropic cosine taper weights *within* the valid HR model,
    tapering from 1 (interior) to 0 (near edge of NaNs), using geographic coordinates.

    Parameters
    ----------
    hr_var : np.ndarray
        High-resolution 3D array with NaNs (ndep, nlat, nlon)
    lon, lat : np.ndarray
        Longitude and latitude arrays (in degrees)
    depth : np.ndarray
        Depth array (in m)
    taper_radius_horiz_km : float
        Horizontal taper radius (in km)
    taper_radius_vert_km : float
        Vertical taper radius (in km)

    Returns
    -------
    weight : np.ndarray
        3D array of taper weights (same shape as hr_var), values in [0, 1].
    """

    assert hr_var.ndim == 3, "Input model must be 3D (ndep, nlat, nlon)"

    ndep, nlat, nlon = hr_var.shape
    valid_mask = np.isfinite(hr_var)

    # --- Compute approximate grid spacing in meters ---
    # Earth's radius (m)
    R = 6371e3

    # Use central latitude for scale
    lat0 = np.mean(lat)
    dlat = np.abs(lat[1] - lat[0]) * np.pi / 180.0
    dlon = np.abs(lon[1] - lon[0]) * np.pi / 180.0

    # Convert depth from m to km
    depth_km = depth / 1000.

    # Convert degree spacing to meters
    dy = R * dlat                    # N-S distance per grid step
    dx = R * np.cos(np.deg2rad(lat0)) * dlon  # E-W distance per grid step
    dz = np.abs(depth_km[1] - depth_km[0]) * 1000.0  # depth spacing (m)

    # --- Normalize by taper radii (in meters) ---
    sx = dx / (taper_radius_horiz_km * 1000.0)
    sy = dy / (taper_radius_horiz_km * 1000.0)
    sz = dz / (taper_radius_vert_km  * 1000.0)

    # --- Distance transform ---
    # Distance (in "normalized taper units") to nearest NaN, from inside valid region
    distance_scaled = distance_transform_edt(valid_mask, sampling=(sz, sy, sx))

    # --- Compute weights ---
    weight = np.zeros_like(hr_var, dtype=np.float32)

    # Interior (distance > 1) fully HR
    weight[(valid_mask) & (distance_scaled > 1.0)] = 1.0

    # Cosine taper where distance ≤ 1
    taper_zone = (valid_mask) & (distance_scaled <= 1.0)
    weight[taper_zone] = 0.5 * (1 + np.cos(np.pi * (1 - distance_scaled[taper_zone])))

    # Outside HR valid region → 0
    weight[~valid_mask] = 0.0

    return weight


def blend_models(bg, hr, weight):
    """
    Blend HR into background using precomputed weights.

    Parameters:
        bg, hr, weight: 3D arrays (Nx, Ny, Nz)
        hr should contain NaNs where it's invalid.

    Returns:
        merged: blended 3D array
    """
    hr_filled = np.nan_to_num(hr, nan=0.0)
    merged = weight * hr_filled + (1 - weight) * bg
    return merged



def write_vmod_to_ncf(lons, lats, deps, vp, vs, rho, ofn):
    """
    Write gridded vp, vs, rho to a netcdf file
    Parameters:
    lons: longitude points
    lats: latitude points
    deps: depth points in meters
    vp, vs, rho: 3D arrays in dimensions (len(deps), len(lats), len(lons))
    ofn: output file path
    """
    # Write to NetCDF
    with Dataset(ofn, 'w', format='NETCDF4') as nc:
        # Dimensions
        nc.createDimension('longitude', len(lons))
        nc.createDimension('latitude', len(lats))
        nc.createDimension('depth', len(deps))

        # Variables
        lon_var = nc.createVariable('longitude', 'f4', ('longitude',))
        lat_var = nc.createVariable('latitude', 'f4', ('latitude',))
        dep_var = nc.createVariable('depth', 'f4', ('depth',))
        vp_var = nc.createVariable('vp', 'f4', ('depth', 'latitude', 'longitude'), zlib=False)
        vs_var = nc.createVariable('vs', 'f4', ('depth', 'latitude', 'longitude'), zlib=False)
        rho_var = nc.createVariable('rho', 'f4', ('depth', 'latitude', 'longitude'), zlib=False)

        # Assign values
        lon_var[:] = lons
        lat_var[:] = lats
        dep_var[:] = deps

        vp_var[:, :, :] = vp
        vs_var[:, :, :] = vs
        rho_var[:, :, :] = rho

        # Optional metadata
        lon_var.units = 'degrees_east'
        lat_var.units = 'degrees_north'
        dep_var.units = 'meters'
        vp_var.units = 'm/s'
        vs_var.units = 'm/s'
        rho_var.units = 'kg/m^3'

    print(f"NetCDF file saved to {ofn}")

