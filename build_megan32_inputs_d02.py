import os
import numpy as np
import xarray as xr
import rioxarray as rxr
from scipy.interpolate import griddata

BASE = r"C:\Users\unesc\Desktop\2026\FAPESC\MEGANHome"

LAI_NC = os.path.join(BASE, "GEE", "MEGAN_LAI_CLIM_d02_MEGAN32.nc")
WRF_FILE = os.path.join(BASE, "input", "WRF", "wrfout_d02_2019-12-31_18_00_00")
GF_DIR = os.path.join(BASE, "input", "GFv7nc")
ECO_FILE = os.path.join(BASE, "input", "EVT3d.nc")

OUT_DIR = os.path.join(BASE, "MEGAN32_d02")
QA_DIR = os.path.join(OUT_DIR, "QA")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(QA_DIR, exist_ok=True)

OUT_LAI = os.path.join(OUT_DIR, "veg_LAIv_d02.nc")
OUT_GFF = os.path.join(OUT_DIR, "veg_GrowthFormFractions_d02.nc")
OUT_ECO = os.path.join(OUT_DIR, "Veg_Ecotypes_d02.nc")

def pick_var(ds, preferred=None):
    if preferred and preferred in ds.data_vars:
        return preferred
    if len(ds.data_vars) == 1:
        return list(ds.data_vars)[0]
    for v in ds.data_vars:
        if ds[v].ndim >= 2:
            return v
    return list(ds.data_vars)[0]

def get_wrf_xy(path):
    ds = xr.open_dataset(path)
    xlat = ds["XLAT"] if "XLAT" in ds else ds["XLAT_M"]
    xlon = ds["XLONG"] if "XLONG" in ds else ds["XLONG_M"]
    if "Time" in xlat.dims:
        xlat = xlat.isel(Time=0)
    if "Time" in xlon.dims:
        xlon = xlon.isel(Time=0)
    return ds, xlat.values.astype(np.float32), xlon.values.astype(np.float32)

WRF_DS, TLAT, TLON = get_wrf_xy(WRF_FILE)
NY, NX = TLAT.shape

def regrid_2d_to_wrf(da2d, target_lat, target_lon):
    if hasattr(da2d, "rio") and da2d.rio.crs is None:
        da2d = da2d.rio.write_crs("EPSG:4326")
    x = da2d["x"].values
    y = da2d["y"].values
    xx, yy = np.meshgrid(x, y)
    vals = np.asarray(da2d.values)
    valid = np.isfinite(vals)
    pts = np.column_stack([xx[valid], yy[valid]])
    v = vals[valid]
    tpts = np.column_stack([target_lon.ravel(), target_lat.ravel()])
    out = griddata(pts, v, tpts, method="linear")
    miss = np.isnan(out)
    if np.any(miss):
        out[miss] = griddata(pts, v, tpts[miss], method="nearest")
    return out.reshape(target_lon.shape).astype(np.float32)

def save_monthly_qc(arr, name_prefix):
    for m in range(arr.shape[0]):
        da = xr.DataArray(arr[m], dims=("y", "x"), coords={"y": np.arange(NY), "x": np.arange(NX)}, name="LAI")
        da.rio.write_crs("EPSG:4326", inplace=True)
        da.rio.to_raster(os.path.join(QA_DIR, f"{name_prefix}_month_{m+1:02d}.tif"))

# ----------------------------------------------------------
# 1) LAI -> monthly NetCDF for MEGAN 3.2
# ----------------------------------------------------------
lai_ds = xr.open_dataset(LAI_NC)
lai_var = pick_var(lai_ds, "LAI")
lai = lai_ds[lai_var]

if "month" not in lai.dims:
    raise ValueError("LAI file must have a month dimension")

lai_out = np.zeros((12, NY, NX), dtype=np.float32)
for i in range(12):
    lai_out[i] = regrid_2d_to_wrf(lai.isel(month=i), TLAT, TLON)

lai_out = np.clip(lai_out, 0, 10)

lai_ds_out = xr.Dataset(
    data_vars={"LAI": (("month", "south_north", "west_east"), lai_out)},
    coords={
        "month": np.arange(1, 13, dtype=np.int32),
        "south_north": np.arange(NY, dtype=np.int32),
        "west_east": np.arange(NX, dtype=np.int32),
        "XLAT": (("south_north", "west_east"), TLAT),
        "XLONG": (("south_north", "west_east"), TLON),
    },
    attrs={
        "title": "MEGAN 3.2 LAI on WRF d02 grid",
        "source": "Google Earth Engine MODIS LAI",
        "model": "MEGAN 3.2"
    }
)
lai_ds_out["LAI"].attrs.update({"long_name": "Leaf Area Index", "units": "m2 m-2"})
lai_ds_out["XLAT"].attrs["units"] = "degrees_north"
lai_ds_out["XLONG"].attrs["units"] = "degrees_east"
lai_ds_out.to_netcdf(OUT_LAI, format="NETCDF4")
save_monthly_qc(lai_out, "LAI")

# ----------------------------------------------------------
# 2) Growth form fractions -> 4-band NetCDF on d02 grid
# ----------------------------------------------------------
gf_files = {
    "crop": os.path.join(GF_DIR, "CC30s7.nc"),
    "grass": os.path.join(GF_DIR, "GC30s7.nc"),
    "shrub": os.path.join(GF_DIR, "SC30s7.nc"),
    "tree": os.path.join(GF_DIR, "TC30s7.nc"),
}

gf_arrays = {}
for key, fp in gf_files.items():
    ds = xr.open_dataset(fp)
    v = pick_var(ds)
    da = ds[v]
    if da.ndim > 2:
        da = da.squeeze()
        if da.ndim > 2:
            raise ValueError(f"Unexpected dims in {fp}: {da.dims}")
    gf_arrays[key] = regrid_2d_to_wrf(da, TLAT, TLON)

stack = np.stack([gf_arrays["crop"], gf_arrays["grass"], gf_arrays["shrub"], gf_arrays["tree"]], axis=0)
stack = np.where(stack < 0, 0, stack)
sum4 = stack.sum(axis=0)
sum4_safe = np.where(sum4 == 0, np.nan, sum4)
stack = stack / sum4_safe
stack = np.nan_to_num(stack, nan=0.0)

gff_ds = xr.Dataset(
    data_vars={
        "crop": (("category", "south_north", "west_east"), stack[0:1]),
        "grass": (("category", "south_north", "west_east"), stack[1:2]),
        "shrub": (("category", "south_north", "west_east"), stack[2:3]),
        "tree": (("category", "south_north", "west_east"), stack[3:4]),
    },
    coords={
        "category": np.array([0], dtype=np.int32),
        "south_north": np.arange(NY, dtype=np.int32),
        "west_east": np.arange(NX, dtype=np.int32),
        "XLAT": (("south_north", "west_east"), TLAT),
        "XLONG": (("south_north", "west_east"), TLON),
    },
    attrs={
        "title": "MEGAN 3.2 growth form fractions on WRF d02 grid",
        "source": "GFv7nc global inputs regridded to d02",
        "model": "MEGAN 3.2"
    }
)

# Replace awkward 1-length first dimension with clean 2D vars
gff_ds = xr.Dataset(
    data_vars={
        "crop": (("south_north", "west_east"), stack[0]),
        "grass": (("south_north", "west_east"), stack[1]),
        "shrub": (("south_north", "west_east"), stack[2]),
        "tree": (("south_north", "west_east"), stack[3]),
    },
    coords={
        "south_north": np.arange(NY, dtype=np.int32),
        "west_east": np.arange(NX, dtype=np.int32),
        "XLAT": (("south_north", "west_east"), TLAT),
        "XLONG": (("south_north", "west_east"), TLON),
    },
    attrs={
        "title": "MEGAN 3.2 growth form fractions on WRF d02 grid",
        "source": "GFv7nc global inputs regridded to d02",
        "model": "MEGAN 3.2"
    }
)
for v in ["crop", "grass", "shrub", "tree"]:
    gff_ds[v].attrs.update({"units": "fraction", "long_name": f"{v} fraction"})
gff_ds["XLAT"].attrs["units"] = "degrees_north"
gff_ds["XLONG"].attrs["units"] = "degrees_east"
gff_ds.to_netcdf(OUT_GFF, format="NETCDF4")

# ----------------------------------------------------------
# 3) Ecotypes -> categorical/fractional NetCDF on d02 grid
# ----------------------------------------------------------
eco_ds = xr.open_dataset(ECO_FILE)
eco_var = pick_var(eco_ds)
eco = eco_ds[eco_var]
if eco.ndim > 2:
    eco = eco.squeeze()
    if eco.ndim > 2:
        raise ValueError(f"Unexpected dims in ecotype file: {eco.dims}")

eco_out = regrid_2d_to_wrf(eco, TLAT, TLON)

eco_ds_out = xr.Dataset(
    data_vars={
        "ecotype": (("south_north", "west_east"), eco_out)
    },
    coords={
        "south_north": np.arange(NY, dtype=np.int32),
        "west_east": np.arange(NX, dtype=np.int32),
        "XLAT": (("south_north", "west_east"), TLAT),
        "XLONG": (("south_north", "west_east"), TLON),
    },
    attrs={
        "title": "MEGAN 3.2 ecotype on WRF d02 grid",
        "source": "EVT3d global input regridded to d02",
        "model": "MEGAN 3.2"
    }
)
eco_ds_out["ecotype"].attrs.update({"long_name": "MEGAN ecotype", "units": "category_or_fraction"})
eco_ds_out["XLAT"].attrs["units"] = "degrees_north"
eco_ds_out["XLONG"].attrs["units"] = "degrees_east"
eco_ds_out.to_netcdf(OUT_ECO, format="NETCDF4")

print("Done")
print("LAI:", OUT_LAI)
print("Growth forms:", OUT_GFF)
print("Ecotypes:", OUT_ECO)
print("QA folder:", QA_DIR)