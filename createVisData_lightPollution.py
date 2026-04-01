import geopandas as gpd
import rasterio
import rasterio.mask
import numpy as np
import pandas as pd

# Load precinct boundaries
precincts = gpd.read_file("data/source/Police Precincts_20250903/geo_export_7ad79730-3ca9-4342-904d-91ce0e97ae5f.shp")
precincts = precincts.to_crs("EPSG:4326")  # match VIIRS CRS

# Open VIIRS raster (Black Marble annual composite)
viirs = rasterio.open("data/source/VNL_v21_npp_201204-201212_global_vcmcfg_c202205302300.average_masked.dat.tif")

results = []

for idx, row in precincts.iterrows():
    geom = [row['geometry']]  # precinct geometry
    out_image, out_transform = rasterio.mask.mask(viirs, geom, crop=True)
    out_data = out_image
    masked_data = out_data[out_data > 0]  # filter out nodata
    
    precinct_mean = masked_data.mean() if masked_data.size > 0 else np.nan
    
    results.append({
        "precinct": row["precinct"],  # precinct ID
        "mean_light": precinct_mean
    })

df = pd.DataFrame(results)

vis_data = pd.read_csv("vis_data.csv")
vis_data_new = vis_data.merge(df, on="precinct", how="left")
vis_data_new.to_csv("vis_data_lightPollution.csv", index=False)