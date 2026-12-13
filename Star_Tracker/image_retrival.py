import os
from astroquery.mast import Observations

# 1. Resolve "M16" to sky coordinates and search within a 0.2-degree radius
obs_table = Observations.query_object("M16", radius="0.2 deg")

# 2. Filter the resulting table locally for HST images
hst_mask = (obs_table['obs_collection'] == 'HST') & (obs_table['dataproduct_type'] == 'image')
hst_obs = obs_table[hst_mask]

print(f"Found {len(hst_obs)} HST image observations.")

# 3. Get the product list for the first few observations
products = Observations.get_product_list(hst_obs[0:5])

# 4. Filter strictly for full-resolution drizzled FITS images
filtered_products = Observations.filter_products(
    products,
    productSubGroupDescription=["DRZ", "DRC"],
    extension="fits"
)

print(f"Found {len(filtered_products)} drizzled FITS files ready to download.")
save_directory = "./hubble_m16_dataset"
os.makedirs(save_directory, exist_ok=True)

# Download the filtered FITS files into a flat folder structure
manifest = Observations.download_products(
    filtered_products,
    download_dir=save_directory,
    flat=True  # Puts all .fits files directly into save_directory without nested folders
)

print("Saved files:")
for path in manifest['Local Path']:
    print(path)