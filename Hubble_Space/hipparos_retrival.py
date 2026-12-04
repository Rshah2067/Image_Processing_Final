import numpy as np
import pandas as pd
from astroquery.vizier import Vizier

def build_startracker_catalog(mag_limit=6.0, output_file="hipparcos_nav_catalog.csv"):
    mirror = "vizier.cfa.harvard.edu"
    print(f"Querying {mirror} for Hipparcos stars brighter than magnitude {mag_limit}...")
    
    # Point Vizier explicitly to the Harvard CfA mirror
    vizier = Vizier(
        columns=["HIP", "Vmag", "RAICRS", "DEICRS", "pmRA", "pmDE"],
        row_limit=-1,
        vizier_server=mirror
    )
    
    # Query the main Hipparcos catalog (I/239/hip_main) with a magnitude filter
    result = vizier.query_constraints(catalog="I/239/hip_main", Vmag=f"<{mag_limit}")
    
    if not result:
        raise RuntimeError(f"No data returned from {mirror}.")
        
    # Convert the Astropy Table to a Pandas DataFrame
    df = result[0].to_pandas()
    print(f"Downloaded {len(df)} raw entries.")
    
    # Drop any rows with missing coordinates or magnitudes
    df = df.dropna(subset=["HIP", "Vmag", "RAICRS", "DEICRS"]).copy()
    
    # Rename columns for clarity
    df.rename(columns={
        "RAICRS": "ra_deg",
        "DEICRS": "dec_deg",
        "Vmag": "vmag",
        "pmRA": "pm_ra_mas_yr",
        "pmDE": "pm_dec_mas_yr"
    }, inplace=True)
    
    # Convert RA/Dec (degrees) to 3D Cartesian unit vectors (x, y, z) on the celestial sphere
    ra_rad = np.deg2rad(df["ra_deg"].values)
    dec_rad = np.deg2rad(df["dec_deg"].values)
    
    df["x"] = np.cos(dec_rad) * np.cos(ra_rad)
    df["y"] = np.cos(dec_rad) * np.sin(ra_rad)
    df["z"] = np.sin(dec_rad)
    
    # Sort by brightness (lowest magnitude first)
    df = df.sort_values(by="vmag").reset_index(drop=True)
    
    # Save to CSV
    df.to_csv(output_file, index=False)
    print(f"Saved {len(df)} clean navigation stars to '{output_file}'.")
    return df

if __name__ == "__main__":
    catalog = build_startracker_catalog(mag_limit=6.0)
    print("\nTop 5 brightest stars in your catalog:")
    print(catalog[["HIP", "vmag", "ra_deg", "dec_deg", "x", "y", "z"]].head())