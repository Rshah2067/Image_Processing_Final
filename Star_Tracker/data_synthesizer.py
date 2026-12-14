import json
import logging
import os
import sys
from PIL import Image
import numpy as np
import pandas as pd
##Datapath constants
DATA_PATH = "Synthetic_Data/"
os.makedirs(DATA_PATH, exist_ok=True)


logger = logging.getLogger("DataGenerator")
logger.setLevel(logging.INFO)
logger.propagate = False
handler = logging.StreamHandler(sys.stdout)
handler.terminator = ""
formatter = logging.Formatter("\r%(asctime)s - %(message)s", datefmt="%H:%M:%S")
handler.setFormatter(formatter)
logger.addHandler(handler)
bar_length = 15

def gaussian2dspread(i, j, u, v, I, sigma_psf):
    """Calculate 2D Gaussian PSF intensity across pixel grids (i, j) centered at (u, v)."""
    norm = I / (2.0 * np.pi * sigma_psf**2)
    exponent = -((j - u)**2 + (i - v)**2) / (2.0 * sigma_psf**2)
    return norm * np.exp(exponent)

NUMBER = 500
synth_data = pd.DataFrame(
    index=range(NUMBER),
    columns=["image_file", "ra_deg", "dec_deg", "psi_deg", "star_ids", "true_centroids"]
)

# Sensor & Optical Parameters
VLIM = 6.0
SNR = 10.0
READ_NOISE_SIGMA = 2.0
BG_BIAS = 10.0
SIGMA_PSF = 1.5

Pmin = SNR * READ_NOISE_SIGMA
I0 = Pmin * 2.0 * np.pi * (SIGMA_PSF**2) * (10.0 ** (0.4 * VLIM))

FOV = 14.0  # degrees
W = 1024    # pixels
fpx = (W / 2.0) / np.tan(np.deg2rad(FOV / 2.0))
n = np.array([0.0, 0.0, 1.0])

star_catalogue = pd.read_csv("hipparcos_nav_catalog.csv")
veci_catalog = star_catalogue[["x", "y", "z"]].to_numpy()
half_diag_rad = np.deg2rad(np.hypot(FOV, FOV) / 2.0 + 0.5)
cos_half_diag = np.cos(half_diag_rad)

# Precompute pixel grids once outside the 500-frame loop
i_grid, j_grid = np.indices((W, W))
rng = np.random.default_rng(seed=42)

for i in range(NUMBER):
    # 1. Sample random attitude uniformly on the sphere (in radians)
    ra = rng.uniform(0.0, 2.0 * np.pi)
    dec = np.arcsin(rng.uniform(-1.0, 1.0))
    psi = rng.uniform(0.0, 2.0 * np.pi)

    # 2. Orthonormal Camera Frame
    zc = np.array([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec)
    ])
    x0 = np.cross(n, zc)
    x0 /= np.linalg.norm(x0)
    y0 = np.cross(zc, x0)

    xc = np.cos(psi) * x0 + np.sin(psi) * y0
    yc = -np.sin(psi) * x0 + np.cos(psi) * y0
    R = np.vstack([xc, yc, zc])

    # 3. 3D Cone Filter + Vectorized Projection
    cos_sep = veci_catalog @ zc
    cone_stars = star_catalogue[cos_sep >= cos_half_diag]

    vcam = R @ cone_stars[["x", "y", "z"]].to_numpy().T
    Xc, Yc, Zc = vcam

    # Keep only stars in front of camera and inside the 1024x1024 sensor bounds
    u_all = (W / 2.0) + (Xc * fpx) / Zc
    v_all = (W / 2.0) + (Yc * fpx) / Zc
    on_chip = (Zc > 0) & (u_all >= 0) & (u_all < W) & (v_all >= 0) & (v_all < W)

    visible_stars = cone_stars[on_chip]
    u_list = u_all[on_chip]
    v_list = v_all[on_chip]
    i_list = I0 * (10.0 ** (-0.4 * visible_stars["vmag"].to_numpy()))

    # 4. Render Sensor Image (Background Bias + Gaussian Read Noise + Star PSFs)
    image = rng.normal(loc=BG_BIAS, scale=READ_NOISE_SIGMA, size=(W, W))
    for u, v, I in zip(u_list, v_list, i_list):
        image += gaussian2dspread(i_grid, j_grid, u, v, I, SIGMA_PSF)

    image_uint8 = np.clip(image, 0, 255).astype(np.uint8)
    img_filename = f"{i:03d}.png"
    Image.fromarray(image_uint8, mode="L").save(os.path.join(DATA_PATH, img_filename))

    # 5. Record Ground Truth cleanly as JSON-serialized lists
    id_col = "hip" if "hip" in visible_stars.columns else visible_stars.columns[0]
    synth_data.at[i, "image_file"] = img_filename
    synth_data.at[i, "ra_deg"] = np.round(np.rad2deg(ra), 7)
    synth_data.at[i, "dec_deg"] = np.round(np.rad2deg(dec), 7)
    synth_data.at[i, "psi_deg"] = np.round(np.rad2deg(psi), 5)
    synth_data.at[i, "star_ids"] = json.dumps(visible_stars[id_col].tolist())
    synth_data.at[i, "true_centroids"] = json.dumps([u_list.tolist(), v_list.tolist()])

    # 6. Single-line Progress Bar
    percent = ((i + 1) / NUMBER) * 100
    filled = int(bar_length * (i + 1) // NUMBER)
    bar = "█" * filled + "-" * (bar_length - filled)
    logger.info(f"[{bar}] {percent:6.2f}% | Index: {i + 1}/{NUMBER}")

sys.stdout.write("\n")
handler.terminator = "\n"
logger.info("Synthetic dataset generation complete.")

csv_path = os.path.join(DATA_PATH, "synth_data.csv")
synth_data.to_csv(csv_path, index=False)
print(f"Saved {len(synth_data)} synthetic frames to '{csv_path}'.")