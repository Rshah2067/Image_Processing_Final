from PIL import Image

import logging
import logging
import sys
import time
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
##Due to Export restrictions real startracker data is not available publically. 
# To develop our algorithm, we therefore need to produce a synthetic dataset from the star catalouge data
DATA_PATH = "Synthetic_Data/"
logger = logging.getLogger("DataGenerator")
logger.setLevel(logging.INFO)
handler = logging.StreamHandler(sys.stdout)
handler.terminator = ""  # Prevent automatic newlines
formatter = logging.Formatter("\r%(asctime)s - %(message)s", datefmt="%H:%M:%S")
handler.setFormatter(formatter)
logger.addHandler(handler)
bar_length =15
##Helper Functions
def gaussian2dspread(i, j, u, v, I, sigma_psf):
    """
    Calculate the 2D Gaussian PSF intensity across pixel coordinate grids (i, j)
    centered at sub-pixel coordinates (u, v).
    """
    norm = I / (2.0 * np.pi * sigma_psf**2)
    exponent = -((j - u)**2 + (i - v)**2) / (2.0 * sigma_psf**2)
    return norm * np.exp(exponent)
##Amount of data
NUMBER = 500
##Setup Database fo generated data
synth_data = pd.DataFrame(index = range(NUMBER),columns= ["Image","ra","dec","psi","stars","true_centroids"])
##Brightness limit for stars 
VLIM = 6
##Set the flux zero point such that the SNR from ou r
SNR = 10
##Sigma PSF sets how outof focus the camera is set, we want stars to spread out around 3x3 pixels  to allow sub pixel centroiding
SIGMA_PSF = 1.5
##Calculate minimum values for the Gaussian Point Spread function
Pmin = SNR*2
I0 = Pmin*2*np.pi*(SIGMA_PSF**2)*np.pow(10,.4*VLIM)

##Camera Sensor Information
FOV = 14 ##14x14 degrees
W = 1024 ##1024x1024 pixels
fpx = (W/2)/(np.tan(np.deg2rad(FOV/2)))
##normal Vector to define camera axis
n = np.array([0,0,1])

star_catalogue = pd.read_csv("hipparcos_nav_catalog.csv")
logging.info("Loaded Star Catalog")
rng = np.random.default_rng()


##Pandas DB to hold the produced data

##Select a random inclination to produce synthetic data from
for i in range(1,NUMBER):
    ##calculate the centeral viewing angle, and the FOV range from which simulated data will be drawn up
    ra = np.round(rng.uniform(0.0, 2*np.pi), 7)
    dec = np.round(np.rad2deg(np.arcsin(rng.uniform(-1.0, 1.0))), 7)
    psi = np.round(rng.uniform(0.0,2*np.pi),5)

    logging.debug(f"Pointing vector: RA={ra}, Dec={dec},Psi = {psi}")  

    ##Setup the Camera Cordinate frame
    ##define the boresight vector
    zc = np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])
    ##define the x0 and y0 (unrolled camera vectors)
    x0 = np.cross(n,zc)/(np.linalg.norm(np.cross(n,zc)))
    y0 = np.cross(zc,x0)
    ##roll camera along boresight to align camera to the psi rotation
    xc = np.cos(psi)*x0 + np.sin(psi)*y0
    yc = np.sin(psi)*x0 + np.cos(psi)*y0
    ##define rotation matrix to transform into the camera from
    R = np.vstack([xc, yc, zc])
    half_diag_rad = np.deg2rad(np.hypot(FOV, FOV) / 2.0 + 0.5)
    cos_sep = star_catalogue[["x", "y", "z"]].to_numpy() @ zc
    present_stars = star_catalogue[cos_sep >= np.cos(half_diag_rad)]
    num_stars = len(present_stars)

    logging.debug(f"Stars in FOV: {present_stars.size}")

    ##define camera image
    image = np.zeros((W,W))
    i_grid, j_grid = np.indices(image.shape)

    ##list of centroid of each star
    u_list = np.zeros(num_stars)
    v_list = np.zeros(num_stars)
    i_list = np.zeros(num_stars)
    ##Form Image from Positions of stars from Catalog
    for idx, star in enumerate(present_stars.itertuples()):
        ##transform the star into the camera frame via  rotation matrix
        ##vector pointing from the ECI cordinate frame
        veci = np.array([star.x,star.y,star.z])
        ##vector in the camera frame
        vcam = R @ veci
        Xc, Yc, Zc = vcam
        ##For each star preform a pinhole projection into the camera frame
        ximg = (Xc*fpx)/Zc
        yimg = (Yc*fpx)/Zc
        ##transform into pixels refrenced to the top left corner
        u_list[idx] = (W/2)+ximg
        v_list[idx] = (W/2)+yimg
        i_list[idx] = I0*np.pow(10,-.4*star.vmag)

    for u, v, I in zip(u_list, v_list, i_list):
        image += gaussian2dspread(i_grid, j_grid, u, v, I, SIGMA_PSF)
    
    ##Save Image
    image_uint8 = np.clip(image, 0, 255).astype(np.uint8)
    img_pil = Image.fromarray(image_uint8, mode="L")  # "L" = 8-bit greyscale
    img_pil.save(DATA_PATH + str(i) + ".png")
    ##store all info in dataset
    synth_data.at[i, "ra"] = ra
    synth_data.at[i, "dec"] = dec
    synth_data.at[i,"stars"] = present_stars
    synth_data.at[i, "true_centroids"] = (u_list,v_list)

    # Calculate progress
    percent = (i / NUMBER) * 100
    filled = int(bar_length * i // NUMBER)
    bar = "█" * filled + "-" * (bar_length - filled)
    logger.info(f"[{bar}] {percent:6.2f}% | Index: {i}/{NUMBER}")
    sys.stdout.write("\n")
    handler.terminator = "\n"



logger.info("Synthetic dataset generation complete.")
synth_data.to_csv(DATA_PATH + "synth_data.csv", index=False)
print(f"Saved {len(synth_data)} synthetic frames to 'synth_data.csv'.")