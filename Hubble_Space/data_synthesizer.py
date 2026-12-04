import numpy as np
import pandas as pd
import logging
##Due to Export restrictions real startracker data is not available publically. 
# To develop our algorithm, we therefore need to produce a synthetic dataset from the star catalouge data
RUN_MODE = "DEBUG"

logging.basicConfig(
    level=getattr(logging, RUN_MODE),
    format="%(levelname)s: %(message)s"
)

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
headings = ["ra_deg","dec_Deg","FOV","image"]
synth_data = pd.DataFrame(columns= headings)

##Select a random inclination to produce synthetic data from
#for i in range(1,500):
##calculate the centeral viewing angle, and the FOV range from which simulated data will be drawn up
ra = np.round(rng.uniform(0.0, 2*np.pi), 7)
dec = np.round(np.rad2deg(np.arcsin(rng.uniform(-1.0, 1.0))), 7)
psi = np.round(rng.uniform(0.0,2*np.pi),5)

logging.debug(f"Pointing vector: RA={ra}, Dec={dec},Psi = {psi}")  

##Setup the Camera Cordinate frame
vc = np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])

ra_range = np.array([ra+FOV,ra-FOV])
dec_range = np.array([dec-FOV,dec+FOV])

##Find stars in the catalouge that are present in the FOV
present_stars = star_catalogue[(star_catalogue["ra_deg"]>ra_range[0]) & (star_catalogue["ra_deg"]<ra_range[1]) 
                                & (star_catalogue["dec_deg"]>dec_range[0])& (star_catalogue["dec_deg"]>dec_range[1])]

logging.debug(f"Stars in FOV: {present_stars.size}")

##Form Image from Positions of stars from Catalog
for star in present_stars:
    ##shift the 


