import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage
from PIL import Image
DATA_PATH = "Synthetic_Data/"
##to detect blobs look for the brightest pixel in the image then do centroiding
def detect_and_centroid(image, sigma_tresh = 5.0, min_pixels = 3, max_pixels = 150):
    """
    Detect Stars and use subpixel tresholding to find position of stars in image
    """    
    bg = np.median(image)
    sigma_bg = 1.4826 * np.median(np.abs(image-bg))

    ##Threshold all pixholds that are above the background
    sub = np.maximum(0.0,image - bg)
    mask = sub > (sigma_tresh * sigma_bg)
    labels, num_features = ndimage.label(mask,structure = np.ones((3,3)))

    if num_features == 0:
        return np.empty((0,2),np.empty(0))
    ##remove nosie and hot pixels
    label_ids = np.arange(1,num_features+1)
    areas = ndimage.sum(mask, labels, index=label_ids)
    valid_ids = label_ids[(areas >= min_pixels) & (areas <= max_pixels)]
    
    #calculate subpixel tresholding
    centroids_vu = ndimage.center_of_mass(sub, labels, index=valid_ids)
    fluxes = ndimage.sum(sub, labels, index=valid_ids)
    
    # Flip (v, u) -> (u, v) and sort brightest-first
    centroids_uv = np.array(centroids_vu)[:, ::-1]
    order = np.argsort(fluxes)[::-1]
    return centroids_uv[order], fluxes[order]

##load in ground truth dataset
verification = pd.read_csv(DATA_PATH + "synth_data.csv")

image = np.array(Image.open("Synthetic_Data/1.png"))

##find centroids
centroid_uv, fluxes = detect_and_centroid(image)
det_u, det_v = centroid_uv.T
fig, ax = plt.subplots(figsize=(8, 8))
ax.imshow(image, cmap="gray", vmin=0, vmax=255, origin="upper")

# 1. Mark detected centroids with open circles (easy to see the star PSF inside)
ax.scatter(
    det_u, det_v,
    s=120,                # Circle size
    facecolors="none",    # Hollow interior so you can inspect the star underneath
    edgecolors="lime",
    linewidths=1.2,
    label="Detected Centroids"
)
gt_u, gt_v = verification["true_centroids"]
# 2. (Optional) Overlay ground-truth positions with '+' crosshairs to check error
ax.scatter(
    gt_u, gt_v,
    s=60,
    marker="+",
    color="cyan",
    linewidths=1.0,
    label="Ground Truth"
)

# 3. Add text annotations (e.g., HIP catalog ID or rank) next to each star
for idx, (u, v) in enumerate(zip(det_u, det_v)):
    ax.annotate(
        f"#{idx}",
        xy=(u, v),
        xytext=(6, -6),              # Offset 6 pts right, 6 pts up so text doesn't cover the star
        textcoords="offset points",
        color="yellow",
        fontsize=8
    )

ax.legend(loc="upper right")
ax.set_xlabel("u (pixels)")
ax.set_ylabel("v (pixels)")
ax.set_title("Star Tracker Centroid Detections")
plt.tight_layout()

# Save annotated figure (or call plt.show() for interactive zoom)
plt.savefig("annotated_frame.png", dpi=200)
plt.show()
