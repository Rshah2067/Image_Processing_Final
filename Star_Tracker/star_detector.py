import ast
import json
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage
from scipy.spatial import cKDTree
from tqdm import tqdm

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

def parse_centroids(cell_value):
    """Unpack (gt_u, gt_v) from either JSON string or '(array([...]), array([...]))'."""
    if isinstance(cell_value, (tuple, list)):
        return np.asarray(cell_value[0], dtype=float), np.asarray(cell_value[1], dtype=float)
    try:
        u_list, v_list = json.loads(cell_value)
    except (json.JSONDecodeError, TypeError):
        clean_str = re.sub(r"array\((.*?)\)", r"\1", str(cell_value), flags=re.DOTALL)
        u_list, v_list = ast.literal_eval(clean_str)
    return np.asarray(u_list, dtype=float), np.asarray(v_list, dtype=float)


def verify_centroids(det_uv, gt_uv, max_dist=3.0):
    """
    Match detected centroids to ground-truth positions within `max_dist` pixels
    and compute sub-pixel error metrics.
    """
    n_det = len(det_uv)
    n_gt = len(gt_uv)

    if n_det == 0 or n_gt == 0:
        return {
            "matched": 0,
            "false_positives": n_det,
            "missed_stars": n_gt,
            "rmse_px": np.nan,
            "mean_err_px": np.nan,
            "max_err_px": np.nan,
            "du": np.empty(0),
            "dv": np.empty(0),
            "radial_err": np.empty(0),
            "matched_det": np.empty((0, 2)),
            "matched_gt": np.empty((0, 2)),
        }

    # Nearest-neighbor lookup from each detection to the closest ground-truth star
    tree = cKDTree(gt_uv)
    dists, gt_indices = tree.query(det_uv, distance_upper_bound=max_dist)

    valid_match = np.isfinite(dists)
    matched_det = det_uv[valid_match]
    matched_gt = gt_uv[gt_indices[valid_match]]
    radial_err = dists[valid_match]

    du = matched_det[:, 0] - matched_gt[:, 0]
    dv = matched_det[:, 1] - matched_gt[:, 1]

    return {
        "matched": len(radial_err),
        "false_positives": int(np.sum(~valid_match)),
        "missed_stars": n_gt - len(np.unique(gt_indices[valid_match])),
        "rmse_px": float(np.sqrt(np.mean(radial_err**2))) if len(radial_err) > 0 else np.nan,
        "mean_err_px": float(np.mean(radial_err)) if len(radial_err) > 0 else np.nan,
        "max_err_px": float(np.max(radial_err)) if len(radial_err) > 0 else np.nan,
        "du": du,
        "dv": dv,
        "radial_err": radial_err,
        "matched_det": matched_det,
        "matched_gt": matched_gt,
    }

NUM_FRAMES = 500
##Dataframe for holding error rates
error_rates = pd.DataFrame(index=range(NUM_FRAMES),columns=["Frame","Found","Total","Matched","False_Positives","Missed_Stars","RMSE_PX","Mean_Err_Px","Max_Err_Px"])

for  frame_idx in range(NUM_FRAMES):
    verification = pd.read_csv(os.path.join(DATA_PATH, "synth_data.csv"))

    img_name = verification.at[frame_idx, "image_file"] if "image_file" in verification.columns else f"{frame_idx}.png"
    image = np.array(Image.open(os.path.join(DATA_PATH, img_name)))

    centroid_uv, fluxes = detect_and_centroid(image)
    det_u, det_v = centroid_uv.T

    gt_u, gt_v = parse_centroids(verification.at[frame_idx, "true_centroids"])
    gt_uv = np.column_stack([gt_u, gt_v])

    metrics = verify_centroids(centroid_uv, gt_uv, max_dist=3.0)
    error_rates.loc[frame_idx] = {
        "Frame": frame_idx,
        "Found": metrics["matched"],
        "Total": len(gt_uv),
        "False_Positives": metrics["false_positives"],
        "Missed_Stars": metrics["missed_stars"],
        "RMSE_PX": metrics["rmse_px"],
        "Mean_Err_Px": metrics["mean_err_px"],
        "Max_Err_Px": metrics["max_err_px"],
    }

    
    tqdm.write(
        f"Frame {frame_idx:03d} | Matched: {metrics['matched']}/{len(gt_uv)} | "
        f"FP: {metrics['false_positives']} | Missed: {metrics['missed_stars']} | "
        f"RMSE: {metrics['rmse_px']:.4f} px | Mean: {metrics['mean_err_px']:.4f} px | "
        f"Max: {metrics['max_err_px']:.4f} px"
    )

error_rates.to_csv("detection_error.csv")
print("Completed Run: Average Metrics")
total_gt = error_rates['Matched'] + error_rates['Missed_Stars']

tqdm.write(
    f"Matched: {np.nanmean(error_rates['Matched'] / total_gt):.2%} | "
    f"FP: {np.nanmean(error_rates['False_Positives']):.2f} | "
    f"Missed: {np.nanmean(error_rates['Missed_Stars']):.2f} | "
    f"RMSE: {np.nanmean(error_rates['RMSE_PX']):.4f} px | "
    f"Mean: {np.nanmean(error_rates['Mean_Err_Px']):.4f} px | "
    f"Max: {np.nanmean(error_rates['Max_Err_Px']):.4f} px"
)
# # --- Plot Detections, Ground Truth & Error Vectors ---
# fig, ax = plt.subplots(figsize=(8, 8))
# ax.imshow(image, cmap="gray", vmin=0, vmax=255, origin="upper")

# ax.scatter(
#     det_u, det_v,
#     s=120,
#     facecolors="none",
#     edgecolors="lime",
#     linewidths=1.2,
#     label="Detected Centroids",
# )

# ax.scatter(
#     gt_u, gt_v,
#     s=60,
#     marker="+",
#     color="cyan",
#     linewidths=1.0,
#     label="Ground Truth",
# )

# # Annotate each matched star with its rank and radial error in pixels
# for idx, ((u, v), err) in enumerate(zip(metrics["matched_det"], metrics["radial_err"])):
#     ax.annotate(
#         f"#{idx} ({err:.2f}px)",
#         xy=(u, v),
#         xytext=(6, -6),
#         textcoords="offset points",
#         color="yellow",
#         fontsize=8,
#     )

# ax.legend(loc="upper right")
# ax.set_xlabel("u (pixels)")
# ax.set_ylabel("v (pixels)")
# ax.set_title(f"Star Tracker Centroid Verification (RMSE = {metrics['rmse_px']:.3f} px)")
# plt.tight_layout()
# plt.savefig("annotated_frame.png", dpi=200)
# plt.show()