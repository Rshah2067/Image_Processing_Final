import json
import os
import sys
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage

# Load Data Path
DATA_PATH = "Synthetic_Data/"
os.makedirs(DATA_PATH, exist_ok=True)

# Camera Constants
FOV = 14.0  # degrees
W = 1024    # pixels
fpx = (W / 2.0) / np.tan(np.deg2rad(FOV / 2.0))


def pointing_to_rotation(ra_deg, dec_deg, psi_deg):
    """Reconstruct ground-truth camera rotation matrix R = [xc; yc; zc] from pointing angles."""
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    psi = np.deg2rad(psi_deg)
    n = np.array([0.0, 0.0, 1.0])

    zc = np.array([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec),
    ])
    x0 = np.cross(n, zc)
    x0 /= np.linalg.norm(x0)
    y0 = np.cross(zc, x0)

    xc = np.cos(psi) * x0 + np.sin(psi) * y0
    yc = -np.sin(psi) * x0 + np.cos(psi) * y0
    return np.vstack([xc, yc, zc])


def solve_attitude_svd(cam_vectors, eci_vectors, weights=None):
    """
    Solve Wahba's problem using Markley's SVD method.
    Finds R in SO(3) minimizing sum(w_k * ||b_k - R @ r_k||^2).
    """
    n = len(cam_vectors)
    if n < 2:
        raise ValueError("At least 2 matched star pairs are required.")

    if weights is None:
        weights = np.ones(n, dtype=float)

    B = (cam_vectors * weights[:, None]).T @ eci_vectors

    U, _, Vt = np.linalg.svd(B)
    det_sign = np.linalg.det(U) * np.linalg.det(Vt)
    M = np.diag([1.0, 1.0, det_sign])

    return U @ M @ Vt


def rotation_to_pointing(R):
    """Extract (ra_deg, dec_deg, psi_deg) from camera rotation matrix R = [xc; yc; zc]."""
    xc, yc, zc = R[0], R[1], R[2]
    n = np.array([0.0, 0.0, 1.0])

    dec = np.arcsin(np.clip(zc[2], -1.0, 1.0))
    ra = np.mod(np.arctan2(zc[1], zc[0]), 2.0 * np.pi)

    x0 = np.cross(n, zc)
    x0 /= np.linalg.norm(x0)
    y0 = np.cross(zc, x0)

    psi = np.mod(np.arctan2(np.dot(xc, y0), np.dot(xc, x0)), 2.0 * np.pi)
    return np.rad2deg(ra), np.rad2deg(dec), np.rad2deg(psi)


def attitude_error_arcsec(R_est, R_true):
    """Compute total 3D angular attitude error in arcseconds."""
    R_err = R_est @ R_true.T
    cos_phi = np.clip((np.trace(R_err) - 1.0) / 2.0, -1.0, 1.0)
    return np.rad2deg(np.arccos(cos_phi)) * 3600.0


def detect_and_centroid(image, sigma_thresh=5.0, min_pixels=3, max_pixels=150):
    """Detect stars and compute sub-pixel intensity-weighted centroids."""
    bg = np.median(image)
    sigma_bg = 1.4826 * np.median(np.abs(image - bg))

    sub = np.maximum(0.0, image - bg)
    mask = sub > (sigma_thresh * sigma_bg)
    labels, num_features = ndimage.label(mask, structure=np.ones((3, 3)))

    if num_features == 0:
        return np.empty((0, 2)), np.empty(0)

    label_ids = np.arange(1, num_features + 1)
    areas = ndimage.sum(mask, labels, index=label_ids)
    valid_ids = label_ids[(areas >= min_pixels) & (areas <= max_pixels)]

    if len(valid_ids) == 0:
        return np.empty((0, 2)), np.empty(0)

    centroids_vu = ndimage.center_of_mass(sub, labels, index=valid_ids)
    fluxes = ndimage.sum(sub, labels, index=valid_ids)

    centroids_uv = np.array(centroids_vu)[:, ::-1]
    order = np.argsort(fluxes)[::-1]
    return centroids_uv[order], fluxes[order]


def centroids_to_unit_vectors(centroids_uv, width=W, focal_px=fpx):
    """Convert (N, 2) pixel centroids (u, v) into (N, 3) unit vectors in the camera frame."""
    if len(centroids_uv) == 0:
        return np.empty((0, 3), dtype=float)

    u = centroids_uv[:, 0]
    v = centroids_uv[:, 1]

    x_img = u - (width / 2.0)
    y_img = v - (width / 2.0)
    z_img = np.full_like(x_img, focal_px, dtype=float)

    vectors = np.column_stack([x_img, y_img, z_img])
    norms = np.linalg.norm(vectors, axis=1, keepdims=True)
    return vectors / norms


def build_catalog_lookup(star_catalogue, max_fov_deg=20.0):
    """Precompute ECI unit vectors, inter-star angle matrix, and sorted pair lookup table."""
    veci = star_catalogue[["x", "y", "z"]].to_numpy(dtype=float)
    veci = veci / np.linalg.norm(veci, axis=1, keepdims=True)

    cos_theta = np.clip(veci @ veci.T, -1.0, 1.0)
    inter_star_rad = np.arccos(cos_theta)
    np.fill_diagonal(inter_star_rad, 0.0)

    max_rad = np.deg2rad(max_fov_deg)
    upper_mask = np.triu(np.ones_like(inter_star_rad, dtype=bool), k=1)
    pair_mask = upper_mask & (inter_star_rad > 0.0) & (inter_star_rad <= max_rad)

    i_idx, j_idx = np.where(pair_mask)
    pair_angles = inter_star_rad[i_idx, j_idx]

    sort_order = np.argsort(pair_angles)
    sorted_angles = pair_angles[sort_order]
    sorted_pairs = np.column_stack([i_idx[sort_order], j_idx[sort_order]])

    return veci, inter_star_rad, sorted_angles, sorted_pairs


def match_stars(
    cam_vectors,
    inter_star_rad,
    sorted_angles,
    sorted_pairs,
    tol_arcsec=30.0,
    max_stars=15,
    min_consensus=3,
):
    """Match detected camera unit vectors to catalog indices via geometric voting + consistency check."""
    n_det = min(len(cam_vectors), max_stars)
    if n_det < 3:
        return np.empty(0, dtype=int), np.empty(0, dtype=int)

    vecs = cam_vectors[:n_det]
    cos_meas = np.clip(vecs @ vecs.T, -1.0, 1.0)
    measured_angles_rad = np.arccos(cos_meas)
    np.fill_diagonal(measured_angles_rad, 0.0)

    tol_rad = np.deg2rad(tol_arcsec / 3600.0)
    n_cat = len(inter_star_rad)
    votes = np.zeros((n_det, n_cat), dtype=np.int32)

    for a in range(n_det):
        for b in range(a + 1, n_det):
            theta = measured_angles_rad[a, b]
            lo = np.searchsorted(sorted_angles, theta - tol_rad, side="left")
            hi = np.searchsorted(sorted_angles, theta + tol_rad, side="right")

            if lo >= hi:
                continue

            cand_i = sorted_pairs[lo:hi, 0]
            cand_j = sorted_pairs[lo:hi, 1]

            np.add.at(votes[a], cand_i, 1)
            np.add.at(votes[a], cand_j, 1)
            np.add.at(votes[b], cand_i, 1)
            np.add.at(votes[b], cand_j, 1)

    best_cat_per_det = np.argmax(votes, axis=1)
    best_votes = votes[np.arange(n_det), best_cat_per_det]
    ranked_det = np.argsort(best_votes)[::-1]

    best_clique_det = []
    best_clique_cat = []

    for seed_det in ranked_det:
        if best_votes[seed_det] < 2:
            break

        seed_cat = best_cat_per_det[seed_det]
        clique_det = [seed_det]
        clique_cat = [seed_cat]

        for cand_det in ranked_det:
            if cand_det == seed_det or best_votes[cand_det] < 2:
                continue
            cand_cat = best_cat_per_det[cand_det]

            if cand_cat in clique_cat:
                continue

            consistent = True
            for acc_det, acc_cat in zip(clique_det, clique_cat):
                err = abs(
                    measured_angles_rad[cand_det, acc_det]
                    - inter_star_rad[cand_cat, acc_cat]
                )
                if err > tol_rad:
                    consistent = False
                    break

            if consistent:
                clique_det.append(cand_det)
                clique_cat.append(cand_cat)

        if len(clique_det) > len(best_clique_det):
            best_clique_det = clique_det
            best_clique_cat = clique_cat

    if len(best_clique_det) < min_consensus:
        return np.empty(0, dtype=int), np.empty(0, dtype=int)

    order = np.argsort(best_clique_det)
    return (
        np.array(best_clique_det, dtype=int)[order],
        np.array(best_clique_cat, dtype=int)[order],
    )


# ==============================================================================
# Run Full 500-Frame Attitude Determination & Error Evaluation
# ==============================================================================
if __name__ == "__main__":
    star_catalogue = pd.read_csv("hipparcos_nav_catalog.csv")
    veci, inter_star_rad, sorted_angles, sorted_pairs = build_catalog_lookup(
        star_catalogue, max_fov_deg=np.hypot(FOV, FOV) + 0.5
    )
    id_col = "hip" if "hip" in star_catalogue.columns else star_catalogue.columns[0]

    verification = pd.read_csv(os.path.join(DATA_PATH, "synth_data.csv"))
    num_frames = min(500, len(verification))
    bar_length = 20
    records = []

    # Support either degree-labeled or legacy column names in synth_data.csv
    ra_col = "ra_deg" if "ra_deg" in verification.columns else "ra"
    dec_col = "dec_deg" if "dec_deg" in verification.columns else "dec"
    psi_col = "psi_deg" if "psi_deg" in verification.columns else "psi"

    for frame_idx in range(num_frames):
        row = verification.iloc[frame_idx]
        img_name = (
            row["image_file"]
            if "image_file" in verification.columns and pd.notna(row["image_file"])
            else f"{frame_idx:03d}.png"
        )
        img_path = os.path.join(DATA_PATH, img_name)
        if not os.path.exists(img_path):
            img_path = os.path.join(DATA_PATH, f"{frame_idx}.png")

        image = np.array(Image.open(img_path))

        # 1. Detect centroids & transform to camera unit vectors
        centroid_uv, fluxes = detect_and_centroid(image)
        cam_vectors = centroids_to_unit_vectors(centroid_uv)

        # 2. Match against catalog
        det_idx, cat_idx = match_stars(
            cam_vectors,
            inter_star_rad,
            sorted_angles,
            sorted_pairs,
            tol_arcsec=30.0,
            max_stars=15,
            min_consensus=3,
        )

        # Check how many matched IDs belong to the true frame star list (if available)
        n_matched = len(det_idx)
        n_id_correct = np.nan
        if "star_ids" in verification.columns and pd.notna(row["star_ids"]):
            gt_ids = set(json.loads(row["star_ids"]))
            matched_ids = star_catalogue.iloc[cat_idx][id_col].to_numpy()
            n_id_correct = int(sum(1 for sid in matched_ids if sid in gt_ids))

        # 3. Solve Wahba's problem & compare against ground-truth attitude
        gt_ra = float(row[ra_col])
        gt_dec = float(row[dec_col])
        gt_psi = float(row[psi_col])
        R_true = pointing_to_rotation(gt_ra, gt_dec, gt_psi)

        if n_matched >= 3:
            matched_cam = cam_vectors[det_idx]
            matched_eci = veci[cat_idx]
            matched_weights = fluxes[det_idx]  # Weight brighter, higher-SNR stars more heavily

            R_est = solve_attitude_svd(matched_cam, matched_eci, weights=matched_weights)
            est_ra, est_dec, est_psi = rotation_to_pointing(R_est)
            err_arcsec = attitude_error_arcsec(R_est, R_true)

            # Separate cross-boresight pointing error vs. roll error around boresight
            boresight_cos = np.clip(np.dot(R_est[2], R_true[2]), -1.0, 1.0)
            boresight_err_arcsec = np.rad2deg(np.arccos(boresight_cos)) * 3600.0
            roll_err_arcsec = abs(((est_psi - gt_psi + 180.0) % 360.0) - 180.0) * 3600.0
            solved = True
        else:
            est_ra = est_dec = est_psi = np.nan
            err_arcsec = boresight_err_arcsec = roll_err_arcsec = np.nan
            solved = False

        records.append({
            "frame": frame_idx,
            "image_file": img_name,
            "solved": solved,
            "detected_blobs": len(centroid_uv),
            "matched_stars": n_matched,
            "id_verified": n_id_correct,
            "gt_ra_deg": gt_ra,
            "gt_dec_deg": gt_dec,
            "gt_psi_deg": gt_psi,
            "est_ra_deg": est_ra,
            "est_dec_deg": est_dec,
            "est_psi_deg": est_psi,
            "total_err_arcsec": err_arcsec,
            "boresight_err_arcsec": boresight_err_arcsec,
            "roll_err_arcsec": roll_err_arcsec,
        })

        # 4. Interspersed per-frame telemetry + pinned status bar
        status_str = (
            f"Err: {err_arcsec:6.2f}\" (Bore: {boresight_err_arcsec:5.2f}\", Roll: {roll_err_arcsec:6.2f}\")"
            if solved
            else "UNSOLVED (<3 matches)"
        )
        telemetry = (
            f"Frame {frame_idx:03d} | Det: {len(centroid_uv):2d} | Matched: {n_matched:2d} | {status_str}"
        )
        sys.stdout.write(f"\r\033[K{telemetry}\n")

        done = frame_idx + 1
        percent = (done / num_frames) * 100.0
        filled = int(bar_length * done // num_frames)
        bar = "█" * filled + "-" * (bar_length - filled)
        sys.stdout.write(f"[{bar}] {percent:6.2f}% | Frame: {done}/{num_frames}")
        sys.stdout.flush()

    sys.stdout.write("\n")

    # 5. Save full results DataFrame and report dataset-wide summary
    results_df = pd.DataFrame(records)
    results_path = os.path.join(DATA_PATH, "attitude_results.csv")
    results_df.to_csv(results_path, index=False)

    solved_df = results_df[results_df["solved"]]
    solve_rate = (len(solved_df) / num_frames) * 100.0

    print("\n" + "=" * 65)
    print(f"500-Frame Star Tracker Attitude Evaluation Summary")
    print("=" * 65)
    print(f"Lost-in-Space Solve Rate : {len(solved_df)}/{num_frames} ({solve_rate:.2f}%)")
    print(f"Mean Matched Stars/Frame : {results_df['matched_stars'].mean():.2f}")
    print(f"Total 3D Attitude Error  : Mean = {solved_df['total_err_arcsec'].mean():.2f}\" | "
          f"Median = {solved_df['total_err_arcsec'].median():.2f}\" | "
          f"95th Pct = {np.nanpercentile(solved_df['total_err_arcsec'], 95):.2f}\"")
    print(f"Cross-Boresight Error    : Mean = {solved_df['boresight_err_arcsec'].mean():.2f}\" | "
          f"Median = {solved_df['boresight_err_arcsec'].median():.2f}\"")
    print(f"Roll-Around-Boresight Err: Mean = {solved_df['roll_err_arcsec'].mean():.2f}\" | "
          f"Median = {solved_df['roll_err_arcsec'].median():.2f}\"")
    print(f"Results saved to         : {results_path}")