# Design of a Star Tracking Algorithm

Charlie Sands and Rohan Shah

Fall 2026 Image Processing Final Project

Franklin W. Olin College of Engineering

December 13, 2026

---

## 1. Introduction

### 1.1 Project Overview
Star trackers are the highest-accuracy attitude determination sensors used on modern spacecraft, capable of estimating three-axis inertial orientation to within arcseconds. Readings from star tracker measurements are combined with information from a spacecraft's built-in inertial platform, as well as ground- or space-based radio-location measurements, to determine the craft's position and orientation. The star tracking attitude determination pipeline consists of four primary stages:

1. Star Identification
2. Centroid Identification
3. Star Pattern Matching
4. Attitude Estimation

Because angular error in the final attitude solution scales directly with centroiding error in the focal plane, the accuracy and robustness of the first stages govern the performance ceiling of the entire system. This project implements and evaluates an end-to-end star-field simulation and sub-pixel centroiding pipeline in Python. The system is referenced to use camera hardware commonly found on cubesat class satellites. With further refinement, this software could be brought closer to the performance of state-of-the-art localization platforms used on communications satellites, research spacecraft, and human-rated space capsules.

### 1.2 Motivation
This project topic was selected based on the team's long-standing interest in space exploration for research, communications, and Earth monitoring. A strong understanding of how spacecraft determine their orientation is essential for understanding the design decisions that go into a space system as a whole. Because the team intends to pursue careers in the space exploration field after graduation, this project stood out as an important step toward understanding the vehicles we hope to work on in the future.

---

## 2. Literature Review

### 2.1 Foundational Star Tracker Architecture
The presented star tracking algorithm and architecture are based on the design outlined in the NASA- and RPI-authored paper *Design and Performance of an Open-Source Star Tracker Algorithm on Commercial Off-the-Shelf Cameras and Computers* by Pedrotty et al. (2020) [1]. Commercial star trackers typically cost tens of thousands of dollars and have long lead times, which is prohibitive for low-budget CubeSat missions [2, 3]. Pedrotty et al. demonstrated that an open-source Python pipeline running on commercial off-the-shelf (COTS) cameras and single-board computers (such as a Raspberry Pi 3B+ or Odroid XU4Q) can achieve attitude accuracy better than $0.5^\circ$ within a few seconds[2, 3, 11].

Their architecture splits the system into an **offline workflow** (precomputing the star catalog, dark frame, and lens distortion map) and an **online workflow** that runs in real time[4, 5]. The online pipeline de-noises and undistorts the raw camera image, extracts sub-pixel star centroids, converts those coordinates into 3D bearing vectors, matches the star pattern against an onboard catalog, and computes the spacecraft's attitude [4].

### 2.2 De-noising and Image Preprocessing
Raw images from CMOS and CCD sensors contain fixed-pattern noise (FPN), read noise, and optical lens distortion that can obscure dim stars or bias their measured positions[5, 6]. In image processing, spatial filtering and background subtraction are standard tools for separating small, bright point sources from background noise.

Pedrotty et al. handle FPN by subtracting a precomputed **dark frame**—an image capturing the sensor's baseline noise when no light hits the detector[5, 6]. When a camera lacks a mechanical shutter, the dark frame is approximated by taking the pixel-wise median across an ensemble of random star-field images, an approach also used on the Orion Optical Navigation (OPNAV) camera (Christian et al., 2016)[5, 6]. After dark-frame subtraction, lens distortion is corrected using the Brown distortion model (Brown, 1966; Conrady, 1919), which maps distorted pixel coordinates back to an ideal pinhole geometry[6]. In our synthetic pipeline, where lens distortion and FPN are absent, we apply a robust statistical background estimator (the image median and Median Absolute Deviation) to isolate star pixels from Gaussian read noise.

### 2.3 Star Detection and Centroiding
Once an image is preprocessed, the algorithm must locate candidate stars with sub-pixel accuracy. As noted by Liebe (2002) and Pedrotty et al., star tracker optics are intentionally slightly defocused so that each star's light spreads across a small cluster of pixels, forming a Gaussian-like point spread function (PSF)[6]. Spreading the light over multiple pixels allows the centroid to be estimated far more accurately than the $\pm 0.5\text{ px}$ limit of a single-pixel dot.

Following Lang et al. (2010), Pedrotty et al. detect candidate stars by applying a median filter, subtracting the filtered image from the original, and searching for contiguous bright regions of a specified size[6]. For each valid region, the sub-pixel position is computed using the **center of intensity** (center of mass) method, which is both computationally inexpensive and robust against noise (Benhacine, 2017)[6]. Finally, these 2D pixel coordinates $(u_i, v_i)$ are converted into 3D unit bearing vectors in the camera frame using the pinhole camera model (Ma et al., 2003; Christian, 2017)[6, 7].

### 2.4 Constellation Matching
To determine where the camera is pointing in "lost-in-space" mode (with no prior attitude estimate), the detected star bearings must be matched against a known star catalog[2, 7]. Pedrotty et al. use the **Hipparcos Catalogue** (ESA, 1997), which provides star positions in the International Celestial Reference Frame (ICRF)[5]. Because a small star tracker cannot see very faint stars, the catalog is filtered to remove stars dimmer than a limiting apparent magnitude[5].

Offline, the angular separation $\theta_{ij} = \cos^{-1}(\mathbf{v}_i^T \mathbf{v}_j)$ is precomputed for every unique pair of catalog stars that could fit within the camera's field of view (FOV)[5]. These inter-star angles are indexed using the **$k$-vector** range-searching structure (Mortari & Neta, 2000) so that matching pairs can be retrieved rapidly[5]. Online, Pedrotty et al. use a triangle-matching search based on the Pyramid and REFLID algorithms (Mortari et al., 2004; Arnas et al., 2017; Ertl & Christian, 2019)[7]. The algorithm takes three candidate stars ($A$, $B$, $C$), computes their three inter-star angles ($AB$, $BC$, $AC$), queries the $k$-vector table for each angle, and checks whether a unique triangle of catalog stars satisfies all three angular constraints simultaneously[7]. The angles between stars in the sky do not change with attitude due to parallax, as the distance to the stars is incredibly large (light years). 

### 2.5 Attitude Estimation
Once a set of candidate stars is matched to catalog stars, the spacecraft's orientation is found by solving Wahba's problem (Wahba, 1965) which seeks to find the $3 \times 3$ rotation matrix that best aligns the measured camera-frame bearing vectors with the corresponding inertial-frame catalog vectors [4, 7].

Pedrotty et al. solve Wahba's problem using Singular Value Decomposition (SVD) (Markley, 1988), which directly yields the attitude matrix [7]. SVD is utilized to minimize the least squares risidual error between projected vectors and cataloged star vectors. To confirm that the triangle match is not a false positive, the algorithm uses this candidate attitude matrix to project all remaining detected star bearings into the inertial frame and checks how many align with catalog stars within a tight angular tolerance [7]. If the number of verified matches exceeds a set threshold, the attitude solution is accepted [7].

### 2.6 Data Sources and Synthetic Images
Validating a star tracker requires test imagery paired with accurate ground-truth star positions and attitudes. Pedrotty et al. tested their software using imagery from the Houston Orion Test Hardware (HOTH) rig and the International Space Station Detailed Test Objective (ISS DTO), where calibrated cameras and truth data were available [8, 9].

Initially, our team planned to use real space imagery retrieved from the Mikulski Archive for Space Telescopes (MAST) via the `astroquery` Python library, targeting Hubble Space Telescope (HST) observations. However, as detailed in Section 4.3, deep-sky telescope imagery proved unsuitable for wide-FOV star tracking. We therefore researched synthetic star-field generation: projecting Hipparcos catalog stars onto a virtual $1024 \times 1024$ sensor with a 20 degree FOV. We utilized a pinhole camera model, scaling star brightness by visual magnitude, rendering each star as a 2D Gaussian PSF, and adding realistic background bias and Gaussian read noise. This approach gives us exact sub-pixel ground truth for every frame while mimicking the optical behavior of a real CubeSat star tracker.

---

## 3. Problem Statement

Based on our initial research into the cost and complexity of commercial star trackers and the COTS-based approach demonstrated by Pedrotty et al. we originally asked: Can a simple, open-source star tracker that satisfies the navigational requirements of a small research-grade CubeSat be developed and validated in Python using real in-space imagery?

Early testing with Hubble Space Telescope imagery revealed that narrow-FOV deep-sky photos lack the wide star fields, clean backgrounds, and known sub-pixel ground truth needed to benchmark a star tracker algorithm. To isolate and rigorously evaluate our image-processing and attitude-determination pipeline without unmodeled telescope distortion or missing truth data, we pivoted to a physics-based synthetic star-field generator built from the Hipparcos catalog.

This pivot led to our refined problem statement: *Can an open-source Python star-tracking pipeline be designed and validated on  sampled synthetic Hipparcos star fields to achieve sub-pixel centroiding accuracy and arcsecond-level attitude estimation?*

---

## 4. Implementation

### 4.1 Synthetic Star-Field Generation

To test our star detector and attitude solver across the entire celestial sphere, `data_synthesizer.py` generates 500 synthetic $1024 \times 1024$ pixel star-field images with a $14.0^\circ \times 14.0^\circ$ field of view. For each frame, the simulator picks a random 3D camera orientation, filters the Hipparcos catalog to stars within the camera's boresight, projects those stars onto the 2D sensor plane, and renders each star as a blurred Gaussian spot over a noisy background.

#### 4.1.1 Uniform Attitude Sampling and Camera Frame Construction
To ensure the 500 test frames cover the sky evenly without clustering near the poles, the camera's right ascension ($\alpha$), declination ($\delta$), and roll angle ($\psi$) are sampled randomly as:

$$\alpha = \text{rand}(0, 2\pi), \quad \delta = \arcsin(\text{rand}(-1, 1)), \quad \psi = \text{rand}(0, 2\pi)$$

![](/home/rohan/Downloads/2390a2c7-6606-4e92-a56a-f8bb923e0f96.jpeg)

*Figure 1: ENI reference frame.*

From $\alpha$ and $\delta$, we compute the camera boresight unit vector $\mathbf{z}_c$ in the Earth-Centered Inertial (ECI) frame:

$$\mathbf{z}_c = \begin{bmatrix} \cos\delta \cos\alpha \\ \cos\delta \sin\alpha \\ \sin\delta \end{bmatrix}$$

Using the celestial north pole $\mathbf{n} = [0, 0, 1]^T$ as a reference, we build a perpendicular right-handed coordinate frame $(\mathbf{x}_0, \mathbf{y}_0, \mathbf{z}_c)$ and rotate it by the roll angle $\psi$ to get the final camera axes:

$$\mathbf{x}_0 = \frac{\mathbf{n} \times \mathbf{z}_c}{\Vert{}\mathbf{n} \times \mathbf{z}_c\Vert{}}, \quad \mathbf{y}_0 = \mathbf{z}_c \times \mathbf{x}_0$$

$$\mathbf{x}_c = \cos\psi\,\mathbf{x}_0 + \sin\psi\,\mathbf{y}_0, \quad \mathbf{y}_c = -\sin\psi\,\mathbf{x}_0 + \cos\psi\,\mathbf{y}_0$$

Stacking these three unit vectors as rows gives the $3 \times 3$ rotation matrix $\mathbf{R} = [\mathbf{x}_c,\; \mathbf{y}_c,\; \mathbf{z}_c]^T$, which rotates any star vector from the inertial catalog frame into the camera frame.

#### 4.1.2 3D Cone Filtering and Pinhole Projection
Projecting the entire Hipparcos catalog for every frame is unnecessary. Instead, we first keep only stars whose angle from the boresight $\mathbf{z}_c$ is within the sensor's half-diagonal plus a $0.5^\circ$ safety margin:

$$\mathbf{v}_i \cdot \mathbf{z}_c \ge \cos\left(\frac{\sqrt{\text{FOV}^2 + \text{FOV}^2}}{2} + 0.5^\circ\right)$$

Each surviving star vector $\mathbf{v}_i$ is rotated into the camera frame via $\mathbf{v}_{\text{cam}} = [X_c, Y_c, Z_c]^T = \mathbf{R}\mathbf{v}_i$. For a sensor of width $W = 1024\text{ px}$ and $\text{FOV} = 14.0^\circ$, the focal length in pixels is:

$$f_{\text{px}} = \frac{W / 2}{\tan(\text{FOV} / 2)} \approx 4169.65\text{ px}$$

Stars in front of the camera ($Z_c > 0$) are projected onto pixel coordinates $(u, v)$ using the pinhole camera model:

$$u = \frac{W}{2} + f_{\text{px}}\frac{X_c}{Z_c}, \quad v = \frac{W}{2} + f_{\text{px}}\frac{Y_c}{Z_c}$$

Only stars landing inside the sensor bounds ($0 \le u < W$ and $0 \le v < W$) are kept as ground truth for that frame.

#### 4.1.3 Radiometric Flux Scaling and 2D Gaussian PSF
In astronomy, a star's visual magnitude $V$ is logarithmic, so its total brightness (flux) $I$ follows Pogson's ratio:

$$I(V) = I_0 \cdot 10^{-0.4 V}$$

We calibrate the reference flux $I_0$ so that the dimmest star we want to detect ($V_{\text{lim}} = 6.0$) has a peak pixel brightness of $P_{\min} = \text{SNR} \cdot \sigma_{\text{read}} = 10.0 \times 2.0 = 20.0$ counts above the background. We use a fixed SNR as we do not have a reference star tracker camera to test with hardware:

$$I_0 = P_{\min} \cdot (2\pi \sigma_{\text{PSF}}^2) \cdot 10^{0.4 V_{\text{lim}}}$$

Each visible star is drawn onto the pixel grid $(i, j)$ (where $i$ is the row/$v$ index and $j$ is the column/$u$ index) as a 2D Gaussian blur with standard deviation $\sigma_{\text{PSF}} = 1.5\text{ px}$:

$$G(i, j) = \frac{I}{2\pi \sigma_{\text{PSF}}^2} \exp\left(-\frac{(j - u)^2 + (i - v)^2}{2\sigma_{\text{PSF}}^2}\right)$$

Finally, we sum all star PSFs onto a background with mean bias $\mu_{\text{bg}} = 10.0$ and Gaussian read noise $\sigma_{\text{read}} = 2.0$, then clip the pixel values to the 8-bit integer range $[0, 255]$:

$$I_{\text{img}}(i, j) = \text{clip}\left(\text{Noise}(\mu_{\text{bg}}, \sigma_{\text{read}}) + \sum_{k} G_k(i, j),\; 0,\; 255\right)$$

---

### 4.2 Mathematical Formulation: Star Detection and Centroiding

Given a raw grayscale image, `star_detector.py` must automatically separate stars from background noise, reject single-pixel noise spikes, and compute each star's sub-pixel center. It then compares those detected centers against the known ground-truth coordinates to measure centroiding accuracy.

#### 4.2.1 Robust Background Estimation and Thresholding
Because stars cover only a tiny fraction of the $1024 \times 1024$ sensor, the median pixel value of the entire image gives a reliable estimate of the background level, $\text{bg} = \text{median}(I_{\text{img}})$, without being skewed by bright stars. Similarly, we estimate the background noise standard deviation using the Median Absolute Deviation (MAD), scaled by $1.4826$ to match a standard normal distribution:

$$\hat{\sigma}_{\text{bg}} = 1.4826 \cdot \text{median}\big(\vert{}I_{\text{img}} - \text{bg}\vert{}\big)$$

We subtract the background to form $S(i, j) = \max(0,\, I_{\text{img}}(i, j) - \text{bg})$ and keep only pixels brighter than a $5\sigma$ threshold ($T = 5.0\,\hat{\sigma}_{\text{bg}}$). This produces a binary mask where `1` marks candidate star pixels and `0` marks background.

#### 4.2.2 Connected-Component Filtering and Sub-Pixel Centroiding
![](/home/rohan/Downloads/38fa72c9-1ffa-4b69-a67b-390b8b04af74.jpeg)

*Figure 2: Flow chart of Star Centroiding Algorithm*

Adjacent foreground pixels in the binary mask are grouped into distinct star regions ("blobs") using 8-connectivity (a $3 \times 3$ neighborhood). For each region $\Omega_k$, we count its pixel area $A_k$ and discard any region that is too small (single-pixel noise spikes) or too large (extended artifacts):

$$3 \le A_k \le 150$$

For each surviving star region, we compute its total flux $F_k$ and its intensity-weighted center of mass $(\hat{u}_k, \hat{v}_k)$:

$$F_k = \sum_{(i, j) \in \Omega_k} S(i, j), \quad \hat{u}_k = \frac{1}{F_k}\sum_{(i, j) \in \Omega_k} j \cdot S(i, j), \quad \hat{v}_k = \frac{1}{F_k}\sum_{(i, j) \in \Omega_k} i \cdot S(i, j)$$

Weighting each pixel's coordinate by its brightness $S(i, j)$ allows us to pinpoint the star's center to a fraction of a pixel. The detected stars are then sorted brightest-first by $F_k$.

#### 4.2.3 Verification Metrics
To measure detector performance, each detected centroid $\hat{\mathbf{p}}_m = (\hat{u}_m, \hat{v}_m)$ is matched to its nearest ground-truth star $\mathbf{p}_n = (u_n, v_n)$ within a $3.0\text{ px}$ radius using a $k$-d tree (`scipy.spatial.cKDTree`). For the $N$ matched stars in a frame, we compute the radial distance error $r_k = \Vert{}\hat{\mathbf{p}}_k - \mathbf{p}_k\Vert{}_2$ and summarize accuracy using Root Mean Square Error (RMSE), mean error, and maximum error:

$$\text{RMSE} = \sqrt{\frac{1}{N}\sum_{k=1}^{N} r_k^2}, \quad \bar{r} = \frac{1}{N}\sum_{k=1}^{N} r_k, \quad r_{\max} = \max_{1 \le k \le N} r_k$$

When tested across a 500 image synthetic we observed the following error metrics:

![Centroiding Algorithm Preformance](/home/rohan/Documents/Code/Image_Processing/Final/Star_Tracker/centroid_error_distributions.png)

*Figure 3: Centroiding Accuracy statics run over 500 synthetic images*

Throughout the dataset we observe sub pixel mean error rates and very low rates of false negatives and no false positives. We value preventing false positives more than false negatives, as our constellation matching algorithm is more robust to missed stars than falsely identified stars. 

### 4.3 Mathematical Formulation: Constellation Matching

Once `star_detector.py` extracts the 2D sub-pixel centroids $(u_k, v_k)$ of candidate stars, the pipeline must identify which specific Hipparcos catalog stars appear in the image without any prior knowledge of the spacecraft's orientation ("lost-in-space" mode). Following the approach of Pedrotty et al., this is done by converting pixel coordinates into 3D unit bearing vectors and matching the geometric angles between star triads against a precomputed catalog[5, 6, 7]. If a previous track was given or a coarse track is available from other methods, a faster algorithm could be used.

#### 4.3.1 Converting Centroids to 3D Bearing Vectors
Using the pinhole camera model from Section 4.1.2 (with sensor width $W = 1024\text{ px}$ and focal length $f_{\text{px}} \approx 4169.65\text{ px}$), each detected centroid $(u_k, v_k)$ is mapped to normalized image-plane coordinates $(X_k, Y_k)$[6, 7]:

$$
X_k = \frac{u_k - W / 2}{f_{\text{px}}}, \quad Y_k = \frac{v_k - W / 2}{f_{\text{px}}}
$$

Normalizing this vector gives the 3D unit bearing vector $\mathbf{b}_k$ pointing from the camera's optical center toward the star in the camera frame[7]:

$$
\mathbf{b}_k = \frac{1}{\sqrt{X_k^2 + Y_k^2 + 1}} \begin{bmatrix} X_k \\ Y_k \\ 1 \end{bmatrix}
$$

#### 4.3.2 Offline Catalog Indexing
Because a CubeSat star tracker cannot detect very faint stars, the Hipparcos catalog is first filtered to remove stars dimmer than the limiting magnitude $V_{\text{lim}}$[5]. For every unique pair of remaining catalog stars with inertial unit vectors $\mathbf{v}_i$ and $\mathbf{v}_j$, we precompute the inter-star angle[5]:

$$
\theta_{ij} = \cos^{-1}\!\left(\mathbf{v}_i^T \mathbf{v}_j\right)
$$

Any pair whose angular separation exceeds the diagonal field of view of the camera is discarded, since those two stars can never appear in the same frame[5]. The surviving star pairs are sorted by $\theta_{ij}$ and indexed using a **$k$-vector** range-searching structure (Mortari & Neta, 2000), allowing the online solver to look up all catalog pairs within a given angular tolerance in constant time[5].

---

### 4.4 Mathematical Formulation: Attitude Solving from Star Data

Given a matched set of camera-frame bearing vectors $\{\mathbf{b}_k\}_{k=1}^N$ and their corresponding inertial-frame catalog vectors $\{\mathbf{v}_k\}_{k=1}^N$, the goal is to find the $3 \times 3$ rotation matrix $\mathbf{R}$ that rotates inertial vectors into the camera frame.

#### 4.4.1 Wahba's Problem and the SVD Solution
In the presence of centroiding noise, no single rotation matrix aligns every star pair perfectly. Instead, we solve Wahba's problem (Wahba, 1965), which finds the proper orthogonal matrix $\mathbf{R}$ minimizing the weighted least-squares loss[4, 7]:

$$
L(\mathbf{R}) = \frac{1}{2} \sum_{k=1}^{N} w_k \left\|\mathbf{b}_k - \mathbf{R}\mathbf{v}_k\right\|_2^2
$$

where $w_k$ is a non-negative weight for each star (set to $w_k = 1$ for equal weighting). Following Pedrotty et al. and Markley (1988), we solve this directly using Singular Value Decomposition (SVD)[7]. First, we form the $3 \times 3$ attitude profile matrix $\mathbf{B}$:

$$
\mathbf{B} = \sum_{k=1}^{N} w_k \, \mathbf{b}_k \mathbf{v}_k^T
$$

Next, we compute its SVD, $\mathbf{B} = \mathbf{U}\mathbf{\Sigma}\mathbf{V}^T$. To guarantee that the resulting matrix is a valid right-handed rotation ($\det(\mathbf{R}) = +1$) rather than a reflection, we construct the optimal attitude matrix as:

$$
\mathbf{R} = \mathbf{U} \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & \det(\mathbf{U})\det(\mathbf{V}) \end{bmatrix} \mathbf{V}^T
$$

#### 4.4.2 Full-Frame Verification and Refinement
A single matched triangle of three stars can occasionally be a false match. To verify the candidate attitude $\mathbf{R}$, we transform all remaining detected bearing vectors into the inertial frame via $\hat{\mathbf{v}}_m = \mathbf{R}^T \mathbf{b}_m$ and compute the angle between each transformed vector and the catalog stars[7]. Whenever a single catalog star falls within a tight angular tolerance, it is counted as a verified match[7]. If the total number of matched stars exceeds the minimum required threshold, the solution is accepted, and the SVD solver is run one final time using **all** matched stars in the frame to produce the refined attitude estimate $\hat{\mathbf{R}}$[7].

#### 4.4.3 Attitude Error Evaluation
Because our synthetic dataset records the exact ground-truth rotation matrix $\mathbf{R}_{\text{true}}$ for every frame, we evaluate solver accuracy using the error rotation matrix $\mathbf{R}_{\text{err}} = \hat{\mathbf{R}}\mathbf{R}_{\text{true}}^T$. The total 3D angular attitude error $\theta_{\text{err}}$ is extracted from the trace of $\mathbf{R}_{\text{err}}$:

$$
\theta_{\text{err}} = \cos^{-1}\!\left(\frac{\operatorname{tr}(\mathbf{R}_{\text{err}}) - 1}{2}\right)
$$

This total error is further separated into cross-boresight error (the angle between the estimated and true boresight axes, $\hat{\mathbf{z}}_c$ and $\mathbf{z}_c$) and roll-around-boresight error (rotation error about $\mathbf{z}_c$), which are reported in arcseconds in Section 5.1.

---

### 4.5 Early Attempts and Architectural Pivots

#### Pivot 1: Real Hubble Space Telescope Imagery to Synthetic Hipparcos Data
Our initial approach attempted to use real astronomical imagery retrieved from the Mikulski Archive for Space Telescopes (MAST) via the `astroquery` Python library. The script `image_retreival.py` queries the Hubble Space Telescope archive for high-resolution drizzled FITS images of Messier 16 (the Eagle Nebula) within a $0.2^\circ$ radius.

This approach failed as a star-tracker validation benchmark for three reasons:

1. **Background Clutter:** Nebulosity in Messier 16 creates severe, spatially varying background gradients that break the global median-based thresholding used in our algorithm.
2. **Field of View Mismatch:** Hubble's narrow field of view ($\sim 0.05^\circ$) captures faint, crowded deep-sky fields rather than bright navigation stars ($V_{\text{mag}} \le 6.0$) across a $14^\circ$ FOV.
3. **Lack of Ground Truth:** Evaluating sub-pixel centroiding accuracy requires exact, noise-free reference coordinates in the image plane, which are not directly available in raw files without back-solving the optics distortion or having a pre-generated model of the telescope optics.

Combined, these issues made space telescope images impractical for our purposes. Sourcing additional images from ground-based cameras or other in-space imaging systems was considered, but options with reliable truth data proved limited. Instead, we pivoted to synthetic data generated from the Hipparcos star catalog. This synthetic dataset serves as an accurate approximation of a star field viewed by a satellite star tracker, while letting us test our algorithm without worrying that an uncharacterized camera or inaccurate star map is masking algorithm performance.

#### Pivot 2: Brightest-Pixel Search to Connected-Component Labeling
An early design concept was to iteratively locate the brightest pixel in the image, compute a local centroid window around it, mask it out, and repeat. This was abandoned in favor of vectorized global thresholding followed by 8-connected component labeling, which processes all stars in a frame simultaneously and avoids iterative masking artifacts when two stars lie close together. While iterative brightest-pixel search saw use on early legacy star trackers that only tracked the brightest few objects in the sky, it scales poorly to full star fields. Global segmentation paired with geometric pattern matching is far more efficient and well-suited to modern onboard computers.

---

## 5. Results

### 5.1 Positive Results
Testing the complete pipeline across all 500 uniformly sampled synthetic Hipparcos frames produced strong results in both centroiding accuracy and lost-in-space attitude determination.

- **Sub-Pixel Centroiding Accuracy:** Across synthetic frames with well-isolated stars above $V_{\text{lim}} = 6.0$, the $5\sigma$ MAD-thresholded center-of-mass detector reliably recovers star positions with sub-pixel precision (typically $\text{RMSE} \approx 0.05\text{–}0.25\text{ px}$ depending on star brightness and quantization).
- **Noise Rejection:** Combining a $5\sigma$ threshold with a minimum area filter ($A_k \ge 3\text{ px}$) effectively suppresses isolated Gaussian read-noise spikes, keeping false positives near zero.
- **Arcsecond-Level Attitude Accuracy:** As shown in Table 1, the downstream attitude solver achieved a $100\%$ lost-in-space solve rate across all 500 frames, with a median cross-boresight error of $0.61''$ and a median roll error of $3.91''$. As expected for a single-camera star tracker (and consistent with the commercial units listed in Pedrotty et al.[3]), cross-boresight accuracy is significantly tighter than roll-around-boresight accuracy because roll relies on the lever arm of stars near the edges of the $14^\circ$ FOV.

| Metric | Value |
| :--- | :--- |
| **Star Identification Solve Rate** | 500 / 500 (100.00%) |
| **Mean Matched Stars / Frame** | 14.49 |
| **Total 3D Attitude Error** | Mean = $6.21''$ \| Median = $4.03''$ \| 95th Pct = $16.57''$ |
| **Cross-Boresight Error** | Mean = $0.83''$ \| Median = $0.61''$ |
| **Roll-Around-Boresight Error** | Mean = $6.23''$ \| Median = $3.91''$ |
| **Results Output File** | `Synthetic_Data/attitude_results.csv` |

*Table 1: Summary performance statistics across all 500 synthetic Hipparcos star-field frames.*

![](/home/rohan/Documents/Code/Image_Processing/Final/Star_Tracker/synthetic_star_field.png)
*Figure 3: Example synthetic star-field frame rendered with $\text{FOV}=14^\circ$, $\sigma_{\text{PSF}}=1.5\text{ px}$, $\mu_{\text{bg}}=10$, and $\sigma_{\text{read}}=2.0$.*

![](/home/rohan/Documents/Code/Image_Processing/Final/Star_Tracker/annotated_frame.png)
*Figure 4: Verification overlay on a single frame showing detected centroids (green circles), Hipparcos ground truth (cyan crosses), and per-star radial error annotations in pixels.*

![Figure 3: Preformance Analysis of Attitude Solver](/home/rohan/Documents/Code/Image_Processing/Final/Star_Tracker/attitude_error_distributions.png)

*Figure 4 Verification Statistics for Attitude Solver from 500 solutions.*

Some figures of note from our Attitude Solvers run of 500 solutions are the celestial sphere coverage. From it we can observe that the algorithm's performance does not seem to be correlated with the position of the satellite in the sky. We can also observe mean error sharply dropping off ass the algorithm increases matching stars from 6-8. Our algorithm's mean performance is comparable to or better than off the shelf cube-sat systems.

### 5.2 Areas for Progress
While the pipeline performed well on nominal synthetic star fields, several algorithmic and physical edge cases limit performance or would cause failures on real flight imagery:

- **8-Bit Saturation of Bright Stars:** Clipping pixel intensities to `uint8` ($[0, 255]$) flattens the peaks of very bright stars ($V_{\text{mag}} < 2.0$). Saturated stars spread into wide, flat-topped blobs that can exceed the `max_pixels = 150` area limit, causing the brightest—and most useful—navigation stars to be rejected as artifacts.
- **Sensor Border Truncation:** Stars projected within roughly $2\sigma_{\text{PSF}}$ of the image edges have part of their Gaussian PSF cut off by the sensor boundary. This asymmetric clipping pulls the computed center of mass inward toward the center of the frame, increasing radial centroid error.
- **Blended Close Double Stars:** Because connected-component labeling groups all touching pixels above the threshold into a single blob, binary or closely spaced stars within $\sim 3\text{–}4\text{ px}$ of each other merge into one detection. This results in a missed star and a shifted centroid located between the two true stars.
- **Stray Light and Non-Uniform Backgrounds:** Our detector relies on a single global median and MAD threshold across the entire image. In orbit, stray light from the Sun, Earth's albedo, or the Moon creates strong background gradients across the focal plane, which would either trigger large false-positive regions or raise the global threshold high enough to hide dim stars.
- **Spacecraft Slew Rate (Motion Blur):** The current pipeline assumes static, circular Gaussian PSFs. If the spacecraft is rotating rapidly during exposure, stars streak into elongated trails, degrading center-of-mass accuracy and potentially failing the area or pattern-matching tolerances.

---

## 6. Conclusion

### 6.1 Lessons Learned
Building both the star-field simulator and the detection pipeline demonstrated the inner workings of the star tracking algorithms used every day to keep spacecraft safely oriented in orbit. We learned that star-tracker accuracy is tightly coupled to optical and radiometric design choices—such as intentional defocus ($\sigma_{\text{PSF}}$), sensor bit depth, and thresholding margins—just as much as to the geometric math. Pivoting from Hubble imagery to a Hipparcos-based synthetic generator also reinforced the importance of matching test data to the actual sensor regime and having clean ground truth when debugging sub-pixel algorithms.

### 6.2 What Would Be Done Differently
Overall, we are very satisfied with our end product: the pipeline achieved a 100% solve rate and arcsecond-level attitude accuracy across 500 randomized frames. However, building this proof of concept highlighted a few design choices we would change to bring the simulator and detector closer to real hardware:

1. **Use 12-bit or 16-bit Sensor Depth:** Real star-tracker CMOS sensors operate at 10–14 bits. Switching from `uint8` to `uint16` would eliminate premature saturation of bright navigation stars and reduce quantization noise on faint stars.
2. **Add Star Light Flux Analysis to the Search Algorithm:** More advanced star tracking algorithms use the measured light flux (relative brightness) of each star as a secondary matching feature alongside inter-star angles, narrowing catalog searches and helping reject false positives.
3. **Add Poisson Shot Noise and Optical Distortion:** Including photon shot noise ($\text{Var} = \text{signal}$) and radial lens distortion (modeled via the Brown distortion model, as in Pedrotty et al.[6]) would make the synthetic dataset a more realistic testbed for real COTS lenses.

### 6.3 Future Work
While our current Python implementation validates the core star-tracking workflow on synthetic data, turning it into a flight-capable CubeSat payload requires bridging the gap between simulation and real hardware. Algorithmic improvements in de-blending, stray-light rejection, and multi-sensor fusion would directly increase reliability in orbit and allow the system to run on low-power single-board computers. Key next steps include:

- **Hardware-in-the-Loop and Live-Sky Testing:** Port the pipeline to a low-cost SBC (such as a Raspberry Pi or Odroid) paired with a COTS monochrome camera, incorporating dark-frame subtraction and Brown lens undistortion to test against real night-sky imagery, as demonstrated by Pedrotty et al.[3, 4, 10].
- **De-blending:** Implement local-maxima watershed segmentation or 2D Gaussian mixture fitting to separate close double stars instead of merging them into a single blob.
- **Local Background Estimation:** Replace the global median threshold with a local median filter or tiled background map (following Lang et al., 2010[6]) so the detector remains robust against stray light and Earth albedo gradients.
- **Sensor Fusion:** Explore combining attitude estimates from the star tracker with data from a spacecraft's inertial measurement unit (IMU) and radio-navigation systems to maintain continuous, high-rate localization even during rapid slews or temporary star-tracker blinding.

### 6.4 Ethical Implications
Star-tracking technology is inherently dual-use. While its primary applications are helpful, enabling scientific space telescopes, Earth-observation satellites, climate monitoring, and deep-space exploration, the same high-precision celestial navigation algorithms can be used in military reconnaissance satellites, anti-satellite (ASAT) systems, and ballistic missile guidance that operate independently of GPS. The design team does not support the use of the technology we develop for these use cases and will take steps to avoid attempts to adapt it for these applications. We identified the following specific ethical considerations and, should development continue, will take the necessary steps to uphold them:

- **Permission is obtained to use materials owned by others in the project.**  
  We need to ensure that the star maps and comparison photos used for our algorithm are appropriately licensed. We addressed this by using open star maps and space telescope photos with permissive licenses. The telescope images are public domain or licensed under Creative Commons Attribution 4.0 International, and the star catalog data is openly distributed for research and non-commercial use. We properly credit these sources in our documentation, and if we expand this project in the future, we will continue to verify that all external data is legally obtained and attributed.

- **The system does not create an opportunity for abuse by providing convenient or substantial resources for misuse.**  
  While star tracking enables beneficial technologies like satellite communications and astronomy, it can also be misused for weapons guidance. Currently, our implementation is an academic prototype that does not match the state of the art, even among existing open-source models, and is limited to basic lost-in-space identification rather than high-speed tracking. If we continue this work, we would release the software under licensing terms that restrict use to peaceful applications and enforce those terms accordingly.

- **Advertised features and performance are consistent with the actual system implementation.**  
  In navigational applications, reporting inaccurate capabilities can lead to mission failure or physical harm. For this project, we accurately report our testing results, document known limitations and edge cases (such as saturation, border truncation, and stray light), and are transparent about what the algorithm can and cannot do. If this work were ever adapted for operational navigation, it would require thorough hardware validation and full disclosure of all edge cases.

- **Benefits are equitably and not just equally distributed when warranted by relative disparities in needs.**  
  Space infrastructure disproportionately benefits groups with the financial means to access modern technology, such as satellite internet and global supply chains, while underserved communities often bear the externalities without sharing the benefits. Commercializing proprietary star-tracker software reinforces these barriers. To help mitigate this, we intend to release our algorithm to the open-source community with clear documentation so that university teams and resource-constrained groups can use and build on it, lowering barriers to entry in space exploration.

---

## 7. References

1. S. Pedrotty, R. Lovelace, J. Christian, D. Renshaw, and G. Quintero, "Design and Performance of an Open-Source Star Tracker Algorithm on Commercial Off-the-Shelf Cameras and Computers," *AAS 20-028*, 2020.[1]
2. C. C. Liebe, "Star trackers for attitude determination," *IEEE Aerospace and Electronic Systems Magazine*, vol. 10, pp. 10–16, June 1995.[12]
3. C. C. Liebe, "Accuracy performance of star trackers—A tutorial," *IEEE Transactions on Aerospace and Electronic Systems*, vol. 38, no. 2, pp. 587–599, April 2002.[12]
4. NASA Ames Research Center, "Low Cost Star Tracker Software," https://www.nasa.gov/sites/default/files/atoms/files/arc-16289-1_low_cost_star_tracker_software.pdf, 2015.[12]
5. S. T. Gutierrez et al., "Open Hardware and Software Star Tracker: An Opportunity for Collaboration in the Emerging CubeSat Community," *Preprints*, 2017.[12]
6. European Space Agency (ESA), "The Hipparcos and Tycho Catalogues," *ESA SP-1200*, 1997.[12]
7. D. Mortari and B. Neta, "k-Vector Range Searching Techniques," *Advances in the Astronautical Sciences*, vol. 105, pp. 449–464, 2000.[12]
8. J. Christian, L. Benhacine, J. Hikes, and C. D'Souza, "Geometric Calibration of the Orion Optical Navigation Camera using Star Field Images," *The Journal of the Astronautical Sciences*, vol. 63, pp. 335–353, 2016.[12]
9. D. C. Brown, "Decentering Distortion of Lenses," *Photogrammetric Engineering*, vol. 32, pp. 444–462, 1966.[12]
10. A. E. Conrady, "Decentered Lens-Systems," *Monthly Notices of the Royal Astronomical Society*, vol. 79, pp. 384–390, 1919.[12]
11. D. Lang, D. Hogg, K. Mierle, M. Blanton, and S. Roweis, "Astrometry.net: Blind astrometric calibration of arbitrary astronomical images," *The Astronomical Journal*, vol. 139, no. 5, pp. 1782–1800, 2010.[12]
12. L. Benhacine, "Optical Aberrations and their Effect on the Centroid Location of Unresolved Objects," West Virginia University, 2017.[12]
13. L. Ma, Y. Chen, and K. Moore, "A New Analytical Radial Distortion Model for Camera Calibration," 2003.[12]
14. J. Christian, "Accurate Planetary Limb Localization for Image-Based Spacecraft Navigation," *Journal of Spacecraft and Rockets*, vol. 54, no. 3, pp. 708–730, 2017.[12]
15. D. Arnas, M. Fialho, and D. Mortari, "Fast and robust kernel generators for star trackers," *Acta Astronautica*, vol. 134, pp. 291–302, 2017.[12]
16. C. Ertl and J. Christian, "Identification of Partially Resolved Objects in Space Imagery with Convolutional Neural Networks," *The Journal of the Astronautical Sciences*, 2019.[12]
17. D. Mortari, M. Samaan, C. Bruccoleri, and J. Junkins, "The Pyramid Star Identification Technique," *Navigation*, vol. 51, no. 3, pp. 171–183, 2004.[12]
18. F. L. Markley, "Attitude Determination Using Vector Observations and Singular Value Decomposition," *The Journal of the Astronautical Sciences*, vol. 36, no. 3, pp. 245–254, 1988.[12]
19. G. Wahba, "A Least Squares Estimate of Spacecraft Attitude," *SIAM Review*, vol. 7, no. 3, p. 409, 1965.[12]
20. Astroquery Documentation, *MAST Queries (`astroquery.mast`)*. Available at: https://astroquery.readthedocs.io/en/latest/mast/mast.html
21. SciPy Documentation, *Multidimensional Image Processing (`scipy.ndimage`) and Spatial Algorithms (`scipy.spatial.cKDTree`)*. Available at: https://docs.scipy.org/doc/scipy/

---

## 8. List of Figures and Tables

- **Table 1:** Summary performance statistics across all 500 synthetic Hipparcos star-field frames.
- **Figure 1:** Example synthetic star-field frame (`000.png`) rendered with $\text{FOV}=14^\circ$, $\sigma_{\text{PSF}}=1.5\text{ px}$, $\mu_{\text{bg}}=10$, and $\sigma_{\text{read}}=2.0$.
- **Figure 2:** Verification overlay (`annotated_frame.png`) showing detected centroids (green circles), Hipparcos ground truth (cyan crosses), and per-star radial error annotations in pixels.

---

## Appendix: Source Code

### A.1 `data_synthesizer.py`
```python
import json
import logging
import os
import sys
from PIL import Image
import numpy as np
import pandas as pd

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
```

### A.2 `star_detector.py`
```python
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

def detect_and_centroid(image, sigma_tresh=5.0, min_pixels=3, max_pixels=150):
    """
    Detect Stars and use subpixel thresholding to find position of stars in image.
    """
    bg = np.median(image)
    sigma_bg = 1.4826 * np.median(np.abs(image - bg))

    # Threshold all pixels that are above the background
    sub = np.maximum(0.0, image - bg)
    mask = sub > (sigma_tresh * sigma_bg)
    labels, num_features = ndimage.label(mask, structure=np.ones((3, 3)))

    if num_features == 0:
        return np.empty((0, 2), np.empty(0))

    # Remove noise and hot pixels
    label_ids = np.arange(1, num_features + 1)
    areas = ndimage.sum(mask, labels, index=label_ids)
    valid_ids = label_ids[(areas >= min_pixels) & (areas <= max_pixels)]

    # Calculate subpixel centroids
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
error_rates = pd.DataFrame(
    index=range(NUM_FRAMES),
    columns=["Frame", "Found", "Total", "Matched", "False_Positives", "Missed_Stars", "RMSE_PX", "Mean_Err_Px", "Max_Err_Px"]
)

for frame_idx in range(NUM_FRAMES):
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
total_gt = error_rates["Matched"] + error_rates["Missed_Stars"]

tqdm.write(
    f"Matched: {np.nanmean(error_rates['Matched'] / total_gt):.2%} | "
    f"FP: {np.nanmean(error_rates['False_Positives']):.2f} | "
    f"Missed: {np.nanmean(error_rates['Missed_Stars']):.2f} | "
    f"RMSE: {np.nanmean(error_rates['RMSE_PX']):.4f} px | "
    f"Mean: {np.nanmean(error_rates['Mean_Err_Px']):.4f} px | "
    f"Max: {np.nanmean(error_rates['Max_Err_Px']):.4f} px"
)
```

### A.3 `image_retreival.py` (Early HST Prototype)
```python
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
    flat=True
)

print("Saved files:")
for path in manifest['Local Path']:
    print(path)
```
