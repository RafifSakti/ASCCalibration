# All-Sky Camera Astrometric Calibration — Timau National Observatory

Python implementation of the astrometric method for super-wide field-of-view (SWFOV) images described in:

> Yang, X., Hu, Y., Ashley, M. C. B., Ma, B., Wang, W., & Shang, Z. (2025). *Accurate astrometry for images with super-wide fields of view.* A&A, 695, A50. https://doi.org/10.1051/0004-6361/202452218

This repository adapts the method to the **all-sky camera at the Timau National Observatory (Observatorium Nasional Timau), Indonesia**. Given the pixel positions of stars in a fisheye all-sky image, it solves for the camera model that maps `(x, y)` pixels to horizontal coordinates `(azimuth, zenith distance)` and then to `(RA, Dec)`.

> The original reference implementation by the paper's authors is at https://github.com/XuYangNAOC/Astrometry4SWFOV.

---

## Why not a standard WCS solver?

Fisheye lenses have strongly non-linear projections, so standard astrometry software such as SCAMP and Astrometry.net, which assume a (nearly) linear projection, cannot be applied directly. The paper gives two illustrations of this:

- **Direct fit:** a WCS solution from Astrometry.net (tweak order 2) on an all-sky image differed from the reference altitudes by up to about 5° above 60° altitude (paper Sect. 2, Fig. 1). Higher tweak orders over-fitted.
- **Subdividing the image:** the alternative is to split the image into sub-images that are each approximately linear, but these need to be about 5° or less per side. For a fisheye image this means dozens of sub-images, with too few stars in each (paper Sect. 1).

This code instead uses an axisymmetric lens model with a radial distortion polynomial (inverse Kannala–Brandt), and allows the optical axis to be offset from the zenith, so the whole image is solved at once.

## The model

For a star at pixel `(x, y)` with optical centre `(x0, y0)`:

```
r = sqrt((x - x0)^2 + (y - y0)^2)
b = a0 - E + atan2(y0 - y, x - x0)
u = k1*r + k2*r^3 + k3*r^5 + k4*r^7

a = E + atan2( sin b sin u ,  cos b sin u cos ε + cos u sin ε )
z = arccos( cos u cos ε - sin u cos b sin ε )
```

| Group                 | Parameters | Meaning                                                                                            |
| --------------------- | ---------- | -------------------------------------------------------------------------------------------------- |
| Optical centre        | `x0, y0`   | Pixel position of the lens axis                                                                    |
| Zenith Parameters     | `a0, E, ε` | Azimuth offset of the plate frame, and azimuth / zenith offset of the optical axis from the zenith |
| Distortion Parameters | `k1 … k4`  | Radial projection polynomial                                                                       |

Initial guesses use an equi-solid-angle projection: `u = F * arcsin(r / R)` with `F = 2` and `R = 987` in the example notebook.

## Repository contents

| File            | Description                                                                 |
| --------------- | --------------------------------------------------------------------------- |
| `asc_cal.py`    | Core library (model, fitting, coordinate conversion, optical-centre search) |
| `example.ipynb` | Working prototype using a Timau all-sky image                               |

### Data (not included)

The data used in the notebook is **not** distributed in this repository. To run the example, supply your own files with these names (or edit the paths in the notebook):

| File                  | Used for                                                                                      |
| --------------------- | --------------------------------------------------------------------------------------------- |
| `Data/<name>.fit`     | FITS file of the same frame; header must contain `DATE-OBS`, `SITELONG`, `SITELAT`            |

### Reference star catalogue

`paper_rgb_table.csv` is built from the bright-star table of:

> Cardiel, N., Zamorano, J., Bará, S., Sánchez de Miguel, A., Cabello, C., Gallego, J., et al. (2021). *Synthetic RGB photometry of bright stars: Definition of the standard photometric system and UCM library of spectrophotometric spectra.* MNRAS, 504(3), 3730–3748. https://doi.org/10.1093/mnras/stab997

Only the `RA` and `DEC` columns are used, for cross-matching. Because the list contains bright stars only, the automatic match finds fewer stars than a general catalogue would (160 in the example).

## Installation


```bash
pip install "numpy>=2.0" scipy astropy photutils matplotlib seaborn jupyter
```

## Workflow

The notebook follows the three-step procedure of the paper.

### 1. Load image, site and time, and a few identified stars
```python
import asc_cal as cal
# star pixel positions (xLoc, yLoc) and their catalogue positions
# converted to Alt/Az for the observing time and Timau location
timauLoc = EarthLocation(head['SITELONG'], head['SITELAT'], 1347)   # height in metres
altaz = skycoord.transform_to(AltAz(obstime=obsTime, location=timauLoc))
aRef, zRef = altaz.az.rad, np.pi/2 - altaz.alt.rad
```
The initial optical centre is taken as the image centre `(x0, y0)`.

### 2. Initial solution from the bright stars
```python
opticalParam = [xLoc, yLoc, x0, y0]
a0 = np.deg2rad(-100)       # initial azimuth offset (camera dependent)
E, e = cal.FitInitialParam(*opticalParam, aRef, zRef, F=2, R=987, a0=a0)
K    = cal.FitK(*opticalParam, aRef, zRef, E, e, a0)
for i in range(20):
    E, e, a0, K = cal.SmoothParam(*opticalParam, aRef, zRef, E, e, a0, K)
```

### 3. Detect more stars, cross-match, and refine
Stars are detected with `photutils.DAOStarFinder`, projected to RA/Dec with the current solution (`cal.xy2radec`), matched to the reference catalogue (separation < 1.5°), and the fit is repeated with the larger sample (160 stars in the example).

### 4. Refine the optical centre
```python
xnew, ynew, Enew, enew, a0new, Knew = cal.FindOpticalCenter(
    xLoc2, yLoc2, x0, y0, aRef2, zRef2, E, e, a0, K,
    dist=20, n=20, outparam=True)
```
A grid of candidate centres (`±dist` pixels, `n × n` points) is scanned. For each candidate the parameters are re-fitted, and the amplitude of the sinusoidal trend in the azimuth residual `a_ref - a_calc` is measured. The centre with the smallest amplitude wins.

### 5. Use the solution
```python
sky = cal.xy2radec(x, y, xnew, ynew, Enew, enew, a0new, *Knew, timauLoc, obsTime)  # SkyCoord (ICRS)
az, ze = cal.xy2az(x, y, xnew, ynew, Enew, enew, a0new, *Knew, skycoord=False)      
```

## Using the calibration on other images

Once the parameters are calculated, they do not need to be fitted again for every image. In theory, only the observation time has to be updated, **as long as the camera has not moved and the image transformation is the same** as the one used for the calibration image.

The parameters to keep are:

| Variable        | Content                                   |
| --------------- | ----------------------------------------- |
| `opticalCenter` | `[xnew, ynew]`, the optical centre in pixels |
| `zenithParam`   | `[Enew, enew, a0new]`, the zenith parameters |
| `Knew`          | `k1 … k4`, the distortion coefficients    |

```python
# Parameters from the calibration (step 4)
opticalCenter = [xnew, ynew]
zenithParam   = [Enew, enew, a0new]

# --- New image -------------------------------------------------------
# Same pre-processing as the calibration image (see the notes below).
image = plt.imread('image.tiff')[:, :, 1]
x0, y0 = image.shape[0]/2, image.shape[1]/2     # only used for the example pixel below

# Observation time and site of the NEW frame, from its FITS header
head = fits.open('Data/-2025-06-04T03-34-49-074.fit')[0].header
obsTime  = Time(head['DATE-OBS'])
timauLoc = EarthLocation(head['SITELONG'], head['SITELAT'], 1347)

# Convert any pixel (here an arbitrary example pixel) to RA/Dec.
# The result is a SkyCoord in ICRS.
cal.xy2radec(x0 - 15, y0 + 4, *opticalCenter, *zenithParam, *Knew, timauLoc, obsTime)
```

Conditions for this to be valid:
- The camera and lens have not moved or been refocused since the calibration. If they have, re-calibrate.
- The new image has the same size, crop, orientation and any other transformation as the calibration image.
- `DATE-OBS` is in UTC and matches the time the image was taken. A wrong time rotates the whole solution.

## Notes and known caveats

- `image.tiff` is not the raw camera data: a transformation has already been applied to it. The code for this transformation was lost and is not included in this repository, so a new image must be transformed in the same way (same size, crop, orientation) before the saved parameters are applied.
- Atmospheric refraction is not modelled; it matters mainly near the horizon.
- Star-trail elongation in long exposures reduces centroid accuracy.
- The method assumes an axisymmetric lens and a fixed camera. Re-calibrate if the camera or lens is moved.
- The fitting often breaks, because it fits trigonometric functions (for example out-of-range values in `arcsin` / `arccos` during `SmoothParam`). A good initial guess helps.
- The method for finding a better optical centre is not sophisticated enough to find the true local minimum.
- `CheckResult` returns residuals modulo 360°, so −0.5° appears as ≈359.5°.
- `x0, y0 = image.shape[0]/2, image.shape[1]/2` is correct only for square images.

## Suggestions for Improvement

These suggestions come from the internship report that accompanies this work. Several of them address the caveats listed above.

1. **Embed a World Coordinate System (WCS).** The astrometric result should be saved together with a WCS (or a similar format) written directly into the output file, for example a FITS header. This would make it easier to use the images with standard astronomy software such as DS9 or Aladin, so that the all-sky camera images can be used more widely by the astronomy community.
2. **Simplify the pipeline.** The processing pipeline is still relatively complex. The workflow should be simplified without reducing accuracy, for example by merging redundant modules or automating the pre-processing steps (including the image transformation mentioned in the [notes](#notes-and-known-caveats)), so that end users can run the program more efficiently.
3. **Improve the fitting method.** To make the program more robust to noise, the sinusoidal fitting function should be improved, or replaced by a more robust alternative. This also targets the frequent breakage of the trigonometric fits noted above.
4. **Improve the optical-centre estimate.** The optical centre obtained by the current method is not yet optimal. A new implementation should be tried, either a search for the extremum (minimum) or a machine-learning approach, to make the estimate more stable and precise.
5. **Integrate cloud detection.** Since an all-sky camera is also used to monitor atmospheric conditions, a cloud-detection module is strongly recommended. The program would then provide, besides the astrometric solution, real-time information on sky quality, which is important for supporting remote telescope operations at the Timau National Observatory.

## Citation

If you use this code, please cite the original paper and the reference catalogue:

```bibtex
@article{Yang2025,
  author  = {Yang, Xu and Hu, Yi and Ashley, Michael C. B. and Ma, Bin and Wang, Wei and Shang, Zhaohui},
  title   = {Accurate astrometry for images with super-wide fields of view},
  journal = {Astronomy \& Astrophysics},
  volume  = {695},
  pages   = {A50},
  year    = {2025},
  doi     = {10.1051/0004-6361/202452218}
}

@article{Cardiel2021,
  author  = {Cardiel, N. and Zamorano, J. and Bar{\'a}, S. and S{\'a}nchez de Miguel, A. and Cabello, C. and Gallego, J. and others},
  title   = {Synthetic {RGB} photometry of bright stars: Definition of the standard photometric system and {UCM} library of spectrophotometric spectra},
  journal = {Monthly Notices of the Royal Astronomical Society},
  volume  = {504},
  number  = {3},
  pages   = {3730--3748},
  year    = {2021},
  doi     = {10.1093/mnras/stab997}
}
```
