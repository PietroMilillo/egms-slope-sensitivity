# egms-slope

How much of a landslide's downslope motion can a radar satellite see, and how do you turn an EGMS line-of-sight (LOS) velocity into a downslope velocity?

`egms-slope` computes the sensitivity C of an ascending or descending InSAR geometry to motion along the slope, projects EGMS L2a/L2b point velocities onto the slope with a DEM, masks the points where the projection would only amplify noise, and combines geometries for each landslide polygon.

**Video:** [Why Sentinel-1 is blind to landslides on gentle south-facing slopes](https://youtu.be/4gLlJ0HnYoE) (YouTube, 6:31). Its |C| values on screen come from this package.

**Method note:** [docs/EGMS_along_slope_note.docx](docs/EGMS_along_slope_note.docx) (Word) or [docs/EGMS_along_slope_note.md](docs/EGMS_along_slope_note.md). It explains the geometry, the procedure, and when the along-slope assumption holds, with references. The worked numbers come from Sentinel-1 tracks over Emilia-Romagna, Italy.

## The idea in four lines

EGMS gives each point a LOS unit vector `l = (los_east, los_north, los_up)`, pointing from the ground to the satellite, and a velocity that is positive toward the satellite. A DEM gives the slope angle b and the aspect A (the direction the slope faces, clockwise from north). Downslope motion follows the unit vector

    s = (sin A cos b,  cos A cos b,  -sin b)

The satellite sees the share `C = l · s` of that motion, so `V_LOS = C · V_slope`, `V_slope = V_LOS / C`, and the error grows by `1 / |C|`. This is the C coefficient of Notti et al. (2014) and the "percentage of measurability" of Plank et al. (2012).

## What it shows for Sentinel-1

![|C| against aspect and slope](docs/figures/sensitivity_sentinel1_example.png)

For two Sentinel-1 geometries from EGMS (ascending T015 IW3, descending T095 IW2; full table in [docs/figures/table_C_sentinel1_example.txt](docs/figures/table_C_sentinel1_example.txt)):

- East- and west-facing slopes: the better geometry sees about 70% to 95% of the motion.
- North-facing slopes: weak. |C| is 0.25 at 10° of slope and 0.37 at 20°, in both geometries.
- South-facing slopes: blind. Both Sentinel-1 geometries view the ground from slightly south (`los_north` < 0), so the horizontal and vertical parts of downslope motion cancel. C = 0 at about 10° of slope for incidence 40° to 44°, and at about 6° for incidence 31° to 32°.

These numbers belong to those two tracks. For your own area, use the vector of each EGMS point, or `egms-slope los` with your incidence and heading.

## Install

    git clone https://github.com/PietroMilillo/egms-slope-sensitivity.git
    cd egms-slope-sensitivity
    pip install -e ".[all]"      # numpy only: pip install -e .

The core (`egms_slope.geometry`) needs only numpy. Projection needs pandas, pyproj, rasterio, scipy and geopandas; figures need matplotlib.

## Use

Sensitivity for your own geometry (vectors from your EGMS files):

    egms-slope table --los -0.682 -0.128 0.720 --los 0.624 -0.131 0.770
    egms-slope blind --los -0.682 -0.128 0.720 --aspect 180
    egms-slope figure --los -0.682 -0.128 0.720 --los 0.624 -0.131 0.770 -o sensitivity.png
    egms-slope los --incidence 44 --heading -10.6          # LOS vector from incidence and EGMS track_angle

Project an EGMS CSV onto the slope, per point or per landslide polygon:

    egms-slope project EGMS_L2b_015_xxxx.csv --dem dtm.tif --polygons inventory.shp --id-col OBJECTID --smooth 3 -o asc.csv
    egms-slope project EGMS_L2b_095_xxxx.csv --dem dtm.tif --polygons inventory.shp --id-col OBJECTID --smooth 3 -o dsc.csv
    egms-slope summarize asc.csv dsc.csv --sigma-floor 1.0 -o landslides.csv

`project` adds slope, aspect (circular mean per polygon, with its resultant length R), C, `v_slope`, `v_slope_std` and a flag to every point. `summarize` gives one row per polygon: points and median C per geometry, the weighted least-squares downslope velocity, and, with one ascending and one descending geometry, the plunge test.

From Python:

```python
from egms_slope import sensitivity, project, blind_slope
C = sensitivity([-0.682, -0.128, 0.720], aspect_deg=0, slope_deg=15)   # -0.31
v_slope, sigma = project(v_los=-2.5, c=C, sigma_los=0.8)
```

## Conventions and masks

| Item | Convention |
|---|---|
| Vectors | (east, north, up) |
| LOS vector | ground to satellite, as EGMS `los_*` |
| LOS velocity | positive toward the satellite |
| Aspect | direction the slope faces, degrees clockwise from north |
| `v_slope` | positive downslope |
| EGMS `easting`, `northing` | ETRS89-LAEA, EPSG:3035 |

Flags (after Notti et al., 2014, Sect. 5.2):

- `blind`: |C| < 0.2. The projection would multiply velocity and error by 5 or more, so `v_slope` is left empty. The 0.2 cut-off is Notti's empirical choice; change it with `--min-abs-c`.
- `flat`: slope below 5°.
- `uphill`: the projected motion points upslope. The motion is not along the slope, or the point is noise.
- `no_dem`: the point falls outside the DEM.

## Before you trust a number

- **The along-slope assumption.** It suits translational slides and slow flows. It fails for rotational slides (the crown drops, the toe moves out) and for vertical signals such as clay swelling or consolidation. The note, Sect. 4, gives the literature.
- **Combine only data with a shared reference.** Each EGMS L2a product has its own reference point. Use L2b, or reference both geometries to the same stable ground, before `summarize` combines them.
- **Errors.** EGMS `mean_velocity_std` leaves out the atmospheric phase screen, so it is too small. Set `--sigma-floor` from the scatter of stable points around your landslides.
- **DEM.** Use a bare-earth DTM. Surface models put trees and roofs into slope and aspect. A 30 m DEM is coarser than many landslide polygons; `npix` in the output tells you how many DEM pixels each polygon has. Polygons smaller than a pixel take the pixel under them.
- **Aspect spread.** A low `aspect_R` means the polygon has no dominant direction, and its C is unreliable.
- **Plunge test.** It needs two geometries that see the slope from different sides. On north- and south-facing slopes the 2×2 system is nearly singular (`det` about 0.004 against about 0.97 on east- or west-facing slopes), and the test says nothing.

## Tests

    pip install -e ".[test]"
    pytest

The tests check the C table of the note, the blind slopes, the LOS vector against EGMS attributes, DEM slope and aspect on synthetic planes, and the full projection on synthetic EGMS data.

## References

- Notti, D., et al. (2014). A methodology for improving landslide PSI data analysis. *Int. J. Remote Sensing*, 35(6), 2186-2214. https://doi.org/10.1080/01431161.2014.889864
- Plank, S., et al. (2012). Pre-survey suitability evaluation of the differential synthetic aperture radar interferometry method for landslide monitoring. *Int. J. Remote Sensing*, 33(20), 6623-6637. https://doi.org/10.1080/01431161.2012.693646
- Cigna, F., Bianchini, S., Casagli, N. (2013). How to assess landslide activity and intensity with Persistent Scatterer Interferometry (PSI): the PSI-based matrix approach. *Landslides*, 10, 267-283. https://doi.org/10.1007/s10346-012-0335-7
- Copernicus Land Monitoring Service (2025). *European Ground Motion Service: Product Description and Format Specification*, v3. https://library.land.copernicus.eu/products/European_Ground_Motion_Service_Product_Description_v3.pdf
- Horn, B. K. P. (1981). Hill shading and the reflectance map. *Proc. IEEE*, 69(1), 14-47. https://doi.org/10.1109/PROC.1981.11918

## Status

Version 0.1.0, December 2026. Written with an AI coding assistant; tests cover the geometry and the projection on synthetic data. It has not yet been run on a real DTM, so check its first results against your own data.

MIT licence. Pietro Milillo.
