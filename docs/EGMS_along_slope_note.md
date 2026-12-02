# Downslope motion from EGMS ascending and descending data: sensitivity, projection, and when it applies in Emilia-Romagna

Note for Thesis A (slope side), PoliMi, with Prof. Carlo De Michele
Draft, 2 December 2026

You need three things from EGMS for each landslide: the share of its downslope motion that an ascending or descending product can see, the line-of-sight (LOS) velocity projected onto the slope with a DEM, and a judgement on whether that projection holds. The geometry numbers below come from your own EGMS L2a files.

## 1. What EGMS gives you

1. Every L2a and L2b point carries `mean_velocity` (mm/yr) and the LOS unit vector `los_east`, `los_north`, `los_up` ([EGMS Product Description and Format Specification v3](https://library.land.copernicus.eu/products/European_Ground_Motion_Service_Product_Description_v3.pdf), attribute table, pp. 11-12). The vector points from the ground to the satellite (`los_up` = cos(incidence)), and a positive velocity is motion toward the satellite. I checked both on your files: the L2a velocities match `los_east·E + los_up·U` computed from the L3 tiles (correlation 0.88 to 0.98, regression slope 0.83 to 1.03, eight bursts of tracks 095 and 117 in tile E44N23).
2. In your files, heading is -8° to -11° for the ascending tracks (015, 044, 088, 117) and 189° to 192° for the descending ones (022, 066, 095, 168). Incidence runs from 31° (IW1) to 46° (IW3). The examples below use ascending track 015 IW3 (l = -0.68, -0.13, 0.72; incidence 44°) and descending track 095 IW2 (l = 0.62, -0.13, 0.77; incidence 40°). In your own work, use the vector of each point.
3. Work with L2a or L2b points, not with L3 Ortho. L3 is a 100 m grid, while the median RER2023 polygon covers 478 m². L3 also does not measure the north-south component: EGMS takes it from a GNSS model (Product Description v3, Sect. 2.3). On a north- or south-facing landslide, the real north-south motion leaks into the L3 vertical and east-west values.
4. Each L2a product is referenced to its own virtual point (Sect. 2.1), so you cannot compare an ascending and a descending L2a product as they are. In my check the offsets between L2a and L3 reached 1.4 mm/yr, the same size as the signals you are looking for. To combine geometries, use L2b, or reference both products to the same stable ground around the landslide.

## 2. Sensitivity to downslope motion

Take the slope angle β and the aspect A (the azimuth the slope faces, clockwise from north) from the DEM. The downslope unit vector, in east, north, up, is

    s = ( sin A · cos β ,  cos A · cos β ,  −sin β )

With l = (`los_east`, `los_north`, `los_up`) of each EGMS point:

    C = l · s = los_east · sin A · cos β + los_north · cos A · cos β − los_up · sin β

    V_LOS = C · V_slope      so      V_slope = V_LOS / C      and      σ_slope = σ_LOS / |C|

|C| is the share of the downslope motion that the satellite sees. If C < 0, downslope motion appears as a negative EGMS velocity (away from the satellite). If C > 0, it appears as a positive one. This is the C coefficient of [Notti et al. (2014)](https://doi.org/10.1080/01431161.2014.889864) (Eq. 4, Sect. 5.2) and the "percentage of measurability" of [Plank et al. (2012)](https://doi.org/10.1080/01431161.2012.693646). The vector form uses the EGMS vector as delivered, so you do not have to guess an angle convention.

**Table 1.** C for ascending T015 IW3 / descending T095 IW2. Columns give the direction the slope faces.

| Slope | N | NE | E | SE | S | SW | W | NW |
|---|---|---|---|---|---|---|---|---|
| 5° | -0.19 / -0.20 | -0.63 / 0.28 | -0.74 / 0.55 | -0.45 / 0.46 | 0.06 / 0.06 | 0.51 / -0.41 | 0.62 / -0.69 | 0.33 / -0.60 |
| 10° | -0.25 / -0.26 | -0.69 / 0.21 | -0.80 / 0.48 | -0.51 / 0.39 | 0.00 / 0.00 | 0.44 / -0.48 | 0.55 / -0.75 | 0.26 / -0.66 |
| 15° | -0.31 / -0.33 | -0.74 / 0.14 | -0.85 / 0.40 | -0.56 / 0.32 | -0.06 / -0.07 | 0.37 / -0.54 | 0.47 / -0.80 | 0.19 / -0.71 |
| 20° | -0.37 / -0.39 | -0.78 / 0.06 | -0.89 / 0.32 | -0.61 / 0.24 | -0.13 / -0.14 | 0.29 / -0.59 | 0.39 / -0.85 | 0.12 / -0.77 |
| 30° | -0.47 / -0.50 | -0.86 / -0.08 | -0.95 / 0.16 | -0.70 / 0.08 | -0.25 / -0.27 | 0.14 / -0.69 | 0.23 / -0.93 | -0.02 / -0.85 |

Reading Table 1:

- **East- and west-facing slopes** are well observed. The better geometry sees about 70% to 95% of the motion.
- **North-facing slopes** give a weak signal: |C| is 0.25 at 10° and 0.37 at 20°, nearly the same in both geometries. The LOS velocity reads 3 to 4 times lower than the downslope velocity, and projecting it multiplies the noise by the same factor. The satellite sees these slopes through the vertical part of the downslope motion.
- **South-facing slopes** are the blind ones. The ascending satellite sits a little south of west of the target and the descending one a little south of east (`los_north` is between -0.08 and -0.13 in all eight tracks of your files). A slope moving south gains a little toward the satellite in its horizontal component and loses in its vertical one, and the two terms cancel. C = 0 when tan β = |los_north| / los_up, which is about 10° at incidence 40° to 44° and about 6° at incidence 31° to 32°. Up to 20° of slope, |C| stays below 0.15 in both geometries. On north-facing slopes the same two terms add up, which is why those slopes do better.
- **Two more weak sectors**: slopes facing NW in ascending and slopes facing NE in descending, where C changes sign at steeper slopes (Figure 1).

![Figure 1](fig_C_sensitivity.png)

**Figure 1.** |C| against aspect and slope for the two example geometries and for the better of the two. Red line: |C| = 0.2. White line: |C| = 0.3.

## 3. Procedure for each landslide polygon

1. **DEM.** Use a bare-earth model: the regional 5 m DTM of Emilia-Romagna, the one [Vecchi et al. (2024)](https://doi.org/10.3390/rs16142562) used, or TINITALY at 10 m. Avoid surface models such as the Copernicus DEM, where trees and buildings bias slope and aspect.
2. **Slope and aspect at the scale of the moving body.** Aspect at pixel scale on a 5 m DTM is noisy, and near the weak sectors a few degrees of aspect change C by a large fraction. Notti et al. (2014, Sect. 5.2) suggest a coarser or resampled DEM, or a C averaged over the whole landslide. Per polygon, take the mean slope and the circular mean of the aspect: average sin A and cos A, then take atan2. Never average aspect in degrees, because north wraps at 0° and 360°. For long earth flows, the direction of the flow axis is a better estimate of the motion direction than the local aspect.
3. **C for each EGMS point**, from its own LOS vector and the slope and aspect of its polygon.
4. **Masks before projecting** (after Notti et al., 2014, Sect. 5.2):
   - |C| < 0.2, which amplifies the velocity and its error 5 times or more: do not project. Keep the LOS value and record that the geometry is blind. Notti et al. clamp C at ±0.2. For a thesis, excluding is cleaner than clamping, as long as you report how many landslides drop out.
   - Slope below 5°: do not project, because motion there is rarely due to sliding.
   - Projected velocity pointing uphill: flag the point. Either the motion is not along the slope or the point is noise.
5. **Ascending and descending together** (L2b, or both referenced to the same stable ground):

        V_slope = Σ (C_i · V_i / σ_i²) / Σ (C_i² / σ_i²)        σ_slope = [ Σ (C_i² / σ_i²) ]^(−1/2)

   With equal noise in both geometries, a north-facing slope of 15° goes from |C| = 0.31 (ascending) or 0.33 (descending) alone to an effective 0.45 with both. EGMS `mean_velocity_std` leaves out the atmospheric phase screen (attribute table of the Product Description), so it underestimates the real error. Use the scatter of stable points around the landslide as a lower bound.
6. **Report for each landslide**: number of points per geometry, median C per geometry, V_LOS, V_slope with its σ, and which mask, if any, removed it.

## 4. When is downslope motion a fair assumption in Emilia-Romagna?

The projection assumes that the ground surface moves parallel to the slope. The literature applies it to translational movement and says where it fails.

- **It holds** for planar slides and slow flows (Notti et al., 2014, Sect. 5.2). [Cigna et al. (2013)](https://doi.org/10.1007/s10346-012-0335-7) apply it as a pure translational mechanism. [Ponziani et al. (2023)](https://doi.org/10.1016/j.enggeo.2023.107352) use it for slow slope movements in Umbria, where active ones concentrate in pelitic and chaotic terrigenous units, and pick ascending or descending according to the slope. Vecchi et al. (2024) build their sensitivity map of Emilia-Romagna on the same assumption.
- **It fails for rotational slides**: the crown moves down and the toe moves out (Notti et al., 2014). Plank et al. (2012) suggest replacing the DEM slope with a model of the sliding surface when its shape is known.
- **It fails for vertical signals that come from something other than sliding**, such as consolidation and the seasonal swelling and shrinking of clays (Notti et al., 2014). Project the trend and leave the seasonal term in LOS.
- **Earth flows have three zones.** The track moves about parallel to the surface. The source area (depletion, lowering) and the toe (thickening, uplift) do not. Treat the three zones apart, or keep only the track.

For the RER2023 inventory, [Berti et al. (2025)](https://doi.org/10.5194/essd-17-1055-2025) (Sect. 4) separate the classes by history:

- The debris slides, debris flows and rock slides of May 2023 were nearly all first-time failures on slopes with no documented landslides. You should not expect pre-event downslope creep there, and a projected EGMS velocity on them would amount to noise multiplied by 1/|C|. Report LOS values for these classes, or nothing.
- The earth slides and earth flows, in the Pliocene clays and Cretaceous clay shales, were in most cases reactivations of known landslides. On these polygons you can expect pre-event slow motion, and the projection makes sense. Check them against the landslide mapped in the regional inventory before May 2023.
- Use the harmonized class `ClassNew`, which matches the published counts (earth slides 12.2%, earth flows 5.5% of polygons). `ClassMan` is the label before harmonization: of its 12,075 earth flows, 4,216 stay earth flows in `ClassNew`, 3,823 become earth slides and 4,036 become debris slides or flows.

**Test the assumption where the geometry allows it.** On slopes facing east or west (within ±45°, Notti et al., 2014, Sect. 5.3), ascending and descending see the same downslope motion with very different C. Two checks follow:

- the downslope velocity from ascending alone and from descending alone should agree within their errors;
- solving the 2×2 system for horizontal motion along the aspect (H) and vertical motion (U) gives a plunge of atan(−U/H). If it matches the slope β, the motion is translational. If it is steeper, the zone is subsiding or rotating (typical of a head). If it is flatter or points upward, you are looking at a toe.

On north- and south-facing slopes these checks are not possible, because both geometries see the slope from nearly the same direction: the determinant of the 2×2 system is about 0.004 there, against about 0.97 on east- or west-facing slopes. On those slopes the downslope direction is an assumption, and the thesis should state it as one.

**Coverage to expect.** Vecchi et al. (2024) estimate that only about 7.5% of the landslide area in Emilia-Romagna has promising conditions for InSAR monitoring, and land cover (coherence) limits it far more than geometry does. The north- and south-facing filter above will remove a further share of the few polygons that do have points. Report that number as a result.

## References

- Berti, M., et al. (2025). RER2023: the landslide inventory dataset of the May 2023 Emilia-Romagna meteorological event. *Earth System Science Data*, 17, 1055-1074. https://doi.org/10.5194/essd-17-1055-2025
- Cigna, F., Bianchini, S., Casagli, N. (2013). How to assess landslide activity and intensity with Persistent Scatterer Interferometry (PSI): the PSI-based matrix approach. *Landslides*, 10, 267-283. https://doi.org/10.1007/s10346-012-0335-7
- Copernicus Land Monitoring Service (2025). *European Ground Motion Service: Product Description and Format Specification*, v3. https://library.land.copernicus.eu/products/European_Ground_Motion_Service_Product_Description_v3.pdf
- Notti, D., Herrera, G., Bianchini, S., Meisina, C., García-Davalillo, J.C., Zucca, F. (2014). A methodology for improving landslide PSI data analysis. *International Journal of Remote Sensing*, 35(6), 2186-2214. https://doi.org/10.1080/01431161.2014.889864
- Plank, S., Singer, J., Minet, C., Thuro, K. (2012). Pre-survey suitability evaluation of the differential synthetic aperture radar interferometry method for landslide monitoring. *International Journal of Remote Sensing*, 33(20), 6623-6637. https://doi.org/10.1080/01431161.2012.693646
- Ponziani, F., Ciuffi, P., Bayer, B., Berni, N., Franceschini, S., Simoni, A. (2023). Regional-scale InSAR investigation and landslide early warning thresholds in Umbria, Italy. *Engineering Geology*, 327, 107352. https://doi.org/10.1016/j.enggeo.2023.107352
- Vecchi, E., Tavasci, L., Giorgini, E., Gandolfi, S. (2024). A priori estimation of radar satellite interferometry's sensitivity for landslide monitoring in the Italian Emilia-Romagna region. *Remote Sensing*, 16(14), 2562. https://doi.org/10.3390/rs16142562

Further reading on InSAR for slow landslides in the Northern Apennines: Bayer et al. (2018), *Geomorphology* 308, 293-306, https://doi.org/10.1016/j.geomorph.2018.02.020; Squarzoni et al. (2020), *Geomorphology* 369, 107353, https://doi.org/10.1016/j.geomorph.2020.107353.
