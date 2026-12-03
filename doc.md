# Citations

References for the report, grouped by topic. Each entry says **what we use it for**.

Status:
- ✅ **checked**: details confirmed from the paper's own pages.
- ⚠ **verify**: written from memory. Before citing, check the authors, year, title, journal,
  volume and pages, and any numbers we take from it.

---

## Water flow (core of the model)

1. ✅ **Bates, P. D., Horritt, M. S., & Fewtrell, T. J. (2010).** A simple inertial formulation of the
   shallow water equations for efficient two-dimensional flood inundation modelling.
   *Journal of Hydrology*, 387(1–2), 33–45. https://doi.org/10.1016/j.jhydrol.2010.03.027
   - Eq. 3: water depth update (continuity).
   - Eq. 11: flow update with friction (`calculate_flow`). **Our change:** friction uses the new flow, not the
     old one, and the resulting quadratic equation is solved exactly.
   - Eq. 14: stable time step `Δt = α·Δx/√(g·h)`, α = 0.2–0.7.
   - `h_flow` definition (text under eq. 2).
   - Test 1 and eq. 15: analytic solution used to verify our code. Table 2: RMSE ≈ 0.03 m at Δx = 50 m.
   - Run time scaling with cell size (Fig. 3). Instability at n ≈ 0.01 (conclusion).

2. ⚠ **Hunter, N. M., Horritt, M. S., Bates, P. D., Wilson, M. D., & Werner, M. G. F. (2005).**
   An adaptive time step solution for raster-based storage cell modelling of floodplain inundation.
   *Advances in Water Resources*, 28(9), 975–991.
   - Origin of the analytic solution (*Bates 2010* eq. 15) that we use for verification.

3. ⚠ **de Almeida, G. A. M., Bates, P., Freer, J. E., & Souvignet, M. (2012).** Improving the stability
   of a simple formulation of the shallow water equations for 2-D flood modeling.
   *Water Resources Research*, 48, W05528.
   - Only if we need to stabilise the scheme at low friction or on steep slopes (PROJECT.md 3.7).

4. ⚠ **Coulthard, T. J., Neal, J. C., Bates, P. D., Ramirez, J., de Almeida, G. A. M., & Hancock, G. R. (2013).**
   Integrating the LISFLOOD-FP 2D hydrodynamic model with the CAESAR model: implications for modelling
   landscape evolution. *Earth Surface Processes and Landforms*, 38(15), 1897–1906.
   - An existing model that combines the Bates scheme with erosion on a cell grid, which supports our
     concept. Also the source of the Froude number limit idea.

## Friction (Manning n)

5. ⚠ **Engman, E. T. (1986).** Roughness coefficients for routing surface runoff.
   *Journal of Irrigation and Drainage Engineering*, 112(1), 39–53.
   - Manning n for **overland flow** on bare soil, crops and grass (`manning` column of `soils.csv`).

6. ⚠ **Chow, V. T. (1959).** *Open-Channel Hydraulics.* McGraw-Hill, New York.
   - Manning equation, general n values (roads, channels).

## Infiltration (Green–Ampt)

7. ⚠ **Green, W. H., & Ampt, G. A. (1911).** Studies on soil physics, 1. The flow of air and water
   through soils. *The Journal of Agricultural Science*, 4(1), 1–24.
   - Original infiltration model (`apply_infiltration`).

8. ⚠ **Rawls, W. J., Brakensiek, D. L., & Miller, N. (1983).** Green-Ampt infiltration parameters from
   soils data. *Journal of Hydraulic Engineering*, 109(1), 62–70.
   - Loam and silt loam values were checked in the paper's table.
   - Table of porosity, K_s and suction ψ by soil texture (`porosity`, `K_s`, `suction_psi`).

9. ⚠ **Mein, R. G., & Larson, C. L. (1973).** Modeling infiltration during a steady rain.
   *Water Resources Research*, 9(2), 384–394.
   - Green–Ampt under rainfall: time to ponding, cumulative infiltration F. Supports the fix in PROJECT.md 3.5.

## Erosion and deposition

31. ✅ **Bulygina, N. S., Nearing, M. A., Stone, J. J., & Nichols, M. H. (2007).** DWEPP: a dynamic soil
    erosion model based on WEPP source terms. *Earth Surface Processes and Landforms*, 32, 998–1012.
    https://doi.org/10.1002/esp.1467
    - **Main source for erosion** (`erosion.cpp`): the WEPP formulas in a model that changes over time.
    - Eq. 2: soil loosened by rain. Eq. 4: picking up and dropping soil. Eq. 6: share of the stress that acts on the soil (`manning_soil`).
    - Eq. 7–10: Yalin transport capacity. The two conditions in eq. 8 are printed swapped.
    - It is 1D, with flow in rills. Using the formulas in 2D cells is our own step.

32. ✅ **Foster, G. R., Flanagan, D. C., Nearing, M. A., Lane, L. J., Risse, L. M., & Finkner, S. C. (1995).**
    Chapter 11: Hillslope Erosion Component. In (11).
    https://www.ars.usda.gov/ARSUserFiles/50201000/WEPP/chap11.pdf
    - Eq. 11.2.2–11.2.3: picking up soil, total load against total limit (`detached_mass`). Eq. 11.2.4: dropping soil, factor 0.5 in rain and 1.0 otherwise.
    - Eq. 11.2.7: share of the stress that acts on the soil.
    - Eq. 11.2.8 (`Tc = kt·τ^1.5`) is not used, because the chapter gives no value for `kt`.

35. ✅ **Alberts, E. E., Nearing, M. A., Weltz, M. A., Risse, L. M., Pierson, F. B., Zhang, X. C., Laflen,
    J. M., & Simanton, J. R. (1995).** Chapter 7: Soil Component. In (11).
    https://www.ars.usda.gov/ARSUserFiles/50201000/WEPP/chap7.pdf
    - Soil loosened by rain on cropland: K_i eq. 7.10.1–7.10.2, leaves 7.10.4, ground cover 7.10.5, slope 7.10.10.
    - Eq. 7.10.10 is printed without the minus in the exponent, which gives negative values on slopes.
    - Roots 7.10.6–7.10.7, crust 7.10.8–7.10.9 (both for K_i).
    - K_r and tau_c from texture: 7.11.1–7.11.4. K_r changed by roots and crust: 7.11.5–7.11.10.
    - tau_c changed by roughness and crust: 7.11.12–7.11.15.
    - Not used: freezing, buried plant remains. The amount loosened by rain is eq. 2 of (31).

36. ✅ **USDA-ARS.** WEPP erosion routines in the WEPS source code, release 1.3.9 (Fortran).
    https://infosys.ars.usda.gov/svn/code/weps1/branches/weps.src_release_1.3.9/src/lib_wepp_erosion/
    - `soil_adj.for`, `init_wepp.for`: crust rate 0.02 per day, limits, and the minus in eq. 7.10.10.
    - `prtcmp.for`: 5 kinds of soil pieces (after Foster, Young & Neibling 1985). `falvel.for`: settling.
    - `param.for`: soil kept in hollows of rough ground. `yalin.for`, `shield.for`: carrying limit.
    - Very fine sand = 25 % of the sand: `init_wepp.for`.
    - Replaces Soulsby (34) and Ferguson & Church (14).

37. ✅ **Beitlerova, H., et al. (2021).** Improved calibration of the Green-Ampt infiltration module in the
    EROSION-2D/3D model using a rainfall-runoff experiment database. *SOIL*, 7, 241-253.
    https://doi.org/10.5194/soil-7-241-2021
    - `make validate`: 151 plots, nothing tuned. Model / measured soil loss = 1.34 (median), 66 % within 2×.
    - Runoff is taken from the measurement, so only erosion is tested. In the model, rain does all the erosion there,
      so the plots do not test picking up soil by flowing water.
    - Measured runoff and soil loss (`data/validation/plots.csv`, from the supplement, CC BY 4.0).

38. ⚠ **Foster, G. R., Young, R. A., & Neibling, W. H. (1985).** Sediment composition for nonpoint source
    pollution analyses. *Transactions of the ASAE*, 28(1), 133–139.
    - How much of each of the 5 kinds of soil pieces, and their sizes (`set_grains` in `soil.cpp`).
    - We have not read it. The numbers come from the USDA code (36), so cite it "as implemented in" (36).

### Why 5 kinds of soil pieces, and what is our own

| Part | Source |
|---|---|
| 5 kinds: clay, silt, small clumps, large clumps, sand | (31) p. 1002, (32) |
| Amount and size of each kind | (38), numbers from (36) `prtcmp.for` |
| Sinking speed | (36) `falvel.for` |
| Carrying limit of each kind | (31) eq. 7–10, split between kinds from (36) `yalin.for` |
| Dropping each kind by its own sinking speed | (32) section 11.5 |
| Picking up soil: one total limit and total load, in the mix of the ground | (32) 11.2.2–3, (36) `yalin.for` |
| A kind over its own limit drops even if the total still has room | **Our choice** |
| Using it in 2D cells | **Our choice**, (31) and (32) work along one slope |
| Ground keeps the same mix after soil drops, clumps never break | **Our simplification** |

(31) does not print how it handles the 5 kinds, so we cannot say our way is the same.

Text for the report:

> Sediment is divided into five particle classes (primary clay, silt and sand, small and large aggregates),
> as in WEPP and DWEPP (Bulygina et al., 2007). Class fractions and sizes follow Foster et al. (1985), as
> implemented in the USDA WEPP routines. Detachment uses the total load and total transport
> capacity, as in WEPP. Deposition is calculated separately for each class, even when the total capacity is
> not exceeded, which is our simplification.

33. ⚠ **Yalin, M. S. (1963).** An expression for bed-load transportation. *Journal of the Hydraulics
    Division, ASCE*, 89(HY3), 221–250.
    - Original transport capacity formula. We read it only in (31). The volume is 89 in (31) but 98 in (32).

10. ⚠ **Nearing, M. A., Foster, G. R., Lane, L. J., & Finkner, S. C. (1989).** A process-based soil
    erosion model for USDA-Water Erosion Prediction Project technology.
    *Transactions of the ASAE*, 32(5), 1587–1593.
    - Original WEPP article. We read the formulas in (31) and (32), not here.

11. ⚠ **Flanagan, D. C., & Nearing, M. A. (Eds.) (1995).** *USDA-Water Erosion Prediction Project:
    Hillslope Profile and Watershed Model Documentation.* NSERL Report No. 10, USDA-ARS National Soil
    Erosion Research Laboratory, West Lafayette, IN.
    - Full WEPP equations and parameter tables (K_r, τ_c).

12. ⚠ **Elliot, W. J., Liebenow, A. M., Laflen, J. M., & Kohl, K. D. (1989).** *A compendium of soil
    erodibility data from WEPP cropland soil field erodibility experiments 1987 & 88.*
    NSERL Report No. 3, USDA-ARS, West Lafayette, IN.
    - Measured K_r and τ_c for many soils. Not used directly: ours are calculated from texture with (35).

13. ⚠ **Partheniades, E. (1965).** Erosion and deposition of cohesive soils.
    *Journal of the Hydraulics Division, ASCE*, 91(HY1), 105–139.
    - Original excess-shear erosion law (optional, historical background).

## Rain

16. ⚠ **Huff, F. A. (1967).** Time distribution of rainfall in heavy storms.
    *Water Resources Research*, 3(4), 1007–1019.
    - Shape of the storm hyetograph (`rain.csv`).

17. ⚠ **Šamaj, F., Valovič, Š., & Brázdil, R. (1985).** Denné úhrny zrážok s mimoriadnou výdatnosťou
    v ČSSR v období 1901–1980. *Zborník prác SHMÚ*, 24. Bratislava: Alfa.
    - Design rain depths for return periods in CZ/SK. The title and series in particular need checking.

18. ⚠ **Wischmeier, W. H., & Smith, D. D. (1978).** *Predicting Rainfall Erosion Losses: A Guide to
    Conservation Planning.* Agriculture Handbook No. 537, USDA, Washington, DC.
    - Definition of an erosive rain (≥ 12.5 mm), the USLE framework, and annual soil loss for comparison.

## Soil variability (random K_s)

19. ⚠ **Nielsen, D. R., Biggar, J. W., & Erh, K. T. (1973).** Spatial variability of field-measured
    soil-water properties. *Hilgardia*, 42(7), 215–259.
    - Field data showing that K_s is lognormally distributed, which justifies SIMLIB `Logar`.

## Czech context and validation

20. ⚠ **Janeček, M. et al. (2012).** *Ochrana zemědělské půdy před erozí.* Metodika. Praha: ČZU.
    ISBN 978-80-87415-42-9.
    - Czech erosion methodology: K factor per soil unit (HPJ), R factor, recommended measures.

21. ⚠ **Kavka, P., Jeřábek, J., & Landa, M. (2022).** SMODERP2D — Surface runoff model.
    *Water*, 14(3), 327.
    - A comparable Czech runoff model, and Býkovice measured data for validation (if that site is used).
      The exact article title needs checking.

22. ⚠ **Panagos, P., Borrelli, P., Poesen, J., Ballabio, C., Lugato, E., Meusburger, K., Montanarella, L.,
    & Alewell, C. (2015).** The new assessment of soil loss by water erosion in Europe.
    *Environmental Science & Policy*, 54, 438–447.
    - Reference number: mean EU soil loss ≈ 2.46 t/ha/yr, for comparison with our long-term result.

## Data sources (cite with URL + access date)

23. **ČÚZK**: Digitální model reliéfu České republiky 5. generace (DMR 5G); Ortofoto ČR.
    https://geoportal.cuzk.cz. Terrain (`dem.asc`) and aerial photos.
24. **VÚMOP**: Bonitované půdně ekologické jednotky (BPEJ). Soil type and depth (`soil.asc`, `soil_depth.asc`).
25. **eAGRI / MZe**: Veřejný registr půdy LPIS. Field boundaries and land use.
26. **ČHMÚ**: precipitation data for the chosen station / event (`rain.csv`).
27. **VÚMOP**: Monitoring eroze zemědělské půdy, https://me.vumop.cz. Documented erosion events (if used).

## Software

28. ✅ **Peringer, P.** *SIMLIB/C++: SIMulation LIBrary for C++*, version 3.08. FIT VUT Brno.
    https://www.fit.vut.cz/person/peringer/public/SIMLIB/
    - All random numbers. Version 3.08 is the one on merlin, checked from `simlib.h`.

29. ⚠ **Peringer, P. (1992).** Object-Oriented Simulation Library in C++. In: *Proceedings of
    International Conference System Science XI*, Wrocław. (Listed as a publication on the SIMLIB page.)
    - Optional formal citation for SIMLIB.

## Cellular automata (general background, optional)

30. ⚠ **Toffoli, T., & Margolus, N. (1987).** *Cellular Automata Machines: A New Environment for Modeling.*
    MIT Press, Cambridge, MA.
    - Definitions of the von Neumann (4) and Moore (8) neighbourhoods, and CA as a modelling method.

## No longer used (do not cite)

14. ⚠ **Ferguson, R. I., & Church, M. (2004).** A simple universal equation for grain settling velocity.
    *Journal of Sedimentary Research*, 74(6), 933–937.
    - Was: settling velocity. Replaced by `falvel.for` (36). The formula and C1 = 18, C2 = 1
      were seen in web search results, not in the paper itself.

15. ⚠ **Dietrich, W. E. (1982).** Settling velocity of natural particles.
    *Water Resources Research*, 18(6), 1615–1626.
    - Was only an alternative to (14), never used.

34. ⚠ **Soulsby, R. (1997).** *Dynamics of Marine Sands.* Thomas Telford, London.
    - Was: critical Shields number. Replaced by `shield.for` (36).
