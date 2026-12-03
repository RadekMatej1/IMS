# Test fields

Three made-up fields for testing the model. They are not real places, but they are built to look like
typical Czech arable land. The files were generated once, and the generator was not kept.

Run any field with any storm and any settings:

```
./model data/fields/<field> data/storms/<storm>.csv data/settings/<settings>.txt
```

## Files in each field folder

| File | Content | Unit |
|---|---|---|
| `dem.asc` | terrain elevation (DEM = Digital Elevation Model) | m a.s.l. |
| `soil.asc` | soil/surface id per cell, which points to a row in `soils.csv` | – |
| `soil_depth.asc` | soil thickness above bedrock | m |
| `drain_cell.asc` | *optional*: 1 = inner drain cell (ditch, land outside the field), 0 = normal | – |
| `soils.csv` | parameters for every id used in `soil.asc` | SI |

- All maps are ESRI ASCII Grid. The first data row is **north**, and the first value in a row is **west**.
- **Every edge cell is a drain** (set in code by `build_grid`). Water that reaches the edge of the
  map leaves the model, and the terrain decides where that happens. Drain cells get no rain and are not
  counted in the field area.
- All three fields use 2 m cells.

## Overview

| Field | Cells | Field area | Elevation | Main slope | Water leaves through |
|---|---|---|---|---|---|
| `plane` | 30 × 50 | 0.54 ha | 295.1–300.0 m | 5 % to the south | south edge (and a little over the side edges) |
| `valley` | 50 × 70 | 1.31 ha | 239.8–253.0 m | 6 % along a valley to the south-east | south-east corner |
| `l_field_road` | 60 × 60 | 1.10 ha | 194.1–200.0 m | 4 % to the east, 1 % to the south | road ditch, then east and south edges |

The field area counts only cells that are not drains.

---

## `plane`: sanity check

A tilted flat plane with **one soil everywhere** (1 `loam_cereals`) and **the same depth everywhere**
(0.80 m). There is no terrain roughness.

Because every cell is the same, any difference between cells comes from the model itself (edges,
drains, flow) and not from the data. That makes it the first field to run after any code change.

What to expect:
- Water depth grows from the top (north) edge towards the bottom (south) edge. Along a row it is the
  same everywhere, except next to the side edges.
- About 80 % of the outflow leaves through the south edge. About 10 % spills over each side edge,
  because the edge drains act like the edge of a table.
- Nothing leaves through the north edge, which is uphill.

## `valley`: runoff concentration

A field in a shallow valley. The valley line runs from the north-west corner to the **south-east
corner**, falling 6 %. The sides rise 8 % away from the valley line, so water from the whole
field gathers in the middle and leaves at the south-east corner. The terrain has a few
centimetres of smooth random roughness, which makes small puddles.

| id | Name | Where |
|---|---|---|
| 3 | `silt_loam_maize` | most of the field |
| 7 | `loam_maize` | irregular patches, about 30 % of the field |
| 4 | `silt_loam_grass` | grass strip at the south-east outlet, about 16 m wide |

**Soil depth** is 0.28–1.45 m. It is thick along the valley bottom, where soil washed down from the
slopes collects, and thin on the sides, with about ±30 % smooth variation on top.

What to expect:
- A concentrated flow path along the valley line, with the deepest water of the three fields
  (about 220 mm at the peak of the torrential storm on dry soil).
- All outflow leaves through the south and east edges near their corner.
- **Measure tests:** this is the field for grass strip tests, e.g. remove the strip (4 → 3) or make
  it wider in `soil.asc`, then compare the outflow.

## `l_field_road`: L-shaped field with a road and ditch

The terrain falls **4 % to the east** and 1 % to the south, with a few centimetres of smooth
roughness.

```
 west                      east
 ┌──────────────┬─┬─┬───────┬────────┐  north
 │              │ │ │       │outside │
 │ sandy loam   │R│D│ clay  │(drains)│
 │ (bare)       │O│I│ loam  ├────────┘
 │ + loam       │A│T│(cereal│
 │   patches    │D│C│+ loam │
 │              │ │H│patches│
 └──────────────┴─┴─┴───────┘           south
   cols 0–29    30 31 32  33–59
```

- **Road:** asphalt (id 9), columns 30–31, running north–south across the slope, so water running
  east has to cross it.
- **Ditch:** drain cells in column 32, along the downhill (east) side of the road, cut 0.5 m
  into the terrain (both the DEM and the soil depth are 0.5 m lower there). Water running off the
  western part and the road falls into it. It is only one cell (2 m) wide, so in `drain_cell.asc` it
  is the single column of 1s in every row.
- **Outside the field:** the north-east block (rows 0–29, columns 40–59) is not part of the field.
  It is drain cells, so the field is L-shaped.
- Together these are 609 inner drain cells, stored in `drain_cell.asc`.

| id | Name | Where |
|---|---|---|
| 5 | `sandy_loam_bare` | west of the road (bare, e.g. freshly sown) |
| 8 | `loam_bare` | patches west of the road, about 30 % |
| 9 | `asphalt` | road |
| 6 | `clay_loam_cereals` | east of the road |
| 1 | `loam_cereals` | patches east of the road, about 30 % |

**Soil depth** grows from about 0.4 m on the upper (west) side to about 1.2 m on the lower (east)
side, with ±30 % smooth variation. The range is 0.30–1.37 m, and the road is 0.30 m.

What to expect:
- Most of the outflow goes into the road ditch (about 60 % in the torrential storm on dry soil). The
  rest leaves through the east and south edges, and nothing leaves through the north and west edges.
- The bare sandy loam west of the road has low Manning n and high erodibility, so it is where erosion
  should be strongest once erosion is added.
- **Measure tests:** fill the ditch (remove its drain cells), add a grass strip above the road, or
  change the bare soil to a crop.

---

## Soil parameters

| id | Name | Porosity | Manning n | d₅₀ [m] | K_s [m/s] | ψ [m] | τ_c [Pa] | K_r [s/m] | n of bare soil |
|---|---|---|---|---|---|---|---|---|---|
| 1 | loam_cereals | 0.463 | 0.080 | 2e-5 | 9.4e-7 | 0.0889 | 4 | 0.004 | 0.03 |
| 3 | silt_loam_maize | 0.501 | 0.050 | 3e-5 | 1.8e-6 | 0.1668 | 3 | 0.008 | 0.03 |
| 4 | silt_loam_grass | 0.501 | 0.240 | 3e-5 | 1.8e-6 | 0.1668 | 10 | 0.0005 | 0.03 |
| 5 | sandy_loam_bare | 0.453 | 0.030 | 1e-4 | 3.0e-6 | 0.1101 | 2 | 0.012 | 0.03 |
| 6 | clay_loam_cereals | 0.464 | 0.080 | 1e-5 | 2.8e-7 | 0.2088 | 5 | 0.003 | 0.03 |
| 7 | loam_maize | 0.463 | 0.050 | 2e-5 | 9.4e-7 | 0.0889 | 3.5 | 0.006 | 0.03 |
| 8 | loam_bare | 0.463 | 0.030 | 2e-5 | 9.4e-7 | 0.0889 | 3 | 0.010 | 0.03 |
| 9 | asphalt | 0 | 0.013 | 0 | 0 | 0 | 1e6 | 0 | 0.013 |

**These values are placeholders, to be checked before use in the report:**
- Porosity, K_s and ψ come from the Rawls, Brakensiek & Miller (1983) Green–Ampt table by soil
  texture, written from memory.
- Manning n comes from Engman (1986) overland-flow values, and the asphalt value from Chow (1959).
- τ_c and K_r are rough WEPP cropland ranges (Elliot 1989; Flanagan & Nearing 1995).
- d₅₀ is a typical grain size for the texture.

## Results so far

Torrential storm (`torrential_30min.csv`, 40 mm in 30 min). Each cell shows the share of the rain that
left the field:

| Field | dry soil (`dry.txt`, saturation 0.2) | wet soil (`wet.txt`, saturation 0.7) |
|---|---|---|
| plane | 0.66 | 0.76 |
| valley | 0.51 | 0.66 |
| l_field_road | 0.62 | 0.73 |

The water balance error was 0.0000 % in every run. There is no erosion yet, so sediment out is 0.
