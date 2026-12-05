# Test 02: Were the pyramids built on water and fault lines?

Data and code for Proof of Pattern, Episode 2.

**Claim tested:** pyramids sit closer to rivers, the coast and tectonic fault lines than chance would predict, as an "earth energy" placement would.

**Verdict: split.** Rivers: SIGNAL, but it comes entirely from Egypt and Sudan on the Nile. Coast: NOISE. Fault lines: NOISE.

## Results

Typical (median) distance from the 54 sites, against 5,000 sets of random land points drawn from the same regions:

| Feature | Pyramids | Random (average) | Random as close or closer |
| --- | --- | --- | --- |
| Nearest mapped river | 21 km | 40 km | 24 of 5,000 (0.5%) |
| Nearest river, Egypt removed | 36 km | 31 km | 78% |
| Coast | 132 km | 139 km | 40% |
| Tectonic plate boundary | 344 km | 332 km | 65% |

## The method

1. For each site, distance to the nearest point on: mapped rivers, the coastline, and tectonic plate boundaries.
2. For each of the 10 regions, random land points are drawn from the area the sites cover plus a 3-degree margin.
3. Each random set has the same number of points per region as the real sites. 5,000 sets per feature.
4. The river test is repeated without Egypt, whose 12 sites all sit on the Nile.

## Data

Not included in this repo; download into a `data/` folder:

```
mkdir data && cd data
curl -LO https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_rivers_lake_centerlines.geojson
curl -LO https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_rivers_north_america.geojson
curl -LO https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_rivers_europe.geojson
curl -LO https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_coastline.geojson
curl -LO https://raw.githubusercontent.com/fraxen/tectonicplates/master/GeoJSON/PB2002_boundaries.json
```

Sources: Natural Earth 1:10m rivers and coastline (public domain); plate boundaries from Bird (2003), "An updated digital model of plate boundaries," via the fraxen/tectonicplates repository.

## Run it yourself

```
pip install numpy scipy global-land-mask
python water_test.py
```

## Caveats

- The river map shows major rivers, not every stream. Small rivers near some sites (for example, the Supe near Caral) are missing. This affects real and random points alike, but a finer map could shift the numbers.
- Plate boundaries are the largest fault systems only; smaller faults are not tested.
- Caves and springs are not tested: there is no worldwide map of them. Know one? Open an issue.

## License

MIT License. Copyright (c) 2026 MWK LLC. See `LICENSE`.
