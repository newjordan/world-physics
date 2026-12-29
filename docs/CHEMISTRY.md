# Reading a chemical core

[Download the World 22 chemical atlas at 24 km spacing](https://github.com/newjordan/world-physics/releases/download/v0.5.0/chemistry-22-24.html) and open it in a browser. The file includes the mineral and element inventories for all 177 beds in 70 sampled columns. It works without a server.

For the data alone, download the [spreadsheet](https://github.com/newjordan/world-physics/releases/download/v0.5.0/beds-22-24.csv), [core profiles](https://github.com/newjordan/world-physics/releases/download/v0.5.0/cores-22-24.json) and the [matching surface and history](https://github.com/newjordan/world-physics/releases/download/v0.5.0/realm-22-24.json). The profiles can be opened directly with `cargo run --release --locked -- cores cores-22-24.json survey.html` from the source checkout.

Use the [current online atlas](https://newjordan.github.io/world-physics/chemistry-22-24.html) to save requests for a particular core and depth. The [agent](AGENT.md#query-a-chemical-survey) reads the same profiles directly, including single-core files. You can also use the current CLI to open an older core file in the updated viewer.

## Find a thin copper-rich bed

Leave the map on copper and choose **Peak in all beds**. The atlas jumps to **180, 12 km**. This is the fifth bed down, a layer of volcanic sandstone about 1.21 m thick. It begins 136.47 m below the local surface. The bed has 508.9427 ppm copper. The sandstone at the top of the same core has 66.18084 ppm.

1. Type **137** into the depth box to inspect that horizon across the grid. The map reads each core at the same distance below its own surface. **Peak at depth** selects the highest positive reading in this slice.
2. Change the element to lithium. At 137 m the same sandstone contains 56.9991 ppm lithium. Select the sixth bed in the core log. The rock still has the same name, but the lithium reading falls to 7.631308 ppm.
3. Choose **Most beds** to visit the 21-bed core at **180, 36 km**. Select the second bed, then the third. The first of these is glassy hawaiite hyaloclastite. The next is dunite rich in forsterite. Select a phase in the sidebar to see where it occurs across the grid.

![A copper depth slice, a west to east section and the selected bed in World 22](chemical-atlas.png)

The map shows one tile per sampled column. The highlighted row is the west-to-east section below the map. The section aligns the tops of all the cores. It shows **depth below ground**, even on the seabed. It does not preserve differences in surface elevation. Select a column or use the arrow keys on the map. Click the section to set the depth or focus it and use ↑ and ↓ to move one bed at a time. Very thin layers can fall between pixels. All beds are available in the log.

## What was the planet like when the rock formed?

Choose **Most beds** and select the first bed of the 21-bed core. The climate display jumps to epoch 15, which ended 180 million years ago. At the end of that epoch the model gives a planetary surface temperature of 8.23 °C and atmospheric CO₂ of 544.3 ppm. The hawaiite layer immediately underneath was laid in epoch 7. Select it to jump back another 160 million years.

Move the slider to compare epochs. **Bed epoch** returns to the selected bed. Each graph spans the lowest to highest reading for that quantity. The curves show the planet-wide climate at the end of each 20-million-year interval. The core still shows the rocks present today. The climate record gives no local burial temperatures or exact dates for mineral formation.

## Understand the colours

The palette is calculated separately for each element or solid phase. Positive readings from all beds in the file are sorted into ten colour bands by rank. Identical values receive the same midrank. Each bed of positive thickness counts once. Zero-thickness entries stay in the log and are excluded from ranks and peak searches. The scale stays fixed as you move down through a world, so colours are comparable between depths in the same file for the same measurement. Reopening a single core gives a new scale for that core.

Pale cream indicates a measured zero. Grey indicates missing data or a depth beyond the simulated stack. A tiny positive value can be the highest in a file. Use the numeric readings to compare abundance between elements, files or worlds. When peaks tie, the first in row order wins. A whole-stack search visits each core from top to bottom.

## Generate and share

```sh
cargo run --release --locked -- chemistry 22 24 chemistry-22
```

The arguments are the world seed, spacing in kilometres from 4 through 48, and a new directory. Use a release build. The 24-epoch simulation can take many minutes, including preparation of the planet before the first epoch. Computational cost varies by seed and spacing. The planet’s carbon cycle can take very small time steps on some seeds. Changing column spacing only affects the regional part of the calculation. The original `--example generate` entry point writes the same outputs.

| File | Contents |
|---|---|
| `chemistry.html` | Self-contained interactive map, section and core logs |
| `cores.json` | Chemical profiles in drilling order |
| `realm.json` | Surface values, geology, drainage and simulation history in the existing format |
| `surface.png` | Surface rock types |

Choose **Export CSV** for a spreadsheet with one row per bed. Filter by coordinates and plot `Cu_ppm` against `top_m` for a copper profile. The bed number starts at 1 in each core. The columns ending in `_pct` give percentages of solid mass, including glass. Blank readings indicate missing data. A measured zero is written as 0.

Choose **Save all cores** or **Save this core** for JSON. To reopen either JSON file as an interactive atlas, supply an unused output filename.

```sh
cargo run --release --locked -- cores chemistry-22/cores.json reopened.html
```

## Read the data

The `world-physics-cores-1` format holds the chemical realm version, seed, epoch count, spacing `grid_n` in kilometres, simulated column area `column_km2` and a row-major `columns` array. Each column has coordinates `x` and `y` in kilometres from the northwest, elevation `elev_m`, crust type, drainage class and a `stack` in surface-first order. The area of one column is 1 km² in these runs. Sampling a column every 24 km does not imply a measurement for the whole 24 × 24 km block.

- Each bed retains its `kind`, `name`, `born` epoch index and `thickness_m` from the realm export. Sum the thicknesses above a bed to find its top. A depth exactly at a contact belongs to the lower bed. Very small rounding differences can arise from the exported thicknesses. Numerical residues can leave extremely thin layers. Inspect the thickness alongside the concentration.
- The optional `climate` object includes `epoch_years` and a `history` array. Look up a bed’s `born` value in this array. Each entry copies `t`, `t_k_end` (kelvin) and `p_co2_ppm_end` (ppm) from the corresponding epoch in the realm export. The two files and CSV count epochs from zero. The viewer labels them from 1 to 24. Subtract 273.15 from kelvin to get degrees Celsius.
- `trace_ppm` records Ag, Au, B, Be, Co, Cr, Cu, F, Li, Pb, S, Sn, Zn and Zr. It uses the same formula and precision as the surface assay. Each element's mass is divided by total bed mass, including pore water and solutes, then multiplied by one million.
- `phase_fraction` maps crystalline phase names to mass fractions of solids. An absent phase in a measured solid has zero mass. `glass_fraction` is the mass fraction of glass or melt. These share a denominator that excludes pore fluid. When the bed has no solid mass the glass fraction is null. The viewer converts these fractions to percentages.
- Match columns to the accompanying `realm.json` by coordinates and check the seed, spacing, version and epoch count first. Runtime measurements such as `one_water.secs` can change between otherwise identical runs. Keep the input files together.

For example, this reads the copper profile from the 24 km export in Python.

```python
import json
from pathlib import Path

data = json.loads(Path("chemistry-22/cores.json").read_text())
core = next(c for c in data["columns"] if (c["x"], c["y"]) == (180, 12))
top = 0
for bed in core["stack"]:
    bottom = top + bed["thickness_m"]
    print(f"{top:8.2f}–{bottom:8.2f} m   {bed['trace_ppm']['Cu']:10.5f} ppm   {bed['name']}")
    top = bottom
```

The chemical simulation has its own grid, elevation and geological history. A matching seed and coordinates in the regional atlas do not establish that two samples describe the same body of rock. Each core is a simulated inventory. Its concentrations alone cannot establish ore continuity, extractable quantities or mineral reserves. Read the [simulation notes and validation gaps](SIMULATOR.md) for context.
