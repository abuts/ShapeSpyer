# NAMD DPPC–LPS Asymmetric Bilayer APL Example

This example validates the Shapespyer trajectory-based area-per-lipid calculator on an asymmetric, mixed DPPC–LPS bilayer.

## System composition

The bilayer contains 198 lipid molecules distributed asymmetrically:

| Leaflet | LPS | DPPC | Total |
| ------- | --: | ---: | ----: |
| Upper   |  48 |    6 |    54 |
| Lower   |   2 |  142 |   144 |

Both leaflets share the same instantaneous simulation-cell area, but their average areas per molecule are calculated independently:

$$
\mathrm{APL}_{upper}(t)=\frac{A_{xy}(t)}{54}
$$

$$
\mathrm{APL}_{lower}(t)=\frac{A_{xy}(t)}{144}
$$

These are leaflet-average areas per molecule. For mixed leaflets, the
calculator also reports composition-weighted APL contributions for each
component:

$$
\mathrm{APL}_i(t) = x_i \mathrm{APL}_{leaflet}(t)
$$

where $x_i$ is the mole fraction of component $i$ in that leaflet.

These component values are fraction-weighted contributions to the total
leaflet APL and are not independently resolved species-specific molecular
areas. The component contributions sum to the total leaflet APL.

## LPS representation

One complete LPS molecule is composed of several CHARMM residues:

* `ECLI`
* `AKDO`
* `AHEP`
* `AGLC`
* `AGAL`

Each complete LPS molecule contains one `ECLI` lipid-A anchor. The calculator therefore uses:

```text
--lipid-alias LPS=ECLI
```

to count one representative residue per LPS molecule while reporting the molecular species as `LPS`.

## Files

```text
inp/DPPC_LPS_bilayer.pdb
runs/DPPC_LPS_apl_sample_5frames.dcd
ref/apl_summary.json
ref/apl_timeseries.csv
```

The DCD is a compact 5-frame trajectory containing NAMD/CHARMM unit-cell records.

## Run the example

From the Shapespyer repository root:

```bash
shapespyer-apl \
    --dcd examples/NAMD_DPPC_LPS_Asymmetric_Bilayer/runs/DPPC_LPS_apl_sample_5frames.dcd \
    --reference examples/NAMD_DPPC_LPS_Asymmetric_Bilayer/inp/DPPC_LPS_bilayer.pdb \
    --lipid-resname DPPC \
    --lipid-alias LPS=ECLI \
    --geometry asymmetric-bilayer \
    --output shapespyer-apl-dppc-lps
```

## Expected result

The reference structure should be classified as:

```text
Selected lipids in structure: 198
Upper lipids used for APL: 54
Lower lipids used for APL: 144
```

The expected leaflet compositions are:

```text
Upper: 48 LPS + 6 DPPC
Lower: 2 LPS + 142 DPPC
```

For the included sample trajectory, the expected means are approximately:

```text
Upper mean APL: 156.88516 A^2
Lower mean APL: 58.83194 A^2
```
For the mixed leaflets, the mean composition-weighted APL contributions
are approximately:

```text
Upper:
  DPPC:  17.43168 A^2
  LPS:  139.45348 A^2

Lower:
  DPPC:  58.01483 A^2
  LPS:    0.81711 A^2

Reference results are stored in `ref/`. Floating-point comparisons should use a numerical tolerance rather than exact textual equality.

