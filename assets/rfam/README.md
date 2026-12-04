# Rfam model names

- Source: Rfam 15.1, https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/ (licence: CC0)
- `Rfam.cm` md5 `07e11b5779200f3b7ea07fd3bd4f546a`
- `Rfam.clanin` md5 `9c526f544f0b2789f8e15f5de746f92a`
- `rfam_15.1_families.txt`: all 4,227 model names, one per line, in `Rfam.cm` order.

Generated from `Rfam.cm` (NAME of each `INFERNAL1/a` block only; the `HMMER3/f`
filter block repeats the NAME and is skipped):

    awk '/^INFERNAL1/{f=1;next} f&&/^NAME/{print $2;f=0}' Rfam.cm > rfam_15.1_families.txt

## Subsets (`bin/rfam_subset.py --set ...`)

- `mirna` (313): name starts with `MIR`.
- `plant` (632): `mirna`, plus lower-cased name starting with `snor` or `snod`,
  plus exact names U1 U2 U4 U5 U6 U11 U12 U4atac U6atac U3 U54 RNase_MRP,
  plus lower-cased name containing `plant_srp`, `plant_u`, `plastid`, `rnase_mrp`,
  `acea_u3` or `telomerase`.
- `all` (4,227): everything.
- `custom`: names listed in `--custom-list` (blank and `#` lines ignored); a name
  absent from the model set exits 2.

The `telomerase` rule also matches four non-plant telomerase RNAs, kept on purpose so
`plant` reproduces the existing 632-model plant set exactly: `Telomerase-vert`,
`Telomerase-cil`, `Sacc_telomerase`, `Telomerase_Asco`.
