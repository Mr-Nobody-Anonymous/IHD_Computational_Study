# PCSK9 Interface Polarity, Mutagenesis & Cavity Deep Study

## 1. Epistemic Scope
- All structural metrics below are deterministic geometric measurements from five deposited mmCIF structures (`2P4E`, `3BPS`, `3GCX`, `3P5C`, `4NMX`).
- Experimental mutational free-energy changes (`ddG_exp_kcal_mol`) come directly from Kwon et al. (*PNAS* 2008, `data/experimental/kwon_2008_alanine_scanning.csv`).
- No binding free energies or affinities are predicted for unliganded cavities; cavity analysis reports geometric volume (`A^3`), depth (`A`), ray enclosure fraction, and mouth exposure (`A^2`) only.

## 2. Interface Polarity & Contact Geometry (3GCX, 3BPS, 3P5C)
- **Why `R194A` (`ddG_exp = 1.75` kcal/mol) under-scores on total SASA:** mean total burial is only `27.4` A^2 and nonpolar burial is `2.9` A^2, yet `ARG194` forms `2.0` conserved intermolecular salt-bridge pairs (`NH1/NH2` to `LDLR ASP310 OD1/OD2`, `<=4.0 A`) and `2.33` sidechain H-bonds across all three complexes.
- **Why `S153A` (`ddG_exp = 0.10` kcal/mol) over-scores on total SASA:** mean total burial is `51.1` A^2 (`40.5` A^2 polar), but `42.8` A^2 comes from backbone `N`/`O` burial; the sidechain atoms beyond `CB` removed by `S153A` bury only `1.29` A^2 on average (`1.71` A^2 in high-resolution `3GCX`/`3BPS`), with `0.0` H-bonds and `0.0` salt bridges.
- **Primary hydrophobic anchor `F379A` (`ddG_exp = 3.00` kcal/mol):** combines `45.4` A^2 nonpolar burial with `3.33` antiparallel backbone H-bonds to `LDLR CYS308`.

## 3. Correlation & Leave-One-Out Checks vs Kwon et al. (2008) (n = 8 LOF mutants)
| Model / Feature | Pearson r (p) | Spearman rho (p) | LOO RMSE (kcal/mol) | LOO Q^2 | LOO r | LOO rho |
|---|---|---|---:|---:|---:|---:|
| Total SASA (baseline) | +0.633 (0.0923) | +0.405 (0.3199) | 0.981 | -0.410 | -0.123 | +0.143 |
| Nonpolar SASA | +0.543 (0.1645) | +0.309 (0.4556) | 0.932 | -0.275 | +0.154 | +0.095 |
| Polar SASA | +0.007 (0.9870) | -0.084 (0.8435) | 1.137 | -0.894 | -0.910 | -1.000 |
| Sidechain SASA | +0.711 (0.0479) | +0.762 (0.0280) | 0.902 | -0.194 | +0.425 | +0.595 |
| Removed-from-Ala SASA (>CB) | +0.568 (0.1423) | +0.714 (0.0465) | 0.973 | -0.387 | +0.268 | +0.238 |
| Sidechain contacts (<=4.5A) | +0.922 (0.0011) | +0.952 (0.0003) | 0.455 | +0.696 | +0.835 | +0.857 |
| Nonpolar SASA + Salt bridge | +0.689 (0.0589) | +0.667 (0.0710) | 0.959 | -0.348 | +0.280 | +0.191 |
| Nonpolar SASA + Sidechain H-bond | +0.744 (0.0344) | +0.857 (0.0065) | 0.880 | -0.136 | +0.437 | +0.595 |
| Nonpolar SASA + All H-bond | +0.895 (0.0026) | +0.809 (0.0149) | 0.589 | +0.491 | +0.722 | +0.714 |
| Nonpolar SASA + Salt bridge + Sidechain H-bond | +0.744 (0.0342) | +0.786 (0.0208) | 0.897 | -0.179 | +0.423 | +0.571 |
| Sidechain SASA + All H-bond | +0.943 (0.0004) | +0.952 (0.0003) | 0.510 | +0.619 | +0.815 | +0.857 |
| Sidechain contacts + Salt bridge | +0.923 (0.0011) | +0.952 (0.0003) | 0.488 | +0.650 | +0.809 | +0.786 |

- **Methodological note on `R194A` in LOO:** `R194A` is the only tested mutant with a sidechain salt bridge (`2.0` pairs vs `0.0` for the other 7). In Leave-One-Out CV, holding out `R194A` leaves zero salt-bridge variance in the 7 training rows, so any model relying solely on `salt_bridges_sidechain` cannot learn a salt-bridge weight out-of-sample. Features that capture both polar/H-bond engagement and nonpolar packing (`Sidechain SASA + All H-bond` LOO `Q^2 = +0.62`, `Sidechain contacts <=4.5 A` LOO `Q^2 = +0.70`) generalize across LOO folds, though `n = 8` remains a small mechanistic panel.
- **Gain-of-function `D374Y` (`ddG_exp = -1.91` kcal/mol):** excluded from linear LOF regression because tyrosine introduces an aromatic ring and H-bond donor absent in wild-type `ASP374`.

## 4. Geometric Cavity Mapping Across Five Crystal Structures
| PDB | Res (A) | EGF-A Mean Enc | EGF-A Mean Depth (A) | Prodomain-Cat Max Vol (A^3) | Prodomain-Cat Max Depth (A) | CHRD Max Vol (A^3) | CHRD Max Depth (A) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2P4E | 1.98 | 0.141 | 0.24 | 184.0 | 6.40 | 386.0 | 14.14 |
| 3GCX | 2.70 | 0.121 | 0.15 | 877.0 | 15.00 | 0.0 | 0.00 |
| 3BPS | 2.41 | 0.117 | 0.16 | 819.0 | 15.00 | 0.0 | 0.00 |
| 3P5C | 4.20 | 0.122 | 0.18 | 885.0 | 15.65 | 274.0 | 14.90 |
| 4NMX | 1.85 | 0.110 | 0.13 | 85.0 | 5.74 | 0.0 | 0.00 |

- **Flat EGF-A PPI surface vs enclosed domains:** across all five structures, the EGF-A contact shell shows low ray enclosure (`0.110` to `0.141`) and negligible mean depth (`0.13` to `0.24 A`), whereas enclosed cavities in the Prodomain-Catalytic/CHRD hinge and groove (`85.0` to `885.0 A^3`, max depth `5.4` to `15.7 A`, enclosure `0.74` to `0.86`) and the ordered CHRD M1-M2-M3 inter-module pocket (`274.0` to `386.0 A^3` in `2P4E` and `3P5C`, max depth `14.1` to `14.9 A`, enclosure `0.90` to `0.97`) form true 3D pockets.
- **Construct and disorder caveats:** `3BPS` and `3GCX` lack modeled density for ~60 CHRD loop residues present in `2P4E` and `3P5C`, leaving the CHRD inter-module cavity open in those two coordinates. `4NMX` is a CHRD-truncated construct (`PCSK9(deltaCRD)`, `SER153..PRO446`).
- **Peptide inhibitor comparison (`4NMX` Pep2-8):** the 13-residue peptide buries `382.4` A^2 on the catalytic domain (`233.0` A^2 nonpolar, `149.4` A^2 polar), matching the multi-residue flat PPI footprint without requiring a deep Ro5 pocket.
