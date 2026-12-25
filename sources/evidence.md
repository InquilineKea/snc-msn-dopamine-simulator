## Human microscopy: attribution and limits

Four original JPEG figures are included for offline inspection, as published
in the NLM [PMC Open Data archive](https://pmc.ncbi.nlm.nih.gov/tools/pmcaws/).
Local names replace the first slash of the versioned object key with a hyphen.
`tissue.js` crops and pairs selected panels at display time, sometimes reversing
their order to put a comparator first. Labels outside the images are ours.
The original authors' staining, arrows, brightness and contrast are unchanged.
The studies are independent; fields are not registered, matched longitudinally
or used for fitting. Colors do not indicate comparable protein concentrations.

- Mazumder, Bahar, Shepherd and Prasad (2022), [Post-mortem brain histological
  examination in the substantia nigra and subthalamic nucleus in Parkinson's
  disease following deep brain stimulation](https://doi.org/10.3389/fnins.2022.948523),
  [Fig. 1B](https://pmc-oa-opendata.s3.amazonaws.com/PMC9516394.1/fnins-16-948523-g001.jpg),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Control and PD
  without DBS, not the third PD-DBS column. TH identifies dopamine neurons;
  H&E is a general stain and GFAP highlights astrocytes. Scale bars (50 um)
  are in the original rightmost column.
- Moors et al. (2021), [The subcellular arrangement of alpha-synuclein
  proteoforms in the Parkinson's disease brain as revealed by multicolor
  STED microscopy](https://doi.org/10.1007/s00401-021-02329-9),
  [Fig. 4a](https://pmc-oa-opendata.s3.amazonaws.com/PMC8357756.1/401_2021_2329_Fig4_HTML.jpg),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Deconvolved
  STED: merged channels vs. one channel of the same nigral neuron with a
  Lewy body. The Ser129-p stain detects a phosphorylated form, not total
  alpha-synuclein. Bars: 5 um.
- Kandratavicius, Monteiro, Hallak, Carlotti, Assirati and Leite (2013),
  [Microtubule-Associated Proteins in Mesial Temporal Lobe Epilepsy with and
  without Psychiatric Comorbidities and Their Relation with Granular Cell
  Layer Dispersion](https://doi.org/10.1155/2013/960126),
  [Fig. 2a-d](https://pmc-oa-opendata.s3.amazonaws.com/PMC3771259.1/BMRI2013-960126.002.jpg),
  [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). Control vs.
  epilepsy: d/c (hilus) and b/a (granule layer). Surgical and autopsy
  acquisition differ. Regional MAP2 immunoreactive area is not a cell or
  spine count; it changed in different directions across regions. Bar: 50 um.
- Liu, Dzurova, Al-Kaaby, Mills, Sisodiya and Thom (2020), [Granule Cell
  Dispersion in Human Temporal Lobe Epilepsy: Proteomics Investigation of
  Neurodevelopmental Migratory Pathways](https://doi.org/10.3389/fncel.2020.00053),
  [Fig. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC7090224.1/fncel-14-00053-g0001.jpg),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). F-I vs. right
  fields of A-D: NeuN, MAP2, calbindin and ZnT3. Both cases had mesial
  temporal lobe epilepsy. The 50 um reference is in A, right.

Original JPEG SHA-256 digests, keyed by article version:

```text
PMC9516394.1  ba70eff1deda82d47d5eaec98ee63b0775f1a438932673bcfee9dd5421ce8015
PMC8357756.1  ff4535c60661d901e648f374616ca2b31ec8068d181c096d612d70e276d63236
PMC3771259.1  62e235a1deffedd10fda475acb5286c7ba0299b38fcd1ea95404688cd9d48560
PMC7090224.1  e3582db7aae993e18eab5e598f60f3fae9bc27986a256baa93405bfc7daa4f37
```

## Structure coordinates

The wwPDB archive distributes [coordinates under CC0](https://www.rcsb.org/pages/usage-policy).
`backbones.js` is generated numeric data, not a third-party viewer. Each
entry includes its PDB version, chain IDs and SHA-256 of the uncompressed
legacy PDB file. The bytes from PDBe (`www.ebi.ac.uk/pdbe/entry-files/download/pdb<ID>.ent`,
lowercase ID) were matched to the corresponding wwPDB archive record.
For each selected chain, retain ATOM CA with blank or A alternate location,
exclude negative-numbered receptor fusion residues, and round x/y/z in
angstroms to integers in hundredths of an angstrom. Split traces at chain
changes, nonconsecutive residue numbers or distances over 4.5 angstroms.
For VMAT2 and DAT also retain HETATM LDP positions. The rendering uses
orthographic projection, not a simulation of binding or molecular motion.
The 1 nm ruler corresponds to 10 angstroms in the projected plane.

| Protein | PDB ID and chains | Experimental context / primary source |
| --- | --- | --- |
| VMAT2 | 8JTB A | [Human VMAT2 with dopamine](https://doi.org/10.1038/s41422-024-00974-9) |
| DAT | 8Y2D A | [Human DAT with dopamine](https://doi.org/10.1038/s41586-024-07796-0) |
| TH | 7A2G ABCD | [Substrate-free human tetramer](https://doi.org/10.1038/s41467-021-27657-y) |
| MAO-A | 2Z5X A | [Human, harmine complex](https://doi.org/10.1073/pnas.0710626105) |
| MAO-B | 2V5Z A | [Human, safinamide complex](https://doi.org/10.1021/jm070677y) |
| D1-D5 | 8IRR, 8IRS, 8IRT, 8IRU, 8IRV; R | [Xu et al., rotigotine complexes](https://doi.org/10.1038/s41422-023-00808-0); D2 reused for the autoreceptor |
| A2A | 5G53 A | [Human receptor, engineered G protein omitted](https://doi.org/10.1038/NATURE18966) |
| PKA | 4WB5 A | [Human catalytic alpha subunit](https://doi.org/10.1073/pnas.1424206112) |
| PDE10A | 2ZMF A | [Human C-terminal GAF domain](https://doi.org/10.1074/jbc.M800595200) |
| GABA-A | 6HUP ABCDE | [Human alpha1/beta3/gamma2L construct](https://doi.org/10.1038/s41586-018-0832-5) |
| AMPA | 6QKC ABCD | [Rat GluA1/2 core chains](https://doi.org/10.1126/science.aav9011) |
| NMDA | 5UOW ABCD | [Xenopus GluN1/2A/2B core chains](https://doi.org/10.1126/science.aal3729) |
| Alpha-synuclein | 8A9L A | [Yang et al., Lewy fold from human brains with PD, PDD or DLB](https://doi.org/10.1038/s41586-022-05319-3); one ordered chain, not a whole Lewy body |

Experimental constructs, omissions and different species limit interpretation.
No structure establishes an individual donor's protein content or conformation.
The tissue photographs, protein coordinates and electrical calibration are three
distinct evidence sources.

### Additional wwPDB data

`feedback-structures.js` uses the same CC0 coordinate format as `backbones.js`.
The uncompressed wwPDB divided archive and PDBe legacy PDB files matched by
SHA-256. Entry versions and those digests are embedded with the data. Only
deposited alpha carbons and selected ligand coordinates were retained.

| Structure | PDB version, chains | Context |
| --- | --- | --- |
| NQO1 WT | [2F1O](https://www.rcsb.org/structure/2F1O) 1.4 A | [Human, dicoumarol complex](https://doi.org/10.1021/bi0600087); PDB 138/186 correspond to UniProt P15559 Arg139/Pro187 |
| NQO1 P187S | [4CET](https://www.rcsb.org/structure/4CET) 1.3 A | Human, dicoumarol complex; resolved chain ends at 224 |
| NQO1 R139W | [5A4K](https://www.rcsb.org/structure/5A4K) 1.3 A | Human, full-length variant protein, not the exon-skipped product |
| DA-bound TH | [6ZVP](https://www.rcsb.org/structure/6ZVP) 1.2 ABCD | Human TH1 numbering; four LDP ligands, each trace starts at modeled Ser40. Regulatory region is backbone-only; no phosphate modeled |
| PSD-95 PDZ1/2 | [3GSL](https://www.rcsb.org/structure/3GSL) 1.2 A | [Rat tandem PDZ domains](https://doi.org/10.1038/nchembio.498) |
| PSD-95 PDZ3 | [1BE9](https://www.rcsb.org/structure/1BE9) 1.4 A | [Rat PDZ3, CRIPT peptide omitted](https://doi.org/10.1016/S0092-8674%2800%2981307-0) |
| PSD-95 SH3/GK | [1KJW](https://www.rcsb.org/structure/1KJW) 1.4 A | [Rat integrated module](https://doi.org/10.1016/S1097-2765%2801%2900411-7) |

NQO1 is a dimer; each viewer entry isolates a single chain with its FAD
coordinates. Site indices refer to the flattened alpha-carbon trace, not
residue numbers. Dicoumarol is omitted and crystallographic FAD is not a
measure of live occupancy. The PSD-95 modules are independent structures,
not an experimentally determined full-length orientation or donor proteins.

