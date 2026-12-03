# The built-in steps

## `pdb_redo`: PDB-REDO re-refinement

Downloads the entry's archive from the PDB-REDO databank and unpacks the
re-refined model, maps and reports into `validation/pdb-redo/`, leaving out
Coot scripts, compressed copies and other duplicates. The databank keeps
only the latest PDB-REDO run of each entry. X-ray entries only. Option:
`timeout` (seconds, default 120).

## `auspex`: diffraction data diagnostics

[AUSPEX](https://www.auspex.de) plots the deposited amplitudes and
intensities, their sigmas and their ratio against resolution, and flags ice
rings and other pathologies, in one three-panel image per data type. Its
ice-ring scores and its count of beamstop-shadow outliers (NEMOs) are
recorded and shown in the README. Runs in Docker on the MTZ converted from
the deposited structure factors. Options: `timeout` (seconds, default
1800), `extra_args`.

## `haruspex`: secondary structure in cryo-EM maps

[Haruspex](https://github.com/thorn-lab/haruspex), a neural network, splits
a cryo-EM map into helix, sheet and RNA/DNA maps, stored in
`validation/haruspex/`, with an image of them (`haruspex_render.jpg`; needs
the `render` extra). Runs in Docker. Options: `timeout` (seconds, default
3600), `extra_args`, `render` (default `True`).

## `em_map_fit`: model-map fit of cryo-EM structures

Scores the model against its map as CCP-EM's "Atomic model validation" job
does: the model-map FSC and FSCavg (servalcat), the global fit (CCC, mutual
information, overlap; TEMPy) and the per-residue SMOC with its outliers
(TEMPy). The contour level is the one the authors recommend in the EMDB
header. Options: `resolution` (Å, used when neither the model nor the EMDB
header gives one), `timeout` (seconds per program, default 3600). See
[Cryo-EM model-map fit](cryo_em.md) for how it compares with
CCP-EM.

## `xtriage`: X-ray data analysis

cctbx's xtriage analyses the deposited data for Wilson plot adherence,
diffraction strength, completeness and twinning. The observed array is
chosen explicitly (merged intensities, else amplitudes) and named on the
first line of the log.

## `cablam`: backbone conformation

CaBLAM checks the protein backbone (Cα geometry and peptide orientation)
against high-quality structures; the report is the `phenix.cablam` text.

## `clashscore`: all-atom contacts

Rebuilds the hydrogens (Reduce2, histidine protonation optimised, no
Asn/Gln/His flips) and counts serious overlaps per 1000 atoms (Probe2), as
the task force's Phenix release did. Options: `keep_hydrogens`, `do_flips`,
`nuclear`, `fast` (all default `False`).

## `reduce`: hydrogenated model

Writes the model with hydrogens added (`{id}.H.pdb`), as `reduce -NOFLIP`
did.

## `molprobity`: MolProbity summary

The MolProbity score, clashscore, Ramachandran favoured and outlier
percentages, rotamer outliers and Cβ deviations. With an MTZ, R-work and
R-free are recalculated against the data.

## `charts`: MolProbity charts

A Ramachandran page with six panels, the Top8000 contours, labelled
outliers and an outlier list (`{id}_rama.pdf`), and a per-residue strip
chart of Ramachandran, rotamer, Cβ, clash and CaBLAM results with the mean
B-factor (`{id}_multichart.pdf`). Reuses MolProbity's result when both run.

## `checkmymetal`: metal sites

[CheckMyMetal](https://cmm.minorlab.org) checks each metal and ion site
(ligands, geometry, valence, vacancy, better-fitting metals) with its web
server: results the server already holds are downloaded, otherwise a job is
run first. The per-site table (JSON) and plots are kept. Options: `submit`
(default `True`), `timeout` (seconds, default 600).

See [X-ray and geometry validation](xray_geometry.md) for how
the cctbx steps compare with the task force's Phenix results.

## `sequence`: sequence alignment

Per polymer entity of the mmCIF model, two comparisons, written to
`validation/sequence_alignment.txt` and shown in the README:

- **Reference vs deposited.** The entity's sequence is aligned (Biopython,
  BLOSUM62, global with free end gaps, so a construct aligns with the part
  of the protein it covers) with the reference sequence of its name. The
  report gives the identity and the residues that differ, in the
  reference's numbering, for example `N501Y`.
- **Deposited vs modelled.** Per chain, the residues of the deposited
  sequence that have no coordinates, as ranges.

The reference sequences come from the attribute named by the option
`reference` (default `"protein"`): `FastaMatch` gives the FASTA sequences
that matched the entity in its search, `UniProtMatch` the UniProt sequence,
cut to the mature product for polyproteins (nsp5 is compared with nsp5, in
UniProt numbering). Both kept what they need while naming the entities, so
nothing is searched again. Entities of other attributes, RNA and DNA get only
the second comparison. Chains are read from the model, so they are right
however the chains are named.

It also records the asparagines with an N-linked glycan in the model, in
the reference's numbering, for the
[protein folders' pages](../results/protein_folders.md).

Metrics: `identity` (the lowest identity of an entity to its reference, in
%), `mutations` (residues that differ from the references, all entities)
and `unmodelled` (% of the deposited polymer residues without coordinates).

## `rmsd`: structure comparison

Compares each entry with the other entries in the folder its folder is in:
with the layout `pdb/{protein}/{query}/{entry}`, the structures of the same
protein from the same query. For each pair of entries, every pair of chains
of entities with the same `protein` is superposed on its Cα (or P) atoms
with gemmi, and the lowest RMSD is kept, with the two chains and the number
of atoms superposed. Superpositions covering less than half of the shorter
chain do not count.

- Each pair is computed once per pair of revisions and kept in the
  database (table `rmsd_pair`); new entries are compared with the earlier
  ones, so weekly runs stay quick.
- Each entry's comparisons are in `validation/rmsd.csv`, closest first. Its
  metrics are `rmsd_min` (the closest structure), `rmsd_median` and
  `compared` (how many entries); they change as entries are added to the
  folder, and are updated after each run (the README and
  `validation_summary.json` keep the values from when the entry was
  validated).
- After each run, `heatmap.png` is redrawn in every folder compared in:
  the lowest RMSD of each pair of entries.

Options: `depth` (0: the folder the entry's folder is in, the default; 1:
one folder above, e.g. a protein across queries), `match` (the entity
attribute chains must share, default `"protein"`; `""` compares all chains
of the entities a query matched), `min_coverage` (default 0.5) and
`heatmap` (default `True`).

The other entries' models must be on disk, so with
`update(keep_files=False)` there is nothing to compare with.
`db.rmsd(folder)` and `db.rmsd_heatmap(folder)` read the stored comparisons
(see [Results](../results/index.md)).
