# Task Force Validation Pipeliner

Validate every PDB entry that matches your RCSB searches, and keep the results up to date.

`tfvp` rests entirely on the work of the
[Coronavirus Structural Task Force](https://github.com/thorn-lab/coronavirus_structural_task_force):
its curated structures, its validation pipeline and its website. `tfvp`
turns that pipeline into a Python package.

## What is this?

`tfvp` searches the PDB with your RCSB queries, names and sorts what it
finds, downloads the files and validates every structure, as the
Coronavirus Structural Task Force did for SARS-CoV and SARS-CoV-2
([Croll et al. 2021](https://doi.org/10.1038/s41594-021-00593-7)). It works
for any organism, any folder layout and any set of validation steps:

* **Search:** rcsb-api queries, or the JSON from rcsb.org's Advanced Search,
  run in batches for any date range; later runs continue where the last
  one ended.
* **Names and folders:** each polymer entity is named after its UniProt
  protein or your own reference sequences, and stored with any other RCSB
  field you choose. A folder template such as `pdb/{protein}/{query}/{entry}`
  places every entry.
* **Validation:** the task force's checks with open-source tools: xtriage,
  MolProbity, clashscore, CaBLAM and Ramachandran charts (cctbx), PDB-REDO,
  AUSPEX and Haruspex (Docker), model-map fit for cryo-EM (servalcat,
  BioTEMPy) and CheckMyMetal. Your own steps plug in as Python classes.
* **Results:** everything is recorded in one SQLite file, read as polars
  DataFrames or with SQL, with a `README.md` per entry and the
  insidecorona.net table.

Runs can be interrupted and resumed; only new or revised entries, missing
files and missing results are processed.

## Why?

During the COVID-19 pandemic, the Coronavirus Structural Task Force
collected, validated and improved every SARS-CoV and SARS-CoV-2 structure in
the PDB, week after week, with a pipeline of scripts written for those two
viruses. `tfvp` makes that pipeline reusable, so that the next virus, or
any other set of structures, can be followed the same way from the first
week on.

## Installation

`tfvp` needs Python 3.10 or newer:

```bash
pip install "tfvp[validate] @ git+https://github.com/jnt18/task-force-validation-pipeliner"
```

Without `[validate]` you get searching, downloading and the database, and
only the validation steps that need no local tools. Some steps also need
reference data or Docker images; `tfvp` sets them up after asking, and
removes them again:

```python
import tfvp

tfvp.install_chem_data()                            # cctbx reference data: 1.1 GB
tfvp.build_containers(auspex=True, haruspex="cpu")  # AUSPEX and Haruspex: ~4.5 GB
tfvp.remove_chem_data(); tfvp.remove_containers()   # to undo both
```

## Usage

```python
import tfvp
from rcsbapi.search import search_attributes as attrs

h3n2 = attrs.rcsb_entity_source_organism.taxonomy_lineage.name == "H3N2"
db = tfvp.Database("influenza.sqlite", queries={"H3N2": h3n2},
                   layout="pdb/{protein}/{query}/{entry}")
db.update(start="2026-10-28", end="2026-11-25")   # search
db.entries()                                      # what was found, as a polars DataFrame

db = tfvp.Database.open("influenza.sqlite", data_root="data")
db.update(search=False, download=True, validate=True, steps=["xtriage", "molprobity"])
db.metrics()                                      # one row per entry, one column per number
```

The task force's own definitions are presets:
`tfvp.Database("covid.sqlite", **tfvp.presets.covid())`.

## Documentation

The documentation is at
<https://coronavirus-structural-task-force.readthedocs.io/en/latest/>: a user
guide (installation, a quickstart, one page per `Database` argument, the
search-download-validate workflow, the validation steps and the results)
and a reference (the API, and how `tfvp` works under the hood). To build it
locally from [`docs/`](docs/source):

```bash
uv run --group docs sphinx-build -b html docs/source docs/build
```

## Development

```bash
git clone https://github.com/jnt18/task-force-validation-pipeliner
cd task-force-validation-pipeliner
uv sync          # tfvp with all extras, pytest and Jupyter
uv run pytest
```

## License

MIT; see [LICENSE](LICENSE).

## Contributors

This is a collaborative effort. These are the current contributors (in order of joining):<br><br>
Universitaet Hamburg, Germany -<br>
[Andrea Thorn - Group leader](https://thorn-lab.com/team-member/andrea-thorn/)<br>
Yunyun Gao - Primary researcher in the AUSPEX project <br>
Kristopher Nolte - Biochemistry B.Sc. student<br>
Ferdinand Kirsten - Biochemistry B.Sc. student<br>
Sabrina Stäb - Biochemistry M.Sc. student<br>
<br>
European Synchrotron Facility, Grenoble, France -<br>
Gianluca Santoni - Serial crystallography data scientist<br>
<br>
CIMR, University of Cambridge, UK -<br>
[Tristan Croll - Research associate](https://isolde.cimr.cam.ac.uk/what-isolde/)<br><br>
Duke University -<br>
[The Richardson Laboratory](http://kinemage.biochem.duke.edu/)<br><br>
Diamond Light Source, UK -<br>
Sam Horrell - Postdoctoral Researcher<br>
CCP_EM, STFC, UK -<br>
Agnel Praveen Joseph - Researcher<br>

We would also like to thank: Manfred Weiss *(HBZ BESSY, Berlin, Germany)* , James Holton *(ALS/Lawrence Berkeley National Laboratory, Berkeley, USA)*, Gerard Bricogne *(Global Phasing, Cambridge, UK)*, Clemens Vonrhein *(Global Phasing, Freiburg, Germany)*, Robbie P. Joosten *(The Netherlands Cancer Institute, Amsterdam, Netherlands)*, Sameer Velankar *(European Potein Data Bank, Cambridge, UK)*.

## References
**PDB-REDO**: Joosten, R.P., Long, F., Murshudov, G.N., Perrakis, A. (2014) The PDB_REDO server for macromolecular structure model optimization. *IUCrJ* 1, 213-220. <br>
**ISOLDE**: Croll, T.I. (2018) ISOLDE: a physically realistic environment for model building into low-resolution electron-density maps. *Acta Cryst. D*74, 519-530. <br>
**ChimeraX**:  Goddard, T.D., Huang, C.C., Meng, E.C., Pettersen, E.F., Couch, G.S., Morris, J.H., Ferrin, T.E. (2018) UCSF ChimeraX: Meeting modern challenges in visualization and analysis. *Protein Sci.* 27, 14-25.
**Coot**: Emsley, P., Lohkamp, B., Scott, W.G., Cowtan, K. (2010) Features and Development of Coot. *Acta Cryst. D*66, 486-501.<br>
**phenix.xtriage**: Zwart, P.H., Grosse-Kunstleve, R.W., Adams, P.D. (2005) XTRIAGE: Xtriage   and   Fest:   automatic   assessment   of   X-ray   data   and substructure structure factor estimation. *CCP4 newsletter* 43 <br>
WHATCHECK: Hooft, R.W.W., Vriend, G., Sander, C., Abola, E.E. WHATCHECK: Errors in protein structures. (1996) Nature 381, 272-272.<br>
**phenix.refine**: Afonine, P.V., Grosse-Kunstleve, R.W., Echols, N., Headd, J.J., Moriarty, N.W., Mustyakimov, M., Terwilliger, T.C., Urzhumtsev, A., Zwart, P.H., Adams, P.D. (2012) Towards automated crystallographic structure refinement with phenix.refine. *Acta Cryst. D*68, 352-367.<br>
**AUSPEX**: Thorn, A., Parkhurst, J.M., Emsley, P., Nicholls, R., Evans, G., Vollmar, M., Murshudov, G.N. (2017) AUSPEX: a graphical tool for X-ray diffraction data analysis, *Acta Cryst D*73, 729-737. <br> 
**HARUSPEX**: Mostosi, P., Schindelin, H., Kollmannsberger, P., Thorn, A. (2020) Haruspex: A Neural Network for the Automatic Identification of Oligonucleotides and Protein Secondary Structure in Cryo‐EM Maps. *Angew. Chem. (Int. Ed.)* https://doi.org/10.1002/ange.202000421<br>
**CCP-EM**: Burnley. T., Palmer, C.M., Winn, M.D. (2017) Recent developments in the CCP-EM software suite. *Acta Cryst. D*73, 469 - 477. <br>
**REFMAC**: Murshudov, G.N., Vagin, A.A., Dodson, E.J. (1997) Refinement of Macromolecular Structures by the Maximum-Likelihood method. *Acta Cryst. D*53, 240-255. <br> 
**COOT**: Emsley, P., Lohkamp, B., Scott, W.G., Cowtan, K. (2010) Features and Development of Coot. *Acta Cryst D*66, 486-501 <br>
**LOCSCALE**: Jakobi, A. J., Wilmann, M., Sachse, C. (2017) Model-based local density sharpening of cryo-EM maps. *Elife* 6:e27131 doi: 10.7554/eLife.27131
<br>
## Contact information

If you would like to contact us, please write to:
<br>
Dr. Andrea Thorn<br>
andrea.thorn@uni-hamburg.de<br>
HARBOR (Institute for Nanostructure and Solid State Physics), Universität Hamburg<br>
Luruper Chaussee 149 / Bldg. 610 | 22761 Hamburg | Germany<br>
Tel. +49 (0)40 42838 3651<br>
www.thorn-lab.de | www.insidecorona.de<br>
<br>
The contents of this repository website are for research and educational purposes only. As a general rule, we do not render any medical advice.
