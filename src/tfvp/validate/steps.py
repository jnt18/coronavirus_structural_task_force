"""The built-in validation steps, in the order they run, and the Docker images some of them run in.

Each step is a ``ValidationStep`` (see ``tfvp.validate.base``) and writes to
the entry folder:

    step          output in the entry folder                            applies to
    pdb_redo      validation/pdb-redo/                                  X-ray
    auspex        validation/auspex/amplitudes.jpg, intensities.jpg     X-ray
    haruspex      validation/haruspex/                                  EM
    em_map_fit    validation/em_validation/model_map_validation.json    EM
    xtriage       validation/Xtriage_output.log                         X-ray
    cablam        validation/molprobity/cablam.out                      all
    clashscore    validation/molprobity/clashscore.txt                  all
    reduce        validation/molprobity/{id}.H.pdb                      all
    molprobity    validation/molprobity/molprobity.out                  all
    charts        validation/molprobity/{id}_rama.pdf, _multichart.pdf  all
    checkmymetal  validation/checkmymetal/                              metals
    sequence      validation/sequence_alignment.txt                     all (mmCIF)
    rmsd          validation/rmsd.csv; heatmap.png in the compared folder  all (mmCIF)

Every step also records its findings in ``validation/validation_summary.json``,
from which the entry's ``README.md`` is written. ``tfvp.Database.update`` runs
them and starts one container per Docker-based tool for the whole run.
"""

from tfvp.validate import auspex, haruspex
from tfvp.validate.auspex import AuspexStep
from tfvp.validate.checkmymetal import CheckMyMetalStep
from tfvp.validate.em_map_fit import EMMapFitStep
from tfvp.validate.haruspex import HaruspexStep
from tfvp.validate.pdb_redo import PDBRedoStep
from tfvp.validate.phenix_replication.cablam import CablamStep
from tfvp.validate.phenix_replication.charts import ChartsStep
from tfvp.validate.phenix_replication.clashscore import ClashscoreStep
from tfvp.validate.phenix_replication.molprobity import MolprobityStep
from tfvp.validate.phenix_replication.reduce import ReduceStep
from tfvp.validate.phenix_replication.xtriage import XtriageStep
from tfvp.validate.rmsd import RmsdStep
from tfvp.validate.sequence import SequenceStep

#: ``{name: ValidationStep class}`` in run order (charts reuse MolProbity's result).
STEPS = {
    "pdb_redo": PDBRedoStep,
    "auspex": AuspexStep,
    "haruspex": HaruspexStep,
    "em_map_fit": EMMapFitStep,
    "xtriage": XtriageStep,
    "cablam": CablamStep,
    "clashscore": ClashscoreStep,
    "reduce": ReduceStep,
    "molprobity": MolprobityStep,
    "charts": ChartsStep,
    "checkmymetal": CheckMyMetalStep,
    "sequence": SequenceStep,
    "rmsd": RmsdStep,
}
#: Steps that run in Docker: ``{name: (image, platform, extra docker run arguments)}``.
CONTAINERS = {
    "auspex": (auspex.AUSPEX_IMAGE, auspex.AUSPEX_PLATFORM, []),
    "haruspex": (haruspex.HARUSPEX_IMAGE, haruspex.HARUSPEX_PLATFORM, haruspex.HARUSPEX_RUN_ARGS),
}
