"""Open-source replacements for the Phenix validations of the original pipeline.

The original ``run_xtriage.sh``, ``run_molprobity.sh`` and ``run_cablam.sh``
called ``phenix.xtriage``, ``phenix.molprobity``, ``phenix.clashscore``,
``phenix.reduce``, ``phenix.cablam``, ``rama_chart_pdf`` and ``multichart``.
These modules do the same with the open-source cctbx (``mmtbx``) installed
with this package, using Reduce2/Probe2 where Phenix used the legacy
``reduce``/``probe`` programs. How the numbers compare is documented in
``docs/source/tfvp/validate/phenix_replication.md``.
"""
