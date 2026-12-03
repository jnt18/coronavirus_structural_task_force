# `clashscore`: all-atom contacts

**Applies to:** all entries · **Needs:** the `validate` extra, `chem_data`
· **Output:** `validation/molprobity/clashscore.txt`

## What it checks

Two atoms cannot overlap. With hydrogens added, MolProbity's all-atom
contact analysis counts serious steric overlaps (≥ 0.4 Å) per 1000 atoms:
the clashscore [1, 2, 3]. It catches errors
that restraints do not prevent, and is part of the MolProbity score.

## What `tfvp` does

Follows the task force's `phenix.clashscore` protocol [4]: existing
hydrogens are discarded and rebuilt with Reduce2, each histidine's
protonation state is chosen, Asn/Gln/His side chains are not flipped, and
Probe2 counts the overlaps. Reduce2 and Probe2 are cctbx's rewrites of the
legacy `reduce` [5] and `probe` [1] programs. Clashscores agree with
the task force's within 0.1–0.8 (exact for 5rvt); see
[Comparison with Phenix](xray_geometry.md) for why they are not identical.

| Metric | Meaning | Better |
|---|---|---|
| `clashscore` | Serious overlaps per 1000 atoms | lower |

Options: `keep_hydrogens` (keep deposited hydrogens), `do_flips` (allow
Asn/Gln/His flips), `nuclear` (nuclear instead of electron-cloud hydrogen
positions), `fast`; all default `False`.

## Software and licence

Reduce2 and Probe2 are part of cctbx (BSD-style licence) [6]; the
legacy programs are under the Apache 2.0 licence
(<https://github.com/rlabduke/reduce>, <https://github.com/rlabduke/probe>).
Atom radii and the hydrogen dictionary come from `chem_data`.

## References

1. Word, J. M. et al. (1999). Visualizing and quantifying molecular goodness-of-fit: small-probe contact dots with explicit hydrogen atoms. *J. Mol. Biol.* 285, 1711–1733. <https://doi.org/10.1006/jmbi.1998.2400>
2. Chen, V. B. et al. (2010). MolProbity: all-atom structure validation for macromolecular crystallography. *Acta Cryst.* D66, 12–21. <https://doi.org/10.1107/S0907444909042073>
3. Williams, C. J. et al. (2018). MolProbity: more and better reference data for improved all-atom structure validation. *Protein Sci.* 27, 293–315. <https://doi.org/10.1002/pro.3330>
4. Kirn, C. (2026). *Validation pipeline.* Unpublished summary of the Coronavirus Structural Task Force's validation scripts, 12 November 2026.
5. Word, J. M., Lovell, S. C., Richardson, J. S. & Richardson, D. C. (1999). Asparagine and glutamine: using hydrogen atom contacts in the choice of side-chain amide orientation. *J. Mol. Biol.* 285, 1735–1747. <https://doi.org/10.1006/jmbi.1998.2401>
6. Grosse-Kunstleve, R. W., Sauter, N. K., Moriarty, N. W. & Adams, P. D. (2002). The Computational Crystallography Toolbox: crystallographic algorithms in a reusable software framework. *J. Appl. Cryst.* 35, 126–136. <https://doi.org/10.1107/S0021889801017824>
