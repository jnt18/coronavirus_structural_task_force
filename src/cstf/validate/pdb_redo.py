"""PDB-REDO re-refinement results (``validation/pdb-redo``).

Replaces the original ``get_pdb_redo.sh`` plus ``pdbredo_cleanup.py``: the
entry's archive is downloaded from the PDB-REDO databank and unpacked flat
into ``validation/pdb-redo``, leaving out the files the original cleanup
deleted (Coot scripts, DSSP, compressed copies, HTML, ``wc/`` and other
duplicates).

The databank keeps only the latest PDB-REDO run of each entry, so the files
differ from the original ones wherever an entry was reprocessed: for 5rvt the
original came from PDB-REDO 7.33 and today's from 8.1 (final R-free 0.1894
then, 0.1905 now), and newer archives contain files such as ``*_0cyc.*`` and
``*_besttls.*``. PDB-REDO covers X-ray structures only.
"""

from __future__ import annotations

import fnmatch
import logging
import shutil
import urllib.request
import zipfile
from pathlib import Path

from cstf.validate.base import Entry, ValidationStep

logger = logging.getLogger("xtal_validation.pdb_redo")
PDB_REDO_URL = "https://pdb-redo.eu/db/{entry}/zipped"
# Files removed by the original pdbredo_cleanup.py (top level of the folder).
CLEANUP_PATTERNS = ("wc/*", "*.dssp", "*.gz", "*.bz2", "*_final.py", "*_final.scm", "*_final_tot.pdb",
                    "data.txt", "index.html", "pdbe.json", "versions.txt")


class PDBRedoStep(ValidationStep):
    """Download and unpack an entry's PDB-REDO databank archive.

    Options: ``timeout`` (seconds for the download, default 120).
    """

    name = "pdb_redo"

    def check_input(self, entry: Entry):
        return "not_applicable: PDB-REDO covers X-ray structures only" if entry.is_em else None

    def output_dir(self, entry: Entry) -> Path:
        return entry.validation_dir / "pdb-redo"

    def is_complete(self, entry: Entry) -> bool:
        return (self.output_dir(entry) / "data.json").is_file()

    def execute(self, entry: Entry) -> Path:
        out_dir = self.output_dir(entry)
        archive = out_dir / f"{entry.pdb_id.lower()}.zip"
        url = PDB_REDO_URL.format(entry=entry.pdb_id.lower())
        logger.info("Downloading PDB-REDO for %s from %s", entry.pdb_id, url)
        with urllib.request.urlopen(url, timeout=self.options.get("timeout", 120)) as response, \
                archive.open("wb") as handle:
            shutil.copyfileobj(response, handle)
        try:
            extract_flat(archive, out_dir)
        finally:
            archive.unlink(missing_ok=True)
        return out_dir

    def summarize(self, entry: Entry, result: Path) -> dict:
        return {"directory": entry.rel(result)}


def extract_flat(archive: Path, destination: Path) -> None:
    """Unpack a PDB-REDO archive without its top folder and cleanup files.

    Args:
        archive: The downloaded ``.zip``.
        destination: Folder to unpack into.

    Raises:
        ValueError: If a member would be written outside ``destination``.
    """
    destination = destination.resolve()
    with zipfile.ZipFile(archive) as zipped:
        for member in zipped.infolist():
            name = member.filename.split("/", 1)[1] if "/" in member.filename else member.filename
            if member.is_dir() or not name or any(fnmatch.fnmatch(name, p) for p in CLEANUP_PATTERNS):
                continue
            target = (destination / name).resolve()
            if not target.is_relative_to(destination):
                raise ValueError(f"Unsafe path in PDB-REDO archive: {member.filename}")
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(zipped.read(member))
