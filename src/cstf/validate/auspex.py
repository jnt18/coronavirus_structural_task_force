"""AUSPEX integration for the validation pipeline.

Runs the AUSPEX command-line tool on an existing MTZ file and retains only
its amplitudes plot as validation/auspex/amplitudes.jpg.

The input MTZ is never copied into the AUSPEX output directory.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

<<<<<<< Updated upstream
logger = logging.getLogger(__name__)
=======
from cstf.validate.base import Entry, Metric, ValidationStep
from cstf.validate.docker_service import image_missing, run_tool

logger = logging.getLogger("xtal_validation.orchestrator.auspex")
AUSPEX_IMAGE = os.environ.get("AUSPEX_IMAGE", "auspex:amd64")
AUSPEX_PLATFORM = os.environ.get("AUSPEX_PLATFORM", "linux/amd64")
# AUSPEX --single-figure output -> kept as; "backgrounds" only exists for unmerged data.
FIGURES = {"amplitudes.png": "amplitudes.jpg", "intensities.png": "intensities.jpg",
           "backgrounds.png": "backgrounds.jpg"}
ICE_RING_FLAG = "mtz_with_ice_rings.txt"
AUSPEX_ARGS = ["--single-figure", "--no-individual", "--no-filename-in-title"]
>>>>>>> Stashed changes


def _find_amplitudes_png(output_dir: Path) -> Path:
    """Locate AUSPEX's amplitudes PNG output."""
    candidates = [
        output_dir / "amplitudes.png",
        output_dir / "AUSPEX" / "amplitudes.png",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate

    matches = sorted(output_dir.rglob("*amplitudes*.png"))
    if matches:
        return matches[0]

    raise FileNotFoundError(
        "AUSPEX completed but no amplitudes PNG was found in {}".format(output_dir)
    )


def run_auspex(
    mtz_path: str,
    output_dir: str,
    output_jpg: str | None = None,
) -> Path:
    """Run AUSPEX and convert its amplitudes plot to JPEG.

    Args:
<<<<<<< Updated upstream
        mtz_path: Existing MTZ file used as AUSPEX input.
        output_dir: Directory in which AUSPEX writes its temporary outputs.
        output_jpg: Final JPEG path. Defaults to ``output_dir/amplitudes.jpg``.
=======
        skip_existing: Skip entries whose plots already exist.
        service: Shared ``ContainerService`` for the AUSPEX image, or ``None``
            to start a container per entry.
        **options: ``timeout`` (seconds, default 1800) and ``extra_args``
            (additional AUSPEX arguments).
    """

    name = "auspex"
    metrics = {
        "ice_ring_score_max": Metric("Highest ice-ring score", better="lower",
                                     extract=lambda r: max((s["score"] for s in r.get("ice_ring_scores") or []),
                                                           default=None)),
        "nemo_count": Metric("Beamstop-shadow outliers (NEMOs)", better="lower"),
    }

    @classmethod
    def missing_requirements(cls) -> str | None:
        return image_missing(AUSPEX_IMAGE, "scripts/setup_validation_containers.sh --auspex")

    def __init__(self, *, skip_existing=True, service=None, **options):
        super().__init__(skip_existing=skip_existing, **options)
        self.service = service

    def check_input(self, entry: Entry):
        if entry.is_em:
            return "not_applicable: AUSPEX needs X-ray reflection data"
        return None if entry.files.get("mtz") else "no_input: no .mtz file found"

    def output_dir(self, entry: Entry) -> Path:
        return entry.auspex_dir

    def is_complete(self, entry: Entry) -> bool:
        return any((entry.auspex_dir / name).is_file() for name in FIGURES.values())

    def execute(self, entry: Entry) -> dict:
        mtz, out_dir = Path(entry.files["mtz"]).resolve(), entry.auspex_dir.resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        flag = out_dir / ICE_RING_FLAG
        flag.unlink(missing_ok=True)  # AUSPEX appends to it
        args = ["--directory", str(out_dir), *AUSPEX_ARGS, *(self.options.get("extra_args") or []), str(mtz)]
        process, written = run_tool(self.service, AUSPEX_IMAGE, AUSPEX_PLATFORM, args, out_dir, inputs=[mtz],
                                    timeout=self.options.get("timeout", 1800), ignore=set(FIGURES.values()))
        flag.unlink(missing_ok=True)
        plots = []
        for png in (p for p in written if p.name in FIGURES):
            plots.append(_to_jpeg(png, out_dir / FIGURES[png.name]))
        if not plots:
            raise RuntimeError(f"AUSPEX wrote no plots; stdout: {(process.stdout or '').strip()[-500:]}")
        return {"plots": sorted(plots), **parse_report(process.stdout or "")}

    def format_result(self, result: dict) -> str:
        return f"done ({len(result['plots'])} plots)"

    def summarize(self, entry: Entry, result: dict) -> dict:
        return {
            "directory": entry.rel(entry.auspex_dir),
            "plots": [entry.rel(p) for p in result["plots"]],
            "ice_ring_scores": result["ice_ring_scores"],
            "ice_ring_score_type": result["ice_ring_score_type"],
            "nemo_count": result["nemo_count"],
        }


def parse_report(stdout: str) -> dict:
    """Read the ice-ring score and NEMO tables from AUSPEX's printed report.

    Args:
        stdout: AUSPEX's standard output.
>>>>>>> Stashed changes

    Returns:
        Path to the generated amplitudes JPEG.

    Raises:
        FileNotFoundError: if the MTZ or AUSPEX executable is missing, or
            if AUSPEX does not produce an amplitudes plot.
        RuntimeError: if AUSPEX exits unsuccessfully.
        ImportError: if Pillow is unavailable.
    """
    mtz = Path(mtz_path)
    out_dir = Path(output_dir)
    jpg = Path(output_jpg) if output_jpg else out_dir / "amplitudes.jpg"

    if not mtz.is_file():
        raise FileNotFoundError("MTZ input does not exist: {}".format(mtz))

    out_dir.mkdir(parents=True, exist_ok=True)

    executable = shutil.which("auspex")
    if executable is None:
        raise FileNotFoundError(
            "Could not find the 'auspex' executable. Install AUSPEX from "
            "https://github.com/YunyunGao/AUSPEX/tree/main."
        )

    # AUSPEX is invoked with the existing MTZ as input and writes its normal
    # diagnostic files into a temporary subdirectory. The MTZ itself remains
    # outside validation/auspex.
    work_dir = out_dir / "_auspex_tmp"
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)

    try:
        command = [executable, str(mtz), "-o", str(work_dir)]
        result = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(
                "AUSPEX failed with exit code {}:\n{}".format(
                    result.returncode,
                    result.stderr.strip() or result.stdout.strip(),
                )
            )

        amplitudes_png = _find_amplitudes_png(work_dir)

        try:
            from PIL import Image
        except ImportError as exc:
            raise ImportError(
                "Pillow is required to convert AUSPEX's amplitudes.png to JPEG."
            ) from exc

        jpg.parent.mkdir(parents=True, exist_ok=True)
        with Image.open(amplitudes_png) as image:
            # JPEG does not support RGBA/P/LA images reliably, so normalize
            # to RGB before saving.
            image.convert("RGB").save(jpg, "JPEG", quality=95)

        return jpg
    finally:
        # Keep validation/auspex clean: only amplitudes.jpg is retained.
        shutil.rmtree(work_dir, ignore_errors=True)
