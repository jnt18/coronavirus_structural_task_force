"""The validation stage: which steps an entry needs, running them, and ``reindex``."""

from __future__ import annotations

import json
import logging
from collections.abc import Mapping, Sequence
from contextlib import ExitStack

from tqdm.auto import tqdm

from tfvp.fetch import FILE_TYPES


class ValidationMixin:
    """The validation stage of ``update``, and ``reindex``."""

    @staticmethod
    def _resolve_steps(steps: Sequence) -> dict[str, type]:
        """Step classes by name: built-in names first (in pipeline order), then custom classes."""
        from tfvp.validate.base import ValidationStep
        from tfvp.validate.steps import STEPS as BUILT_IN

        resolved: dict[str, type] = {}
        for step in steps:
            if isinstance(step, str):
                if step not in BUILT_IN:
                    raise ValueError(f"Unknown validation step {step!r}; choose from {list(BUILT_IN)} "
                                     f"or pass a ValidationStep subclass")
                cls = BUILT_IN[step]
            elif isinstance(step, type) and issubclass(step, ValidationStep) and step.name:
                cls = step
            else:
                raise TypeError(f"A step must be a built-in step name or a ValidationStep subclass with a "
                                f"name, got {step!r}")
            if resolved.get(cls.name, cls) is not cls:
                raise ValueError(f"Two different steps are named {cls.name!r}")
            resolved[cls.name] = cls
        return {**{n: resolved[n] for n in BUILT_IN if n in resolved},
                **{n: c for n, c in resolved.items() if n not in BUILT_IN}}

    @staticmethod
    def _runnable(classes: dict[str, type]) -> dict[str, type]:
        """The steps whose tools are installed; the others are reported once and left out."""
        runnable = {}
        for name, cls in classes.items():
            reason = cls.missing_requirements()
            if reason:
                print(f"Skipping {name}: {reason}")
            else:
                runnable[name] = cls
        return runnable

    def _needed_steps(self, entry: dict, classes: dict[str, type], force: bool,
                      retry_failed: bool) -> dict[str, bool]:
        """Steps an entry needs, mapped to whether earlier output must be redone.

        A step is needed if it has no result, the entry was revised, the step's
        version went up, it lacked input or did not apply and a file was
        downloaded since, or ``force``/``retry_failed`` asks for it.
        """
        records = self.store.validations(entry["id"])
        downloaded = max((r["updated"] for r in self.store.files(entry["id"]).values() if r["status"] == "ok"),
                         default="")
        needed = {}
        for name, cls in classes.items():
            record = records.get(name)
            if record is None:
                needed[name] = force
                continue
            stale = (record["entry_version"] != entry["version"]
                     or record["step_version"] < cls.version
                     or (record["status"].startswith(("no_input", "not_applicable")) and downloaded > record["finished"]))
            failed = record["status"].startswith("error")
            if force or stale or (retry_failed and failed):
                needed[name] = True
        return needed

    def _validator(self, classes: dict[str, type], stack: ExitStack, step_options: Mapping, readme: bool) -> dict:
        """Step objects for a run, sharing one container per Docker-based tool."""
        from tfvp.database.readme import Readme
        from tfvp.validate.docker_service import ContainerService
        from tfvp.validate.steps import CONTAINERS, STEPS

        steps = {}
        for name, cls in classes.items():
            options = {"skip_existing": True, **dict(step_options).get(name, {})}
            if name in CONTAINERS and cls is STEPS.get(name):
                image, platform, run_args = CONTAINERS[name]
                options["service"] = stack.enter_context(ContainerService(image, platform, self.data_root,
                                                                          run_args=run_args))
            steps[name] = cls(**options)
        if readme:
            steps["readme"] = Readme(step_classes={**STEPS, **classes})
        return steps

    def _validate_entry(self, steps: dict, entry: dict, needed: dict[str, bool]) -> list[tuple]:
        """Run the needed steps on one entry; returns (step, status, result) for the database."""
        from tfvp.validate.base import Entry, succeeded
        from tfvp.validate.base import find_structure_files

        from tfvp.database.context import StepContext

        directory = self.data_root / entry["path"]
        target = Entry(pdb_id=entry["id"], path=directory, exp_method=entry["method"],
                       files=find_structure_files(directory), context=StepContext(self))
        outcomes = []
        # Results of an earlier revision must not survive a failure of the rerun
        # (Entry.record never replaces a success with a failure).
        records = self.store.validations(entry["id"])
        target.forget([name for name in needed
                       if name in records and records[name]["entry_version"] != entry["version"]])
        for name, redo in needed.items():
            step = steps[name]
            if target.model_path is None:
                outcomes.append((name, "no_input: no .pdb or .cif file found", None))
                continue
            step.skip_existing = not redo
            status = step.run(target)
            record = target.load_summary().get(name, {})
            if status == "skipped":  # output and summary exist from an earlier run
                status = record.get("status", "done")
            outcomes.append((name, status, record.get("data") if succeeded(status) else None))
        if outcomes and target.model_path is not None and "readme" in steps:
            try:
                steps["readme"].write(self, entry)
            except Exception:  # noqa: BLE001 - the results must still be recorded
                logging.getLogger(__name__).exception("Writing the README of %s failed", entry["id"])
        return outcomes

    def _finish_steps(self, steps: dict, classes: dict[str, type]) -> None:
        """Call each step's ``finish`` once, after the last entry of a run."""
        import logging

        from tfvp.database.context import StepContext

        context = StepContext(self)
        for name in classes:
            try:
                steps[name].finish(context)
            except Exception:  # noqa: BLE001 - the entries' results are stored already
                logging.getLogger(__name__).exception("Finishing %s failed", name)

    def _record_validation(self, entry: dict, outcomes: list[tuple], classes: dict[str, type]) -> None:
        for name, status, result in outcomes:
            cls = classes[name]
            self.store.set_validation(entry["id"], name, step_version=cls.version,
                                      entry_version=entry["version"], status=status, result=result)
            self.store.set_metrics(entry["id"], name, {metric: spec.value(metric, result)
                                                       for metric, spec in cls.metrics.items()})

    def reindex(self) -> dict:
        """Rebuild the database's file and validation records from the entry folders.

        Use it after copying entry folders into a new database, or after the
        database was lost or out of step. Complete files of the current
        revision are recorded as downloaded; results in each entry's
        ``validation/validation_summary.json`` are recorded for steps the
        database has no result for. Results older than the entry's current
        revision are recorded as stale, so the next run redoes them.

        Returns:
            Counts: ``{"files", "results"}`` recorded.
        """
        from tfvp.validate.base import SUMMARY_NAME, succeeded
        from tfvp.validate.steps import STEPS

        counts = {"files": 0, "results": 0}
        for entry in tqdm(self._entries(), desc="Reindexing", unit="entry"):
            counts["files"] += self._adopt_files(entry, FILE_TYPES)
            summary_path = self.data_root / (entry["path"] or "") / "validation" / SUMMARY_NAME
            if not entry["path"] or not summary_path.is_file():
                continue
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            known = self.store.validations(entry["id"])
            revised = entry["revision_date"] or entry["release_date"] or ""
            for name, record in summary.items():
                if name in known or not isinstance(record, dict) or "status" not in record:
                    continue
                cls = STEPS.get(name)
                current = (record.get("updated") or "")[:10] >= revised
                result = record.get("data") if succeeded(record["status"]) else None
                # The version that made the result (older summaries lack it: 1, so they are redone).
                self.store.set_validation(entry["id"], name, step_version=record.get("version") or 1,
                                          entry_version=entry["version"] if current else None,
                                          status=record["status"], result=result)
                if cls is not None:
                    self.store.set_metrics(entry["id"], name, {metric: spec.value(metric, result)
                                                               for metric, spec in cls.metrics.items()})
                counts["results"] += 1
        return counts

