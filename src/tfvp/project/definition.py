"""A project's definition: creating, opening and changing it, and reading it back with ``config()``."""

from __future__ import annotations

import json
import re
from collections.abc import Callable, Mapping
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING

from tfvp import settings as settings_io
from tfvp.attributes import Cache, Context, UniProtMatch, column_type, level_of, many_of, rebuild
from tfvp.fetch import Downloader
from tfvp.layout import BUILT_IN_FIELDS, check_template
from tfvp.rcsb import RcsbClient, load_query
from tfvp.store import FIXED_COLUMNS, Store

if TYPE_CHECKING:
    from tfvp.project import Project

NAME = re.compile(r"[A-Za-z0-9._-]+")
# Built-in validation steps, in run order (see tfvp.validate.orchestrator).
ALL_STEPS = ("pdb_redo", "auspex", "haruspex", "em_map_fit", "xtriage", "cablam", "clashscore", "reduce",
             "molprobity", "charts", "checkmymetal")
# The UniProt protein each entity comes from names the folders by default (every entry also has its title).
DEFAULT_ATTRIBUTES: Mapping[str, object] = MappingProxyType({"protein": UniProtMatch()})
RESERVED = sorted({*BUILT_IN_FIELDS, *FIXED_COLUMNS["entity"], *FIXED_COLUMNS["entry"], "queries", "values",
                   "attributes"})
DEFAULT_LAYOUT = "{query}/{protein}/{entry}"
NO_OPTIONS: Mapping[str, dict] = MappingProxyType({})


class SettingsChanged(ValueError):
    """The definition changes something the project was built with."""


class DefinitionMixin:
    """Defining a project and opening it again (see ``Project``)."""

    def __init__(self, database: str | Path | None = None, *, data_root: str | Path, queries: Mapping[str, object],
                 attributes: Mapping[str, object] = DEFAULT_ATTRIBUTES, layout: str = DEFAULT_LAYOUT,
                 accept_changes: bool = False, rcsb: Callable[[], RcsbClient] = RcsbClient,
                 downloader: Callable[..., Downloader] = Downloader):
        self.database = Path(database).resolve() if database else None
        self.data_root = Path(data_root).resolve()
        self.layout_template = layout
        self.attributes = dict(attributes)
        self.queries = {}
        for name, query in queries.items():
            if not NAME.fullmatch(name):
                raise ValueError(f"Query name {name!r} may only contain letters, digits, '-', '_' and '.'")
            self.queries[name] = load_query(query)
        for name, value in self.attributes.items():
            if not name.isidentifier() or name in RESERVED:
                raise ValueError(f"Attribute name {name!r} must be a Python identifier and not one of {RESERVED}")
            if isinstance(value, str):
                raise TypeError(f"Attribute {name!r} is a string; pass RCSB paths as "
                                f"tfvp.attributes.RcsbAttribute({value!r})")
            if not callable(getattr(value, "compute", None)):
                raise TypeError(f"Attribute {name!r} must have a compute(records) method")
            if level_of(value) not in ("entity", "entry"):
                raise ValueError(f"Attribute {name!r} has level {level_of(value)!r}; use 'entity' or 'entry'")
        check_template(layout, self.attributes)
        self.rcsb = rcsb()
        self._downloader = downloader

        if self.database is None:
            self.store = Store(":memory:")
        else:
            if not self.database.exists():
                print(f"Creating new database at {self.database}")
            self.database.parent.mkdir(parents=True, exist_ok=True)
            self.store = Store(self.database)
        try:
            self._apply_definition(accept_changes)
        except Exception:
            self.store.close()
            raise
        self.data_root.mkdir(parents=True, exist_ok=True)

    @classmethod
    def open(cls, database: str | Path, *, data_root: str | Path = "", queries: Mapping[str, object] = NO_OPTIONS,
             attributes: Mapping[str, object] = NO_OPTIONS, layout: str = "", accept_changes: bool = False,
             rcsb: Callable[[], RcsbClient] = RcsbClient,
             downloader: Callable[..., Downloader] = Downloader) -> "Project":
        """Open an existing project from its database, optionally adding to its definition.

        Whatever is passed is added to the stored definition: a query or an
        attribute under a new name is added (attributes after the stored
        ones), one under a stored name replaces it, and ``data_root`` or
        ``layout`` replace the stored ones. So adding a query is
        ``Project.open(db, queries={"new": query})``, without repeating the
        others. Replacing something is a structural change and needs
        ``accept_changes=True`` (see ``tfvp.Project``); removing something
        needs the full definition, ``tfvp.Project(...)``.

        Args:
            database: The database file.
            data_root: A new data root (default: the stored one).
            queries: Queries to add or replace.
            attributes: Attributes to add or replace; also how to pass an
                attribute whose class cannot be imported again (e.g. one
                defined in a notebook).
            layout: A new layout (default: the stored one).
            accept_changes: Apply structural changes.
            rcsb: Factory for the RCSB client; replaceable for testing.
            downloader: Factory for the downloader; replaceable for testing.

        Returns:
            The project.

        Raises:
            FileNotFoundError: If the file does not exist (``tfvp.Project(...)`` creates one).
            ValueError: If the file holds no project, or a stored attribute cannot be recreated.
            SettingsChanged: If what is passed replaces something and
                ``accept_changes`` is not set.
        """
        database = Path(database).resolve()
        if not database.is_file():
            raise FileNotFoundError(f"No database at {database}; create a project with tfvp.Project(...)")
        store = Store(database)
        try:
            saved, stored_queries = store.get_meta("definition"), store.queries()
        finally:
            store.close()
        if saved is None:
            raise ValueError(f"{database} holds no project definition; create one with tfvp.Project(...)")
        stored_attributes = {}
        for name, description in saved["attributes"].items():
            if name in attributes:
                stored_attributes[name] = None  # replaced below; keeps its place
                continue
            try:
                stored_attributes[name] = rebuild(description)
            except ValueError as exc:
                raise ValueError(f"Attribute {name!r}: {exc}. Pass it when opening: "
                                 f"Project.open(database, attributes={{{name!r}: ...}})") from None
        return cls(database, data_root=data_root or database.parent / saved["data_root"],
                   queries={**stored_queries, **queries}, attributes={**stored_attributes, **attributes},
                   layout=layout or saved["layout"], accept_changes=accept_changes, rcsb=rcsb,
                   downloader=downloader)

    def config(self) -> dict:
        """The project's definition, as stored in its database.

        Everything ``tfvp.Project(...)`` was given that defines the project
        (run options such as file types and steps are arguments of each
        ``update``). ``tfvp.Project(**project.config())`` defines the same
        project again, so this is also how to change one thing: edit the
        dict and pass it back.

        Returns:
            ``{"database", "data_root", "queries", "attributes", "layout"}``:
            absolute paths (``database`` is ``None`` in memory), the queries as RCSB Search API nodes (the JSON
            rcsb.org shows), and each attribute in definition order as the
            object it was given as.
        """
        return {"database": self.database and str(self.database), "data_root": str(self.data_root), "queries": dict(self.queries),
                "attributes": dict(self.attributes), "layout": self.layout_template}

    def _shapes(self) -> dict[str, tuple[str, bool]]:
        """``{name: (level, many)}`` of the attributes, as the store needs them."""
        return {name: (level_of(value), many_of(value)) for name, value in self.attributes.items()}

    def __repr__(self) -> str:
        return (f"Project({self.database and str(self.database)!r}, data_root={str(self.data_root)!r}, "
                f"queries={list(self.queries)}, attributes={self.attributes!r}, layout={self.layout_template!r})")

    def _apply_definition(self, accept_changes: bool) -> None:
        """Compare the definition with the database's, then record it."""
        stored_queries = self.store.queries()
        old = self.store.get_meta("definition")
        new = settings_io.stored(self.data_root, self.layout_template, self.attributes,
                                 self.database and self.database.parent)
        changes = settings_io.structural_changes(old, new, stored_queries, self.queries)
        if changes and not accept_changes:
            raise SettingsChanged("The definition changes what this project was built with:\n  - "
                                  + "\n  - ".join(changes)
                                  + "\nUndo the changes, or pass accept_changes=True to apply them.")
        before = (old or {}).get("attributes", {})
        for name, description in new["attributes"].items():
            check = getattr(self.attributes[name], "check", None)
            if before.get(name) != description and callable(check):
                check(self._context())
        # An attribute keeps its values only if it and all stored attributes before it (which it may
        # use) are unchanged and in the same order; the rest are computed again.
        kept_order = [name for name in new["attributes"] if name in before]
        stale: list[str] = []
        for index, name in enumerate(before):
            if stale or new["attributes"].get(name) != before[name] or kept_order[index:index + 1] != [name]:
                stale.append(name)
        for name in set(stored_queries) - set(self.queries):
            self.store.remove_query(name)
        for name, node in self.queries.items():
            if stored_queries.get(name) != node:
                self.store.save_query(name, node)
        self.store.sync_attribute_columns(
            {name: (level_of(value), column_type(value)) for name, value in self.attributes.items()}, stale)
        self.store.set_meta("definition", new)

    def save(self, database: str | Path) -> Path:
        """Copy the database to a file, e.g. to keep a project that lives in memory.

        The project goes on using the database it has; reopen the copy with
        ``Project.open(database)``. The data root is stored relative to the
        new file.

        Args:
            database: The new database file; must not exist yet.

        Returns:
            The file's absolute path.

        Raises:
            FileExistsError: If the file exists.
        """
        import sqlite3

        target = Path(database).resolve()
        if target.exists():
            raise FileExistsError(f"{target} exists; choose a new file")
        target.parent.mkdir(parents=True, exist_ok=True)
        copy = sqlite3.connect(target)
        try:
            self.store.db.backup(copy)
            definition = self.store.get_meta("definition")
            definition["data_root"] = settings_io.stored(self.data_root, "", {}, target.parent)["data_root"]
            with copy:
                copy.execute("UPDATE meta SET value = ? WHERE key = 'definition'", (json.dumps(definition),))
        finally:
            copy.close()
        return target

    def close(self) -> None:
        """Close the database connection."""
        self.store.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


    def _context(self) -> Context:
        return Context(Cache(self.store), self.rcsb)

