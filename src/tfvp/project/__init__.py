"""A validation project: its definition, its database and how to run it.

Define a project once; this creates its database, which stores the definition::

    import tfvp
    from rcsbapi.search import AttributeQuery

    sars2 = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", "2697049")
    project = tfvp.Project("myproject/sars.sqlite", data_root="myproject", queries={"sars-cov-2": sars2})
    project.update(start="beginning")   # search, then per entry download and validate

Reopen it later with ``tfvp.Project.open("myproject/sars.sqlite")``. To change
the definition, call ``tfvp.Project`` again with the full definition:
additions (a query, an attribute) just apply; changing or removing what is
already stored raises ``SettingsChanged`` unless ``accept_changes=True``.

Run options (file types, validation steps, step options) are arguments of
``update``. Every run can be interrupted and started again: files that were
downloaded and steps that were validated (for the entry's current revision)
are not repeated. Downloads run in a background thread with their own event
loop, so runs work in Jupyter notebooks as well as in scripts.
"""

from tfvp.project.definition import (ALL_STEPS, DEFAULT_ATTRIBUTES, DEFAULT_LAYOUT, NO_OPTIONS, DefinitionMixin,
                                     SettingsChanged)
from tfvp.project.files import FilesMixin
from tfvp.project.results import ResultsMixin
from tfvp.project.run import RunMixin
from tfvp.project.search import SearchMixin
from tfvp.project.validation import ValidationMixin
from tfvp.project.website import WebsiteMixin

__all__ = ["ALL_STEPS", "DEFAULT_ATTRIBUTES", "DEFAULT_LAYOUT", "NO_OPTIONS", "Project", "SettingsChanged"]


class Project(DefinitionMixin, SearchMixin, FilesMixin, ValidationMixin, RunMixin, ResultsMixin,
              WebsiteMixin):
    """Define a project, creating its database if it does not exist.

    The definition is stored in the database; later sessions reopen the
    project with ``Project.open(database)``. Paths are relative to the
    current working directory.

    Args:
        database: Database file (created if missing). ``None`` (the default)
            keeps the database in memory, for trying things out: it is gone
            when Python exits unless copied to a file with ``save``.
        data_root: Folder for the downloaded data: one folder per entry, as
            given by ``layout``. Stored relative to the database file.
        queries: ``{name: query}``, all queries of the project. A query is an
            rcsb-api search query (``rcsbapi.search.AttributeQuery(...) &
            TextQuery(...)``), a JSON file as copied from "Search API" on
            rcsb.org, or that JSON as a dict.
        attributes: ``{name: attribute}`` stored for every polymer entity
            (or entry, for entry-level attributes) and usable in ``layout``.
            An attribute is an object with a ``compute`` method, such as
            ``tfvp.attributes.UniProtMatch()``,
            ``RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name")``
            or your own class (see ``tfvp.attributes``). They are computed
            in this order; each sees the values of those before it.
        layout: Folder template over the attributes and ``entry``, ``query``,
            ``method`` and ``year`` (see ``tfvp.layout``).
        accept_changes: Apply structural changes to an existing project
            instead of raising ``SettingsChanged``.
        rcsb: Factory for the RCSB client; replaceable for testing.
        downloader: Factory ``(connections) -> Downloader``; replaceable for testing.

    Raises:
        SettingsChanged: If the definition changes what the project was built
            with and ``accept_changes`` is not set. The message lists the changes.
    """

