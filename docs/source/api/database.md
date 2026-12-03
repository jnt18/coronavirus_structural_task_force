# `tfvp.Database`

`Database` and its exceptions; how to use it is in the [user guide](../guide/index.md). The class is assembled from one mixin per part in `tfvp.database` (definition, search, files, validation, run, results, compare, reports, website).

```{eval-rst}
.. autoclass:: tfvp.Database
   :members:
   :inherited-members:

.. autoexception:: tfvp.MissingDataRoot

.. autoexception:: tfvp.SettingsChanged

.. autodata:: tfvp.database.ALL_STEPS

.. autodata:: tfvp.database.DEFAULT_ATTRIBUTES

.. autodata:: tfvp.database.DEFAULT_LAYOUT
```

## `tfvp.database.reports`

```{eval-rst}
.. autofunction:: tfvp.database.reports.release_week

.. autofunction:: tfvp.database.reports.render_report
```

## `tfvp.database.readme`

```{eval-rst}
.. automodule:: tfvp.database.readme
   :members:
```
