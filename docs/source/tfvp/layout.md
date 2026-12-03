# `tfvp.layout`

`layout` is a template for each entry's folder, relative to the data root; the default is `"{query}/{protein}/{entry}"`.

- **Folder names.** An entry's value is its entry-level values, or the
  sorted, unique values of its entities, joined with `-` in folder names. Folder names keep only
  letters, digits and `._+-`.
- **Layout fields.** Every attribute, plus `entry`, `query`, `method` and
  `year`. A layout must contain `{entry}`. Fields can share a folder name:
  `"{query}_{protein}/{entry}"` gives `sars-cov-2_3C-like_proteinase_nsp5/39kl`,
  while `"{query}/{protein}/{entry}"` nests them. Python format syntax
  works, for example `"{entry[1:3]}/{entry}"` (wwPDB style).

## API

```{eval-rst}
.. automodule:: tfvp.layout
   :members:
```
