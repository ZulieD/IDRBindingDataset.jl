# Manipulation

Build a table from the dataset in your browser, then download it as a CSV file.
Nothing is installed and nothing is sent to a server: the tables are read and
joined in the page.

1. **Rows** — one row per protein, per entry (canonical sequence or mutated
   construct) or per residue.
2. **Information** — add the tables of the sources you need. They are joined to the
   rows on `entry_id` when both tables have it, on `protein_id` otherwise (left
   join: rows without a match are kept, with empty cells). A table with several
   rows per protein (for example one row per PDB entry) repeats the row of the
   protein once per match.
3. **Filters** — split, PDB release date, entry state, list of proteins.
4. **Columns** — tick the columns to keep; hover over a column for its description.
5. **Build**, look at the result, then **download** it.

```@raw html
<div id="idr-explorer"><noscript>This page needs JavaScript.</noscript></div>
```

Large tables, such as the residue-level table (2.2 million rows), take a few seconds
to load. Descriptions of every column are on the [Dataset](dataset.md) page.
