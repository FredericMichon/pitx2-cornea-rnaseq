# Raw input data

Place the eight BGI raw read-count workbooks here before running the analysis.

Expected filenames are those listed in `config/samples.tsv`:

- `Read counts Male control_cornea.xlsx`
- `Read counts Female control_cornea.xlsx`
- `Read counts Male Mutant_cornea.xlsx`
- `Read counts Female Mutant_cornea.xlsx`
- `Read counts Male control_trigeminal ganglia.xlsx`
- `Read counts Female control_trigeminal ganglia.xlsx`
- `Read counts Male mutant_trigeminal ganglia.xlsx`
- `Read counts Female mutant_trigeminal ganglia.xlsx`

If your local filenames include suffixes such as `(1)` or `(2)`, either rename them to the expected names or edit `config/samples.tsv`.

The raw data themselves should normally be deposited in GEO/SRA or another controlled scientific data repository, not committed to GitHub.
