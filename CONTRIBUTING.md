# Contributing

Report problems with a small example, the versions of csawpy and Python, and the R function
that you compared with. Do not post confidential data.

```sh
python -m pip install -e '.[dev]'
python -m pytest
python -m ruff check .
python -m ruff format --check .
python examples/quickstart.py
```

A numerical change needs a cited source and a comparison with R. Set its limits before you
see the result, as [How results are judged against R](docs/acceptance.md) asks. Never loosen
a limit to hide a difference.

The tests read committed R results and do not need R. To repeat the comparisons, run
`python reference/compare.py` for the legacy method and
`python reference/quasi/compare.py results.csv` for the current one. The second ends with
status 1, because of two known misses. `Rscript reference/generate.R reference` makes the
first set of R results again, in the environment described in `reference/provenance.json`.

## Test an installed build

Start in a clean Git checkout with the development dependencies installed and
an empty `dist/`. Run `python -m build` and `bash scripts/check_distributions.sh`.
On Python 3.11, repeat with
`bash scripts/check_distributions.sh numpy==1.26.0 scipy==1.11.0 pandas==2.1.0`.

Each archive is installed into a fresh temporary environment outside the
checkout. The check verifies the installed version, import location and
quickstart region counts, coordinates and FDR decisions.

Stage intended new files before running the archive check. It compares
the source distribution with the Git file list and the wheel with package
files, license texts and metadata. Contents must match the Git index, so
build before `python reference/compare.py` rewrites the tracked reports.
Review tracked inputs for redistribution rights and sensitive data.
Automated path checks cannot establish either.
