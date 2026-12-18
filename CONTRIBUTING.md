# Contributing

Thanks for your interest in SeuratPlot. Bug reports, plots that do not match R and pull requests are all welcome.

## Reporting a plot that does not match

The most useful report has four things.

1. The R code and the SeuratPlot code that should give the same plot.
2. Both figures, saved at the same size.
3. The output of `packageVersion("Seurat")`, `packageVersion("ggplot2")` and `R.version.string`.
4. The profile you set with `srt.set_profile`, if any.

A public dataset such as pbmc3k makes the problem easy to reproduce.

## Setting up

```bash
git clone https://github.com/taeyunkim03/seuratplot
cd seuratplot
pip install -e ".[dev]"
```

## Checks

```bash
ruff check .
ruff format --check .
pytest -m "not slow"
```

`pytest -m slow` runs the test on 500,000 cells.

The parity tests compare against R output stored in `tests/data/`. They need the font the references were made with. On Debian or Ubuntu that is `sudo apt install fonts-liberation`. Without it those tests are skipped.

## How the code is organised

- `src/seuratplot/_ggplot.py` lays a plot out the way ggplot2 and cowplot do. `_patchwork.py` arranges several plots.
- `_fonts.py`, `_rtext.py`, `_rshape.py` and `_rimage.py` reproduce how R's devices measure and draw text, points and images.
- `_rmath.py`, `_rhash.py` and `_rrandom.py` reproduce R's numerics, the legend hash and the random number generator.
- One module per plot holds the Seurat logic, for example `_dimplot.py` or `_dotplot.py`.
- `_profile.py` holds every rule that depends on the Seurat, ggplot2, R or rlang version.

## Matching R

Read the R source before changing behaviour. A rule that comes from Seurat or ggplot2 source is better than one fitted to a picture.

A change to a plot needs a reference from real R.

1. Add the R call to a script in `validation/r/` and the matching SeuratPlot call to `validation/python/run_parity.py`.
2. Run the R script to write the reference files, then `run_parity.py` to compare.
3. For a test, add the call to `validation/r/reference_small.R` and `tests/cases.py`, and rebuild `tests/data/` with `validation/python/make_test_data.py`.

If Seurat or ggplot2 behaves differently between versions, add a property to `Profile` and name the version where it changed.

A new argument also needs a row in `docs/arguments.md`. A test compares that table with the function signatures.

## Style

- Code is formatted with ruff. Lines are up to 130 characters.
- Public functions have type hints and docstrings.
- Docs are plain and short.

## License

SeuratPlot is licensed under GPL-3.0-or-later. By sending a pull request you agree that your contribution is published under the same license.
