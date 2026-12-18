# Validation

The scripts here draw every plot in R with real Seurat, draw it again with SeuratPlot and compare the two. They are not needed to use the library. The stored files in `tests/data/` come from the same scripts.

## What you need

- R with Seurat, ggplot2, svglite, ragg, jsonlite and hdf5r.
- Python with SeuratPlot installed as `pip install -e ".[dev]"`.
- The Liberation Sans font on both sides.

## Steps for the pbmc3k comparison

1. Build the Seurat object and export it.

   ```bash
   Rscript validation/r/build_object.R <input_dir> <export_dir>
   ```

   `input_dir` holds `counts.mtx`, `genes.txt`, `barcodes.txt` and `celltype.csv` for the public pbmc3k dataset.

2. Build the matching AnnData file.

   ```bash
   python validation/python/build_h5ad.py <export_dir> pbmc3k_ref.h5ad
   ```

3. Render the references in R. There is one script per group of plots.

   ```bash
   Rscript validation/r/reference_easy.R <export_dir>/pbmc3k.rds ref/easy
   Rscript validation/r/reference_easy_extra.R <export_dir>/pbmc3k.rds ref/easy_extra
   Rscript validation/r/reference_medium.R <export_dir>/pbmc3k.rds ref/medium
   Rscript validation/r/reference_hard.R <export_dir>/pbmc3k.rds ref/hard
   ```

4. Draw the same plots with SeuratPlot and compare. The four environment variables name the versions the R side ran with.

   ```bash
   SEURATPLOT_SEURAT=5.5.1 SEURATPLOT_GGPLOT2=4.0.5 SEURATPLOT_R=4.5.3 SEURATPLOT_RLANG=1.3.0 \
     python validation/python/run_parity.py easy pbmc3k_ref.h5ad ref/easy out/easy
   ```

   The script prints one row per plot. `out/easy` receives the SeuratPlot figures and a side by side image for each plot.

5. Collect the rows of all runs in one file, with a line `== <setup> <suite>` before each run, and build the report.

   ```bash
   python validation/python/parity_report.py parity.log docs/parity_report.md
   ```

## The small set used by the tests

```bash
Rscript validation/r/reference_small.R ref/small
python validation/python/make_test_data.py ref/small tests/data/<profile>
```

`reference_small.R` uses the `pbmc_small` object that ships with SeuratObject, so the stored files stay small. Run it once for every R setup and store each result under its own profile folder.

## Pictures for the README

```bash
python validation/python/readme_images.py pbmc3k_ref.h5ad ref out docs/images
```
