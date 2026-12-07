# Astrocyte cholesterol biosynthesis in epileptogenesis

This repository accompanies *Epileptogenesis is accompanied by state-specific attenuation of astrocyte cholesterol biosynthesis and SREBP2 programs*.

## Analysis script order

The number before the first underscore identifies the analysis step. The second number gives the order within that step. The runner uses the same step order when running all stages.

1. Bulk RNA-seq
2. Single-nucleus atlas and quality control
3. Lipid pathways and astrocyte pseudobulk
4. Astrocyte states and R2 functional characterization
5. SREBP-associated regulation and virtual perturbation
6. YY1-associated transcription and promoter chromatin
7. Neuron–astrocyte associations and cell communication
8. Human genetic associations

## Run the figure and statistical workflows

Use Linux with R 4.4.2, Python 3.10 for CellOracle, Cairo and Times New Roman installed. Any Python 3.8 or newer can run the driver. Create a separate Python 3.10 environment for the CellOracle step and set `ANALYSIS_PYTHON` to its Python executable. Set `R_LIBS` if the R packages are installed in a separate library.

```bash
python3 reproduce.py list
python3 reproduce.py check --inputs /path/to/processed-inputs
python3 reproduce.py run --inputs /path/to/processed-inputs --output runs --verify
```

The runner copies each stage's inputs to its own working tree. It writes tables, PDFs and execution logs there. The input tree remains read-only from the workflow's perspective. Use a new output directory for a second run.

Run only the selected-program neuronal analysis and human-genetics panel with:

```bash
python3 reproduce.py run --inputs /path/to/processed-inputs --output selected-runs \
  --stages neuron_programs human_genetics --verify
```

## Inputs and scope

[`data_sources.tsv`](data_sources.tsv) links the public source datasets. [`workflow.json`](workflow.json) lists the exact relative inputs, script order and expected outputs for each stage. Stages use the archived inputs described there, including the original sample metadata, frozen gene sets, normalized or aggregated expression, and, for some stages, fitted models or plot-level tables. Both the code and the corresponding input bundle are needed.

The bulk stage reruns differential expression and enrichment from the deposited count matrix. The selected-program neuronal stage refits the four models using the 31 complete sample IDs and archived pseudobulk counts. The workflow also reruns selected UCell score contrasts and the signed CellOracle network perturbations. The cis-MR stage recalculates the four displayed GLS-IVW estimates from harmonized variant associations and signed LD matrices, checks agreement with the archived estimates, and redraws the forest. The atlas drawing, virtual knockout display, some YY1 and cell communication panels, and transcriptome-wide neuronal drawings use intermediate results from the original analyses. Reconstructing those intermediates from the underlying public deposits requires additional processing.

The code produces individual panels and analysis tables. The submitted composite layouts and panel letters were assembled separately. The manuscript figure PDFs are the reference for the final layout.

All 19 stages completed with the archived inputs in the original Linux environments. The selected-program neuronal and cis-MR stages also completed from a separately prepared input snapshot after checksum verification. The cis-MR script checks all four point estimates, standard errors, confidence limits and P values against the archived analysis.

## Prepare the input bundle from the archived analysis

The archive root contains the recorded study project directory and upstream resources at the relative paths defined in the workflow. Given that archive:

```bash
python3 reproduce.py prepare --inputs /path/to/analysis-archive --output /path/to/processed-inputs
```

Use a destination outside the archive. The command writes a SHA-256 inventory and copies only the files matched by the stage declarations. Publish a separately deposited, shareable input snapshot or the corresponding access routes alongside the code release. MSigDB and other third-party files retain the terms of their source repositories.

The optional `--stages` argument works with `check`, `prepare` and `run`. A single-stage bundle is sufficient for that stage.

## Computational environment

The R package versions for the verification run are in `r-packages.tsv`. Use R 4.4.2 with Bioconductor 3.20 as the starting environment. Install GitHub packages at the recorded commit when a commit is listed. CellChat requires systemfonts 1.3.2 in the tested environment. If these packages are installed in a separate R library, point `CELLCHAT_R_LIBS` to that library and its dependencies. See `requirements-celloracle.txt` for the CellOracle Python environment requirements. Use Cairo and install the same font to reproduce PDF glyph widths.

For the CellOracle build, install GSL and pkg-config in the Python environment or on the system. In the activated Python 3.10 environment run:

```bash
python -m pip install 'setuptools<70' 'wheel<0.46' numpy==1.23.5 cython==0.29.36
python -m pip install --no-build-isolation -r requirements-celloracle.txt
python -m pip check
```


