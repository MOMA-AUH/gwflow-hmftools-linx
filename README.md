# gwflow-hmftools-linx

Run somatic and germline LINX 2.3.1 with the outputs of a variant-assisted PURPLE fit.
Pass the original tumor identifier, `purple=fit.outputs`, and the matching
GRCh38 HMF reference data shown in [the example](example/workflow.py).
The cache needs gene, transcript/exon, protein feature, and splice data.
Use the same driver panel as PURPLE and a known fusions CSV.

The `linx` task exposes `svs`, `clusters`, `links`, `breakends`, `fusions`,
`drivers`, and `driver_catalog`. The separate `linx_germline` task takes
the same arguments and reads `germline_sv_vcf` and `germline_sv_tbi` from
`purple`. It reuses the panel and cache and exposes `svs`, `clusters`,
`links`, `breakends`, `disruptions`, and `driver_catalog`. Its files use the
tumor ID even for a matched pair. Each task has its own resources.

The somatic task also retains six `vis_*` tables. Use `linx_visualize` with
`annotations=analysis.outputs`, AMBER and COBALT outputs, the same reference,
and the PURPLE fit from gwflow-hmftools-purple 0.1.3 or a compatible build.
The task renders reportable events with the three copy-number tracks. The
`reportable_plots` output is a ZIP of PNG files named by LINX. An empty
archive means the visualizer emitted no reportable plots. The task omits
nonreportable cluster plots and neoepitope reports. Scientific agreement with the
upstream pipeline has not been evaluated.

## Install for a workflow

Use the release Conda command on Linux x86-64 with Apptainer. Configure
`GWFLOW_IMAGE_CACHE` as a shared writable directory if needed. Development
builds require an absolute `image` path to the SIF. Set cores, memory, and
walltime in resources.

## Validate

Run `python -m unittest discover -s tests/unit` with the package installed.
From example run `gwflow -b local workers -n 2 --max-memory 4g` in another
terminal. Run `gwflow -b local run` and `gwflow -b local wait`.
The included files are synthetic PURPLE 4.4 results from a simulated
deletion placed on chr21 and artificial profiles, genes, and annotations.
The synthetic transcripts place both breakends in introns. LINX reports
the invented in-frame fusion TEST21_TEST22. For a software test only, both
tasks process the same artificial deletion. Real workflows must use the
separate somatic and germline call sets from PURPLE. Use these data
only for testing. See [release instructions](docs/releasing.md).
