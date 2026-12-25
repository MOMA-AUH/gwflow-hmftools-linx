# gwflow-hmftools-linx

Run somatic LINX 2.3.1 with the outputs of a variant-assisted PURPLE fit.
Pass the original tumor identifier, `purple=fit.outputs`, and the matching
GRCh38 HMF reference data shown in [the example](example/workflow.py).
The cache needs gene, transcript/exon, protein feature, and splice data.
Use the same driver panel as PURPLE and a known fusions CSV.

The task exposes `svs`, `clusters`, `links`, `breakends`, `fusions`,
`drivers`, and `driver_catalog`. This version omits germline LINX,
visualization, and neoepitope reports. Scientific agreement with the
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
the invented in-frame fusion TEST21_TEST22. Use these data
only for testing. See [release instructions](docs/releasing.md).
