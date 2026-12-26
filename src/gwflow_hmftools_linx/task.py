import json
import re
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import LinxReference
from .resources import job_budget


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


_PURPLE = {
    "purity": "purity.tsv", "purple_qc": "qc",
    "somatic_copy_numbers": "cnv.somatic.tsv", "gene_copy_numbers": "cnv.gene.tsv",
    "somatic_drivers": "driver.catalog.somatic.tsv",
    "somatic_sv_vcf": "sv.vcf.gz", "somatic_sv_tbi": "sv.vcf.gz.tbi",
}
_REPORTS = {
    "svs": "svs", "clusters": "clusters", "links": "links", "breakends": "breakend",
    "fusions": "fusion", "drivers": "drivers", "driver_catalog": "driver.catalog",
}


@task_template
def linx(*, tumor: str, purple: Mapping, reference: LinxReference, resources: Mapping,
         image: str | Path | None = None) -> Task:
    """Interpret somatic structural variants and look for fusions in one PURPLE fit."""
    return _annotate(tumor, purple, reference, resources, image, germline=False)


@task_template
def linx_germline(*, tumor: str, purple: Mapping, reference: LinxReference, resources: Mapping,
                  image: str | Path | None = None) -> Task:
    """Interpret germline structural variants using the tumor identifier on PURPLE files."""
    return _annotate(tumor, purple, reference, resources, image, germline=True)


def _annotate(tumor, purple, reference, resources, image, *, germline):
    if not isinstance(tumor, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", tumor):
        raise ValueError("Invalid tumor name")
    longest = ".linx.germline.driver.catalog.tsv" if germline else ".purple.driver.catalog.somatic.tsv"
    if len(tumor + longest) > 255:
        raise ValueError("Sample filename exceeds 255 bytes")
    if not isinstance(reference, LinxReference):
        raise TypeError("reference must be a LinxReference")
    if not isinstance(purple, Mapping):
        raise TypeError("purple must be a mapping of named outputs")
    options, heap = job_budget(resources)
    staged = {
        "drivers.tsv": reference.driver_panel,
        "ensembl/ensembl_gene_data.csv": reference.gene_data,
        "ensembl/ensembl_trans_exon_data.csv": reference.trans_exon_data,
        "ensembl/ensembl_protein_features.csv": reference.protein_features,
        "ensembl/ensembl_trans_splice_data.csv": reference.trans_splice_data,
    }
    if germline:
        calls = {"germline_sv_vcf": "sv.germline.vcf.gz", "germline_sv_tbi": "sv.germline.vcf.gz.tbi"}
        reports = {"svs": "svs", "clusters": "clusters", "links": "links", "breakends": "breakend",
                   "disruptions": "disruption", "driver_catalog": "driver.catalog"}
        prefix = f"{tumor}.linx.germline"
        flags = ["-germline", "-sv_vcf", f"purple/{tumor}.purple.sv.germline.vcf.gz"]
    else:
        calls, reports = _PURPLE, _REPORTS
        staged["fusions.csv"] = reference.known_fusions
        prefix = f"{tumor}.linx"
        flags = ["-sv_vcf", f"purple/{tumor}.purple.sv.vcf.gz", "-purple_dir", "purple",
                 "-known_fusion_file", "fusions.csv", "-no_vis_files"]
    for key, suffix in calls.items():
        if purple.get(key) is None:
            raise ValueError(f"purple requires {key}")
        staged[f"purple/{tumor}.purple.{suffix}"] = purple[key]
    outputs = {key: f"{prefix}.{suffix}.tsv" for key, suffix in reports.items()}
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << shlex.join([
        "micromamba", "run", "-p", "/opt/conda/envs/runtime", "linx", f"-Xmx{heap}m",
        "-sample", tumor, *flags,
        "-ref_genome_version", "38", "-ensembl_data_dir", "ensembl",
        "-driver_gene_panel", "drivers.tsv",
        "-threads", str(options["cores"]), "-output_dir", "./",
    ])
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
