import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_linx import LinxReference, linx, linx_germline, linx_visualize

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
reference = LinxReference(
    "fixture/ensembl_gene_data.csv", "fixture/ensembl_trans_exon_data.csv",
    "fixture/ensembl_protein_features.csv", "fixture/ensembl_trans_splice_data.csv",
    "fixture/panel.tsv", "fixture/fusions.csv",
)
analysis = gwf.task(
    linx(
        tumor="T",
        purple={
            "purity": "fixture/T.purple.purity.tsv",
            "purple_qc": "fixture/T.purple.qc",
            "somatic_copy_numbers": "fixture/T.purple.cnv.somatic.tsv",
            "gene_copy_numbers": "fixture/T.purple.cnv.gene.tsv",
            "somatic_drivers": "fixture/T.purple.driver.catalog.somatic.tsv",
            "somatic_sv_vcf": "fixture/T.purple.sv.vcf.gz",
            "somatic_sv_tbi": "fixture/T.purple.sv.vcf.gz.tbi",
        },
        reference=reference,
        resources=profile["resources"],
        image=os.environ.get("LINX_SIF"),
    ),
    key="example",
)

# Exercise germline interpretation with the same artificial deletion.
# A real analysis supplies the distinct germline SV VCF and index from PURPLE.
germline = gwf.task(
    linx_germline(
        tumor="T",
        purple={
            "germline_sv_vcf": "fixture/T.purple.sv.vcf.gz",
            "germline_sv_tbi": "fixture/T.purple.sv.vcf.gz.tbi",
        },
        reference=reference,
        resources=profile["resources"],
        image=os.environ.get("LINX_SIF"),
    ),
    key="example",
)

plots = gwf.task(
    linx_visualize(
        tumor="T", reference=reference, annotations=analysis.outputs,
        amber={"b_allele_frequencies": "fixture/T.amber.baf.tsv.gz"},
        cobalt={"read_depth_ratios": "fixture/T.cobalt.ratio.tsv.gz"},
        purple={
            "purple_segments": "fixture/T.purple.segment.tsv",
            "somatic_drivers": "fixture/T.purple.driver.catalog.somatic.tsv",
        },
        resources=profile["resources"],
        image=os.environ.get("LINX_SIF"),
    ),
    key="example",
)
