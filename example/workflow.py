import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_linx import LinxReference, linx

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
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
        reference=LinxReference(
            "fixture/ensembl_gene_data.csv", "fixture/ensembl_trans_exon_data.csv",
            "fixture/ensembl_protein_features.csv", "fixture/ensembl_trans_splice_data.csv",
            "fixture/panel.tsv", "fixture/fusions.csv",
        ),
        resources=profile["resources"],
        image=os.environ.get("LINX_SIF"),
    ),
    key="example",
)
