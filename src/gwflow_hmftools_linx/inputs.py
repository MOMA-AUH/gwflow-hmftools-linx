from dataclasses import dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class LinxReference:
    """HMF Ensembl cache, driver panel TSV, and known fusions CSV for GRCh38."""

    gene_data: str | Path
    trans_exon_data: str | Path
    protein_features: str | Path
    trans_splice_data: str | Path
    driver_panel: str | Path
    known_fusions: str | Path

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{field.name} requires a file path")
