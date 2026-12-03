"""All analysis parameters in one place, serialisable to JSON for reproducibility."""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

# Starting points only: always adapt to your tissue and panel.
# Matching against the panel is case-insensitive, so the same list works for human and mouse symbols.
DEFAULT_MARKERS: dict[str, list[str]] = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "CDH1"],
    "T cell": ["CD3E", "CD3D", "CD2", "TRAC"],
    "B cell": ["MS4A1", "CD79A", "CD19"],
    "Myeloid": ["CD68", "CD163", "LYZ", "CD14"],
    "Endothelial": ["PECAM1", "VWF", "CDH5"],
    "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Smooth muscle": ["ACTA2", "MYH11", "DES"],
}

BRAIN_MARKERS: dict[str, list[str]] = {
    "Excitatory neuron": ["SLC17A7", "SLC17A6", "NEUROD6", "SATB2"],
    "Inhibitory neuron": ["GAD1", "GAD2", "SLC32A1", "DLX5"],
    "Neural progenitor": ["SOX2", "PAX6", "HES1", "NES"],
    "Intermediate progenitor": ["EOMES", "NEUROG2"],
    "Astrocyte": ["GFAP", "AQP4", "ALDH1L1", "SLC1A3"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MOBP"],
    "OPC": ["PDGFRA", "CSPG4", "OLIG2"],
    "Microglia": ["CX3CR1", "P2RY12", "TMEM119", "AIF1"],
    "Endothelial": ["CLDN5", "PECAM1", "FLT1"],
}

MARKER_PRESETS: dict[str, dict[str, list[str]]] = {
    "Generic (peripheral tissues)": DEFAULT_MARKERS,
    "Brain / brain organoids": BRAIN_MARKERS,
}


@dataclass
class SampleSpec:
    name: str
    path: str
    condition: str = "NA"


@dataclass
class QCParams:
    min_counts: int = 10            # min transcripts per cell
    min_genes: int = 3              # min detected genes per cell
    max_control_frac: float = 0.05  # max fraction of control probe/codeword counts
    min_cell_area: float = 5.0      # um^2
    max_cell_area: float | None = None
    min_cells_per_gene: int = 5


@dataclass
class ClusterParams:
    resolution: float = 0.5
    n_neighbors: int = 15
    n_pcs: int = 50
    harmony_policy: str = "auto"    # "auto" | "on" | "off"
    seed: int = 0


@dataclass
class AnnotationParams:
    markers: dict[str, list[str]] = field(default_factory=lambda: {k: list(v) for k, v in DEFAULT_MARKERS.items()})
    min_score: float = 0.2          # best cluster score below this -> "Unassigned"
    max_second_ratio: float = 0.8   # 2nd best >= ratio x best -> "A/B?"
    manual_labels: dict[str, str] = field(default_factory=dict)  # cluster id -> label


@dataclass
class SpatialParams:
    delaunay_max_edge_um: float = 30.0
    nhood_n_perms: int = 500
    niche_radius_um: float = 50.0
    n_niches: int = 8
    moran_n_perms: int = 0          # 0 = analytic p-values (fast); >0 = permutation p-values
    seed: int = 0


@dataclass
class PipelineParams:
    samples: list[SampleSpec] = field(default_factory=list)
    qc: QCParams = field(default_factory=QCParams)
    cluster: ClusterParams = field(default_factory=ClusterParams)
    annotation: AnnotationParams = field(default_factory=AnnotationParams)
    spatial: SpatialParams = field(default_factory=SpatialParams)

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "PipelineParams":
        return cls(
            samples=[SampleSpec(**s) for s in d.get("samples", [])],
            qc=QCParams(**d.get("qc", {})),
            cluster=ClusterParams(**d.get("cluster", {})),
            annotation=AnnotationParams(**d.get("annotation", {})),
            spatial=SpatialParams(**d.get("spatial", {})),
        )

    def save(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2, ensure_ascii=False))

    @classmethod
    def load(cls, path: str | Path) -> "PipelineParams":
        return cls.from_dict(json.loads(Path(path).read_text()))
