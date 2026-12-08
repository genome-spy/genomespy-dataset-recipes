# /// script
# requires-python = "==3.12.*"
# dependencies = [
#     "h5py==3.15.1",
#     "numpy==2.2.6",
#     "pyarrow==24.0.0",
#     "scikit-learn==1.7.2",
#     "scipy==1.15.3",
#     "threadpoolctl==3.8.0",
#     "umap-learn==0.5.11",
# ]
# ///
"""Build Arrow cell tables for Allen MERFISH coronal sections.

Join Allen expression and atlas annotations by cell label. Fit expression
UMAPs for the dentate gyrus crop and section 38, or a shared UMAP for a
yearbook of multiple sections. The crop also gets a tissue-coordinate backdrop.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from shutil import copyfileobj
from typing import Literal
from urllib.request import urlopen

import h5py  # type: ignore[import-not-found]
import numpy as np  # type: ignore[import-not-found]
import pyarrow as pa  # type: ignore[import-not-found]
from scipy.sparse import csr_matrix  # type: ignore[import-untyped]
from sklearn.decomposition import PCA  # type: ignore[import-not-found]
from threadpoolctl import threadpool_limits  # type: ignore[import-not-found]
from umap import UMAP  # type: ignore[import-not-found]

# Resolve input and output paths relative to the recipe directory.
RECIPE = Path(__file__).resolve().parents[1]

# Section 38 has both granule-lineage subclasses in the dentate gyrus crop.
# The two labels come from Allen's subclass assignments.
SECTION = "C57BL6J-638850.38"
STATES = {"038 DG-PIR Ex IMN": "Immature", "037 DG Glut": "Mature"}

# Keep yearbook training samples and randomized PCA and UMAP fits reproducible.
SEED = 42

# Inclusive bounds in Allen's section-local millimeters, with y increasing down.
# The outer crop supplies tissue context. The tighter y range isolates the
# granule-lineage cells within that crop.
X_DOMAIN = (3.1, 5.0)
Y_DOMAIN = (3.25, 5.15)
FOCUS_Y_DOMAIN = (3.85, 4.60)

# Glutamatergic and GABAergic classes are grouped by their atlas name suffix.
# Use consistent labels for the remaining classes across sections.
ADDITIONAL_CELL_GROUPS = {
    "21 MB Dopa": "Dopaminergic cells",
    "22 MB-HB Sero": "Serotonergic cells",
    "30 Astro-Epen": "Astrocytes & ependymal",
    "31 OPC-Oligo": "Oligodendrocyte lineage",
    "32 OEC": "Olfactory ensheathing cells",
    "33 Vascular": "Vascular",
    "34 Immune": "Immune",
}

# Gray matter uses CCF division names. Keep fiber tracts and ventricles distinct
# and combine the two CCF categories for unassigned tissue.
CCF_CATEGORY_GROUPS = {
    "fiber tracts": "Fiber tracts",
    "ventricular systems": "Ventricles",
    "brain, unassigned": "Unassigned",
    "unassigned": "Unassigned",
}


@dataclass(frozen=True)
class Cell:
    label: str
    x: float
    y: float
    atlas_class: str
    subclass: str
    supertype: str
    cluster: str
    mapping_score: float


def fetch(source: dict[str, str]) -> Path:
    """Verify the cached or downloaded upstream file against its pinned digest."""
    path = RECIPE / "download" / source["filename"]
    path.parent.mkdir(exist_ok=True)
    candidate = path if path.exists() else path.with_suffix(path.suffix + ".part")
    if candidate != path:
        print(f"Downloading {path.name}", flush=True)
        with (
            urlopen(source["url"], timeout=120) as response,
            candidate.open("wb") as file,
        ):
            copyfileobj(response, file, length=1024 * 1024)

    with candidate.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    if digest != source["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {candidate}: {digest}")
    if candidate != path:
        candidate.replace(path)
    return path


def read_sections(path: Path, sections: list[str]) -> dict[str, list[Cell]]:
    groups: dict[str, list[Cell]] = {section: [] for section in sections}
    with path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            section = row["brain_section_label"]
            if section not in groups:
                continue
            groups[section].append(
                Cell(
                    row["cell_label"],
                    float(row["x"]),
                    float(row["y"]),
                    row["class"],
                    row["subclass"],
                    row["supertype"],
                    row["cluster"],
                    float(row["average_correlation_score"]),
                )
            )

    for section, cells in groups.items():
        if not cells or len({cell.label for cell in cells}) != len(cells):
            raise ValueError(f"Expected unique cell labels for {section}")
        cells.sort(key=lambda cell: cell.label)
    return groups


def broad_cell_group(atlas_class: str) -> str:
    """Group Allen classes for the linked section views."""
    if atlas_class.endswith(" Glut"):
        return "Glutamatergic classes"
    if atlas_class.endswith(" GABA"):
        return "GABAergic classes"
    return ADDITIONAL_CELL_GROUPS[atlas_class]


def read_regions(
    coordinates_path: Path,
    parcellation_path: Path,
    cells: list[Cell],
    *,
    missing_region: str | None = None,
) -> list[str]:
    """Map section cell labels to broad CCF divisions or non-gray categories."""
    with parcellation_path.open(encoding="utf-8", newline="") as file:
        region_by_index = {
            row["parcellation_index"]: (
                row["division"]
                if row["category"] == "Basic cell groups and regions"
                else CCF_CATEGORY_GROUPS[row["category"]]
            )
            for row in csv.DictReader(file)
        }

    cell_ids = {cell.label for cell in cells}
    region_by_cell: dict[str, str] = {}
    with coordinates_path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            label = row["cell_label"]
            if label in cell_ids:
                if label in region_by_cell:
                    raise ValueError(f"Duplicate CCF annotation for cell {label}")
                region_by_cell[label] = region_by_index[row["parcellation_index"]]

    if missing_region is not None:
        return [region_by_cell.get(cell.label, missing_region) for cell in cells]
    if len(region_by_cell) != len(cell_ids):
        raise ValueError("Every displayed section cell must have a CCF annotation")
    return [region_by_cell[cell.label] for cell in cells]


def focus_cells(section: list[Cell]) -> tuple[list[Cell], list[Cell]]:
    """Crop a single dentate gyrus and retain nearby tissue for orientation."""
    crop = sorted(
        (
            cell
            for cell in section
            if X_DOMAIN[0] <= cell.x <= X_DOMAIN[1]
            and Y_DOMAIN[0] <= cell.y <= Y_DOMAIN[1]
        ),
        key=lambda cell: cell.label,
    )
    focus = [
        cell
        for cell in crop
        if cell.subclass in STATES and FOCUS_Y_DOMAIN[0] <= cell.y <= FOCUS_Y_DOMAIN[1]
    ]
    if {cell.subclass for cell in focus} != STATES.keys():
        raise ValueError("The dentate gyrus crop must contain both atlas subclasses")

    focus_ids = {cell.label for cell in focus}
    context = [cell for cell in crop if cell.label not in focus_ids]
    if not context:
        raise ValueError("The focus must include surrounding tissue")
    return focus, context


def expression_index(path: Path) -> dict[str, int]:
    with h5py.File(path) as file:
        labels = file["obs/cell_label"].asstr()[:]
    index = {label: row for row, label in enumerate(labels)}
    if len(index) != len(labels):
        raise ValueError("Expression cell labels must be unique")
    return index


def measured_gene_panel(file: h5py.File) -> tuple[np.ndarray, tuple[str, ...]]:
    # Ensembl mouse gene IDs identify the measured panel among the blank probes.
    identifiers = file["var/gene_identifier"].asstr()[:].astype(str)
    measured = np.char.startswith(identifiers, "ENSMUSG")
    panel = tuple(identifiers[measured].tolist())
    if len(panel) != 500 or len(set(panel)) != 500:
        raise ValueError(f"{file.filename}: expected 500 unique measured genes")
    return measured, panel


def verify_gene_order(paths: list[Path]) -> None:
    """Check that the shared PCA sees the same features in every section."""
    reference = None
    for path in paths:
        with h5py.File(path) as file:
            _, panel = measured_gene_panel(file)
        if reference is None:
            reference = panel
        elif panel != reference:
            raise ValueError(
                f"{path.name}: measured gene IDs or order differ from {paths[0].name}"
            )


def read_expression(path: Path, rows: list[int]) -> np.ndarray:
    """Read the selected rows of Allen's AnnData CSR matrix in cell order."""
    with h5py.File(path) as file:
        matrix = file["X"]
        if matrix.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected an AnnData CSR expression matrix")
        values = csr_matrix(
            (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
            shape=tuple(matrix.attrs["shape"]),
        )
        genes, _ = measured_gene_panel(file)
        expression = values[rows][:, genes].toarray().astype(np.float32)
    if not np.isfinite(expression).all() or np.any(expression < 0):
        raise ValueError("Expected finite, nonnegative log2 expression values")
    return expression


def write_arrow(path: Path, table: pa.Table) -> None:
    path.parent.mkdir(exist_ok=True)
    temporary = path.with_suffix(".tmp")
    # A fixed gzip timestamp keeps rebuilt files comparable by checksum.
    with temporary.open("wb") as file:
        with gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as compressed:
            with pa.ipc.new_stream(compressed, table.schema) as writer:
                writer.write_table(table)
    with gzip.open(temporary, "rb") as file:
        if not table.equals(pa.ipc.open_stream(file).read_all()):
            raise ValueError(f"Arrow round trip changed {path.name}")
    temporary.replace(path)


def verify_outputs(outputs: dict[str, dict[str, int | str]]) -> None:
    """Check the local Arrow files against their accepted fingerprints."""
    for relative_path, expected in outputs.items():
        path = RECIPE / relative_path
        size = path.stat().st_size
        if size != expected["fileSizeBytes"]:
            raise ValueError(f"{relative_path}: unexpected file size ({size} bytes)")
        with path.open("rb") as file:
            digest = hashlib.file_digest(file, "sha256").hexdigest()
        if digest != expected["sha256"]:
            raise ValueError(f"{relative_path}: SHA-256 mismatch ({digest})")
        with gzip.open(path, "rb") as file:
            rows = sum(batch.num_rows for batch in pa.ipc.open_stream(file))
        if rows != expected["rows"]:
            raise ValueError(f"{relative_path}: unexpected row count ({rows:,})")
        print(f"Verified {relative_path} ({rows:,} rows)")


def linked_cell_table(
    expression_path: Path,
    cells: list[Cell],
    rows_by_label: dict[str, int],
    *,
    pca_solver: Literal["full", "randomized"],
) -> pa.Table:
    rows = [rows_by_label[cell.label] for cell in cells]
    expression = read_expression(expression_path, rows)

    # Fit the embedding on measured gene expression alone.
    print(f"Computing UMAP for {len(cells):,} cells", flush=True)
    with threadpool_limits(limits=1):
        pcs = PCA(
            n_components=30, svd_solver=pca_solver, random_state=SEED
        ).fit_transform(expression)
        embedding = UMAP(
            n_neighbors=20,
            min_dist=0.25,
            metric="euclidean",
            random_state=SEED,
            n_jobs=1,
        ).fit_transform(pcs)

    return cell_table(cells, embedding)


def cell_table(cells: list[Cell], embedding: np.ndarray) -> pa.Table:
    if embedding.shape != (len(cells), 2) or not np.isfinite(embedding).all():
        raise ValueError("UMAP must provide finite coordinates for every cell")

    return pa.table(
        {
            "cellId": [cell.label for cell in cells],
            "spatialX": pa.array([cell.x for cell in cells], type=pa.float32()),
            "spatialY": pa.array([cell.y for cell in cells], type=pa.float32()),
            "umapX": embedding[:, 0],
            "umapY": embedding[:, 1],
            "subclass": [cell.subclass for cell in cells],
            "supertype": [cell.supertype for cell in cells],
            "cluster": [cell.cluster for cell in cells],
            "mappingScore": [cell.mapping_score for cell in cells],
        },
    )


def prepare_section(sources: dict[str, dict[str, str]]) -> None:
    section = read_sections(fetch(sources["cellAnnotation"]), [SECTION])[SECTION]
    expression_path = fetch(sources["expressionMatrix"])
    focus, context = focus_cells(section)
    output = RECIPE / "output"

    rows_by_label = expression_index(expression_path)
    focus_table = linked_cell_table(
        expression_path, focus, rows_by_label, pca_solver="full"
    )
    focus_table = focus_table.add_column(
        5, "maturation", pa.array([STATES[cell.subclass] for cell in focus])
    )
    write_arrow(output / "dentate-gyrus-cells.arrow.gz", focus_table)
    write_arrow(
        output / "surrounding-tissue.arrow.gz",
        pa.table(
            {
                "spatialX": pa.array([cell.x for cell in context], type=pa.float32()),
                "spatialY": pa.array([cell.y for cell in context], type=pa.float32()),
            },
        ),
    )
    print(f"Wrote {len(focus):,} linked cells and {len(context):,} surrounding cells")

    # The expression and annotation releases cover slightly different sets of cells.
    matched = [cell for cell in section if cell.label in rows_by_label]
    print(
        f"Matched {len(matched):,} cells by label from {len(section):,} annotations "
        f"and {len(rows_by_label):,} expression rows",
        flush=True,
    )
    regions = read_regions(
        fetch(sources["ccfCoordinates"]), fetch(sources["ccfRegionNames"]), matched
    )
    # Randomized PCA avoids a full decomposition of the section's 500-gene matrix.
    section_table = linked_cell_table(
        expression_path, matched, rows_by_label, pca_solver="randomized"
    )
    section_table = add_annotations(section_table, matched, regions)
    write_arrow(output / "whole-section-cells.arrow.gz", section_table)
    print(f"Wrote {section_table.num_rows:,} cells from the whole coronal section")


def add_annotations(table: pa.Table, cells: list[Cell], regions: list[str]) -> pa.Table:
    table = (
        table.append_column(
            "atlasClass", pa.array([cell.atlas_class for cell in cells])
        )
        .append_column(
            "cellGroup",
            pa.array([broad_cell_group(cell.atlas_class) for cell in cells]),
        )
        .append_column("region", pa.array(regions))
    )
    # Dictionary indices keep repeated atlas annotations compact in Arrow.
    int8_dictionary = pa.dictionary(pa.int8(), pa.string())
    int16_dictionary = pa.dictionary(pa.int16(), pa.string())
    float32 = pa.float32()
    section_schema = pa.schema(
        [
            ("cellId", pa.string()),
            ("spatialX", float32),
            ("spatialY", float32),
            ("umapX", float32),
            ("umapY", float32),
            ("subclass", int16_dictionary),
            ("supertype", int16_dictionary),
            ("cluster", int16_dictionary),
            ("mappingScore", float32),
            ("atlasClass", int8_dictionary),
            ("cellGroup", int8_dictionary),
            ("region", int8_dictionary),
        ]
    )
    return table.cast(section_schema)


@dataclass(frozen=True)
class YearbookSection:
    number: int
    path: Path
    cells: list[Cell]
    rows: list[int]
    training: np.ndarray


def project_yearbook_sections(
    pca: PCA,
    model: UMAP,
    projections: list[tuple[Path, list[int], np.ndarray, np.ndarray]],
    batch_size: int,
) -> list[np.ndarray]:
    embeddings = []
    with threadpool_limits(limits=1):
        for path, rows, sample, fitted in projections:
            # Keep the fitted points and project the remaining cells.
            embedding = np.empty((len(rows), 2), dtype=np.float32)
            embedding[sample] = fitted
            pending = np.setdiff1d(np.arange(len(rows)), sample, assume_unique=True)
            pcs = pca.transform(read_expression(path, rows))
            for offset in range(0, len(pending), batch_size):
                batch = pending[offset : offset + batch_size]
                embedding[batch] = model.transform(pcs[batch])
            embeddings.append(embedding)
            print(f"Projected {path.name}", flush=True)
    return embeddings


def prepare_yearbook(
    sources: dict[str, dict[str, str]],
    expression_sources: list[dict[str, str]],
    max_training_cells: int,
    epochs: int,
    batch_size: int,
    output: Path,
    workers: int,
    draw_rank_seed: int | None,
) -> None:
    section_labels = [
        source["filename"].removesuffix("-log2.h5ad") for source in expression_sources
    ]
    expression_paths = [fetch(source) for source in expression_sources]
    verify_gene_order(expression_paths)

    annotations = read_sections(fetch(sources["cellAnnotation"]), section_labels)
    rng = np.random.default_rng(SEED)
    sections: list[YearbookSection] = []
    training: list[np.ndarray] = []

    # Fit one expression-only model using a reproducible sample from each section.
    for label, path in zip(section_labels, expression_paths, strict=True):
        index = expression_index(path)
        cells = [cell for cell in annotations.pop(label) if cell.label in index]
        if not cells:
            raise ValueError(f"No matching expression rows for {label}")
        # The yearbook lays out each section in an 11 mm square.
        if any(not (0 <= cell.x <= 11 and 0 <= cell.y <= 11) for cell in cells):
            raise ValueError(f"Section coordinates outside the 11 mm tile for {label}")
        rows = [index[cell.label] for cell in cells]
        sample = np.sort(
            rng.choice(len(cells), min(max_training_cells, len(cells)), replace=False)
        )
        training.append(read_expression(path, [rows[i] for i in sample]))
        sections.append(
            YearbookSection(int(label.rsplit(".", 1)[1]), path, cells, rows, sample)
        )
        print(f"{label}: {len(cells):,} matched cells", flush=True)

    cells = [cell for section in sections for cell in section.cells]
    if len({cell.label for cell in cells}) != len(cells):
        raise ValueError("Cell labels must be unique across the yearbook")
    regions = read_regions(
        fetch(sources["ccfCoordinates"]),
        fetch(sources["ccfRegionNames"]),
        cells,
        missing_region="No CCF assignment",
    )

    with threadpool_limits(limits=1):
        pca = PCA(n_components=30, svd_solver="randomized", random_state=SEED)
        training_pcs = pca.fit_transform(np.concatenate(training))
        print(f"Fitting yearbook UMAP on {len(training_pcs):,} cells", flush=True)
        model = UMAP(
            n_neighbors=20,
            min_dist=0.25,
            n_epochs=epochs,
            random_state=SEED,
            transform_seed=SEED,
            n_jobs=1,
        ).fit(training_pcs)

    projections = []
    start = 0
    for section in sections:
        end = start + len(section.training)
        projections.append(
            (section.path, section.rows, section.training, model.embedding_[start:end])
        )
        start = end

    # Section projections are independent once the shared model is fitted.
    if workers == 1:
        embeddings = project_yearbook_sections(pca, model, projections, batch_size)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [
                pool.submit(
                    project_yearbook_sections,
                    pca,
                    model,
                    projections[i::workers],
                    batch_size,
                )
                for i in range(workers)
            ]
            embeddings = [result for job in jobs for result in job.result()]
        section_order = [
            i
            for worker in range(workers)
            for i in range(worker, len(sections), workers)
        ]
        embeddings = [embeddings[i] for i in np.argsort(section_order)]

    tables: list[pa.Table] = []
    for section_index, (section, embedding) in enumerate(
        zip(sections, embeddings, strict=True)
    ):
        count = len(section.cells)
        table = cell_table(section.cells, embedding)
        table = table.append_column(
            "section", pa.repeat(pa.scalar(section.number, pa.uint8()), count)
        )
        tables.append(
            table.append_column(
                "sectionIndex",
                pa.repeat(pa.scalar(section_index, pa.uint8()), count),
            )
        )

    # Build one categorical vocabulary per field for the whole Arrow stream.
    points = pa.concat_tables(tables).combine_chunks()
    table = add_annotations(points.drop(["section", "sectionIndex"]), cells, regions)
    table = table.append_column("section", points["section"])
    table = table.append_column("sectionIndex", points["sectionIndex"])
    if draw_rank_seed is not None:
        # Invert the global shuffle so the file can keep its grouped row order.
        positions = np.random.default_rng(draw_rank_seed).permutation(table.num_rows)
        draw_ranks = np.empty(table.num_rows, dtype=np.uint32)
        draw_ranks[positions] = np.arange(1, table.num_rows + 1, dtype=np.uint32)
        table = table.append_column("drawRank", pa.array(draw_ranks, type=pa.uint32()))
    write_arrow(output, table)
    print(f"Wrote {table.num_rows:,} cells across {len(sections)} sections", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--yearbook",
        dest="yearbook",
        action="store_const",
        const="yearbook",
        help="Build the nine-section yearbook dataset",
    )
    mode.add_argument(
        "--full-yearbook",
        dest="yearbook",
        action="store_const",
        const="fullYearbook",
        help="Build the full-brain yearbook dataset",
    )
    mode.add_argument(
        "--verify",
        action="store_true",
        help="Verify existing Arrow files against provenance",
    )
    args = parser.parse_args()
    provenance = json.loads((RECIPE / "provenance.json").read_text(encoding="utf-8"))
    if args.verify:
        verify_outputs(provenance["outputs"])
        return

    sources = {source["kind"]: source for source in provenance["sources"]}
    if args.yearbook:
        settings = provenance["parameters"][args.yearbook]
        by_filename = {source["filename"]: source for source in provenance["sources"]}
        prepare_yearbook(
            sources,
            [
                by_filename[f"C57BL6J-638850.{number:02}-log2.h5ad"]
                for number in settings["sections"]
            ],
            settings["trainingCellsPerSection"],
            settings["umapEpochs"],
            settings["transformBatchSize"],
            RECIPE / settings.get("output", "output/section-yearbook-cells.arrow.gz"),
            settings.get("projectionWorkers", 1),
            settings.get("drawRankSeed"),
        )
    else:
        prepare_section(sources)


if __name__ == "__main__":
    main()
