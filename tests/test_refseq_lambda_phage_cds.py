"""The CDS conversion preserves genomic direction and half-open coordinates."""

import importlib.util
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "recipes/refseq-lambda-phage-cds/scripts/prepare.py"
)
spec = importlib.util.spec_from_file_location("lambda_cds", SCRIPT)
assert spec and spec.loader
recipe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(recipe)

# A synthetic record isolates coordinate conversion and wrapped qualifiers.
SOURCE = """LOCUS       NC_001416              48502 bp
VERSION     NC_001416.1
FEATURES             Location/Qualifiers
     CDS             complement(100..150)
                     /locus_tag="reverse"
                     /protein_id="protein-reverse"
                     /product="minor tail
                     protein"
     CDS             11..20
                     /gene="forward"
                     /locus_tag="forward"
                     /protein_id="protein-forward"
                     /product="forward protein"
ORIGIN
//
"""


def test_cds_coordinates_strand_and_qualifiers() -> None:
    rows = recipe.parse_cds(SOURCE)
    assert [(row["start"], row["end"], row["strand"]) for row in rows] == [
        (10, 20, "+"),
        (99, 150, "-"),
    ]
    assert rows[1]["chrom"] == "NC_001416.1"
    assert rows[1]["gene"] == ""
    assert rows[1]["product"] == "minor tail protein"


@pytest.mark.parametrize("location", ["join(100..120,140..150)", "<100..150"])
def test_unsupported_locations_are_not_silently_flattened(location: str) -> None:
    source = SOURCE.replace("complement(100..150)", location)
    with pytest.raises(ValueError, match="Unsupported CDS location"):
        recipe.parse_cds(source)
