"""Download exact source objects and validate new and cached files alike."""

import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
META = json.loads((ROOT / "provenance.json").read_text(encoding="utf-8"))
DATA = ROOT / "download"


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(source: dict[str, Any], *, current_labels: bool = False) -> None:
    url = source["url"]
    path = DATA / source.get("file", url.rsplit("/", 1)[1])
    path.parent.mkdir(exist_ok=True, parents=True)
    target = path if path.exists() else path.with_name(path.name + ".part")
    if target != path:
        flags = []
        if "range" in source:
            start, end = source["range"]
            flags = [
                "--range",
                f"{start}-{end}",
                "--max-filesize",
                str(end - start + 1),
            ]
        print("Downloading", path.name, flush=True)
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "--connect-timeout",
                "30",
                *flags,
                "-o",
                target,
                url,
            ],
            check=True,
        )
    actual = digest(target)
    if actual != source["sha256"]:
        # Only these two live NCBI files affect labels alone. Never relax a
        # study, gene model, LD partition or coordinate check for a preview.
        label = path.name in {"gene2pubmed.gz", "Oryza_sativa.gene_info.gz"}
        if not (label and current_labels):
            hint = " For a local label update, see --current-labels." if label else ""
            raise ValueError(f"Unexpected SHA-256 for {path.name}: {actual}.{hint}")
        print(f"Local preview using {path.name} SHA-256 {actual}", flush=True)
    if target != path:
        target.replace(path)


def encode(obj: Any) -> bytes:
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode()
