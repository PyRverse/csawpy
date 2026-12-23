import hashlib
import json
from pathlib import Path

import pytest


@pytest.mark.parametrize("folder", ["reference", "reference/bam"])
def test_reference_integrity(folder):
    root = Path(__file__).parents[1] / folder
    expected = json.loads((root / "manifest.json").read_text())
    for name, digest in expected.items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name
