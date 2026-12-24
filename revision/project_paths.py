"""Resolve data paths and executables for the revision scripts."""

import os
from pathlib import Path


def project_root() -> Path:
    """Resolve the external directory containing analysis inputs and outputs."""
    configured = os.environ.get("SHEEP_GOAT_PROJECT")
    if configured:
        return Path(configured).expanduser().resolve()
    raise RuntimeError("Set SHEEP_GOAT_PROJECT to a separate analysis directory")


def tool(name: str) -> str:
    """Use an explicit executable override or resolve the name on PATH."""
    return os.environ.get(name.upper()) or name


def matplotlib_cache() -> None:
    os.environ.setdefault("MPLCONFIGDIR", str(project_root() / ".matplotlib"))


def sample_counts(path, expected):
    """Check exclusive sample membership and count each group directly."""
    from collections import Counter
    counts, seen = Counter(), set()
    with path.open() as stream:
        for line in stream:
            sample, group = line.split()
            if sample in seen or group not in expected:
                raise ValueError(f"Duplicate sample or unknown group in {path.name}")
            seen.add(sample)
            counts[group] += 1
    if set(counts) != set(expected):
        raise ValueError(f"Missing groups in {path.name}")
    return counts
