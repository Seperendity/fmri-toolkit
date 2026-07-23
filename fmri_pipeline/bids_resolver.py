"""Resolve BIDS files by entities rather than fixed filename concatenation."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Union


ENTITY_RE = re.compile(r"(?:^|_)(sub|ses|task|acq|run|echo|space|desc)-([^_]+)")


@dataclass(frozen=True)
class BidsFile:
    path: Path
    entities: Dict[str, str]
    suffix: str


def parse_bids_file(path: Union[Path, str]) -> BidsFile:
    item = Path(path)
    name = item.name
    stem = name[:-7] if name.endswith(".nii.gz") else item.stem
    entities = {key: value for key, value in ENTITY_RE.findall(stem)}
    suffix = stem.split("_")[-1]
    return BidsFile(item, entities, suffix)


class BidsResolver:
    def __init__(self, root: Union[Path, str]):
        self.root = Path(root).expanduser().resolve()

    def query(
        self,
        *,
        subject: Optional[str] = None,
        session: Optional[str] = None,
        datatype: Optional[str] = None,
        suffix: Optional[str] = None,
        task: Optional[str] = None,
        run: Optional[str] = None,
        extension: str = ".nii.gz",
    ) -> List[Path]:
        base = self.root
        if subject:
            base = base / f"sub-{subject.removeprefix('sub-')}"
        if session:
            base = base / f"ses-{session.removeprefix('ses-')}"
        if datatype:
            base = base / datatype
        if not base.exists():
            return []
        matches: List[Path] = []
        for path in base.rglob(f"*{extension}"):
            parsed = parse_bids_file(path)
            if suffix and parsed.suffix != suffix:
                continue
            expected = {
                "sub": subject.removeprefix("sub-") if subject else None,
                "ses": session.removeprefix("ses-") if session else None,
                "task": task,
                "run": run.removeprefix("run-") if run else None,
            }
            if any(
                value is not None and parsed.entities.get(key) != value
                for key, value in expected.items()
            ):
                continue
            matches.append(path)
        return sorted(matches)

    def one(self, **entities: str) -> Path:
        matches = self.query(**entities)
        if len(matches) != 1:
            raise FileNotFoundError(
                f"expected exactly one BIDS file for {entities}, found {len(matches)}"
            )
        return matches[0]
