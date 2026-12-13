"""Stage-based checkpoint manager with output integrity and SHA-256 checks for interrupted cloud runs."""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest streaming 1 MB blocks."""
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


class CheckpointManager:
    """Manages stage completion records so free Colab/Kaggle runtimes can resume safely."""

    def __init__(self, checkpoint_dir: Path, *, random_seed: int = 42) -> None:
        self.checkpoint_dir = Path(checkpoint_dir)
        self.checkpoint_dir.mkdir(parents=True, exist_ok=True)
        self.random_seed = random_seed
        self.index_path = self.checkpoint_dir / "phase4_checkpoints.json"

    def load_all(self) -> dict[str, Any]:
        if not self.index_path.exists() or self.index_path.stat().st_size == 0:
            return {"random_seed": self.random_seed, "stages": {}}
        try:
            return json.loads(self.index_path.read_text(encoding="utf-8"))
        except Exception:
            return {"random_seed": self.random_seed, "stages": {}}

    def _write_all(self, payload: dict[str, Any]) -> None:
        tmp = self.index_path.with_suffix(".json.part")
        tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        tmp.replace(self.index_path)

    def save_stage(
        self,
        stage_id: str,
        *,
        status: str,
        outputs: list[Path] | None = None,
        config_snapshot: dict[str, Any] | None = None,
        provenance: dict[str, Any] | None = None,
        notes: str = "",
    ) -> dict[str, Any]:
        """Persist completion state, output hashes, config, and provenance atomically."""
        output_records: list[dict[str, Any]] = []
        for path in outputs or []:
            p = Path(path)
            if p.exists() and p.is_file():
                output_records.append(
                    {
                        "path": str(p),
                        "size_bytes": p.stat().st_size,
                        "sha256": sha256_file(p),
                    }
                )
            else:
                output_records.append({"path": str(p), "missing": True})

        entry = {
            "stage_id": stage_id,
            "status": status,
            "updated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "random_seed": self.random_seed,
            "outputs": output_records,
            "config_snapshot": config_snapshot or {},
            "provenance": provenance or {},
            "notes": notes,
        }
        state = self.load_all()
        state.setdefault("stages", {})[stage_id] = entry
        state["updated_at_utc"] = entry["updated_at_utc"]
        self._write_all(state)
        return entry

    def is_stage_valid(self, stage_id: str, *, verify_checksums: bool = True) -> bool:
        """Return True only if checkpoint completed AND all recorded outputs pass existence/SHA-256 verification."""
        state = self.load_all()
        entry = state.get("stages", {}).get(stage_id)
        if not entry or entry.get("status") != "completed":
            return False
        outputs = entry.get("outputs") or []
        if not outputs:
            return True
        for item in outputs:
            if item.get("missing"):
                return False
            p = Path(item["path"])
            if not p.exists() or p.stat().st_size == 0:
                return False
            if verify_checksums and item.get("sha256"):
                if sha256_file(p) != item["sha256"]:
                    return False
        return True
