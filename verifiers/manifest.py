"""Refresh SHA256SUMS in a clean release tree after changing its contents."""
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent.parent
manifest = root / "SHA256SUMS"
rows = []
for path in sorted(root.rglob("*")):
    rel = path.relative_to(root)
    if ".git" in rel.parts or path == manifest:
        continue
    if path.is_symlink() or rel.name in {".venv", "__pycache__", ".DS_Store"}:
        raise SystemExit(f"Remove local files before making the manifest: {rel}")
    if not path.is_file():
        continue
    if path.stat().st_size >= 50_000_000:
        raise SystemExit(f"File exceeds release size limit: {rel}")
    if any(c in str(rel) for c in "\r\n\\"):
        raise SystemExit(f"Unsupported filename: {rel!r}")
    rows.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {rel.as_posix()}\n")
manifest.write_text("".join(rows), encoding="utf-8")
print(f"Recorded {len(rows)} files.")
