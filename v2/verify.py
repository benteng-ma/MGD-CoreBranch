"""Verify the distributed v2 files from any working directory, without extra dependencies."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
items = (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
bad = []
for line in items:
    expected, name = line.split("  ", 1)
    path = root / name
    if not path.is_file() or sha256(path.read_bytes()).hexdigest() != expected:
        bad.append(name)
if bad:
    raise SystemExit("Missing or changed files\n" + "\n".join(bad))
print(f"Verified {len(items)} files.")
