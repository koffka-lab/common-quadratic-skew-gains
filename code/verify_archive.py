"""Verify the exact supplied revision before regenerating its outputs."""
from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parents[1]
manifest = json.loads((root / 'REVISION_MANIFEST.json').read_text())
failures = []
for name, expected in manifest['files'].items():
    path = root / name
    if not path.is_file():
        failures.append({'path': name, 'reason': 'missing'})
    elif hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        failures.append({'path': name, 'reason': 'checksum mismatch'})
print(json.dumps({'revision': manifest['revision'],
                  'checked_files': len(manifest['files']),
                  'failures': failures}, indent=2))
raise SystemExit(bool(failures))
