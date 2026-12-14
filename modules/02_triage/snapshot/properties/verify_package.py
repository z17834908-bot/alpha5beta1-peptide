from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parent
manifest = json.loads((root/'SOURCE_MANIFEST.json').read_text(encoding='utf-8'))
for row in manifest['files']:
    path = (root/row['path']).resolve()
    if root not in path.parents:
        raise ValueError('Manifest path outside package')
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != row['sha256']:
        raise ValueError(f"Missing or changed file: {row['path']}")
print(f"Verified {len(manifest['files'])} files by SHA-256")
