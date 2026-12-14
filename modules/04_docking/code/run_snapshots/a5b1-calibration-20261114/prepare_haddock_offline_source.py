"""Change only the packaging download URL to a verified local official asset."""
import difflib
import hashlib
import json
from pathlib import Path
import tarfile

root = Path(__file__).resolve().parent
source = root/'haddock3_source_verified.tar.gz'
asset = root/'haddock-restraints-v0.10.0-x86_64-unknown-linux-musl.tar.gz'
assert hashlib.sha256(source.read_bytes()).hexdigest() == '2edf1f7efef5d9d76217f0c378c14781461a5f729c56ad4b91b1926f0d15421c'
asset_hash = hashlib.sha256(asset.read_bytes()).hexdigest()
release = json.loads((root/'haddock_restraints_release.json').read_text(encoding='utf-8-sig'))
official = next(row for row in release['assets'] if row['name'] == asset.name)
if official.get('digest'):
    assert official['digest'] == 'sha256:'+asset_hash
assert official['size'] == asset.stat().st_size
output = root/'haddock3_offline_build'
output.mkdir(exist_ok=False)
with tarfile.open(source) as archive:
    archive.extractall(output, filter='data')
package = output/'haddock3-2026.10.1'
setup = package/'setup.py'
original = setup.read_text(encoding='utf-8')
needle = '    "x86_64-linux": f"{BASE_GITHUB_URL}/haddock-restraints-v{HADDOCK_RESTRAINTS_VERSION}-x86_64-unknown-linux-musl.tar.gz",'
assert original.count(needle) == 1
updated = original.replace(needle, '    "x86_64-linux": '+repr(asset.resolve().as_uri())+',')
(root/'haddock_setup_original.py').write_text(original, encoding='utf-8')
setup.write_text(updated, encoding='utf-8')
(root/'haddock_download_transport.patch').write_text(''.join(difflib.unified_diff(original.splitlines(keepends=True), updated.splitlines(keepends=True), fromfile='setup.py.original', tofile='setup.py.local-download')), encoding='utf-8')
manifest = {'upstream_version': '2026.10.1', 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
            'official_asset_url': official['browser_download_url'], 'asset_sha256': asset_hash,
            'publisher_asset_digest_matched': bool(official.get('digest')),
            'setup_original_sha256': hashlib.sha256(original.encode()).hexdigest(),
            'setup_patched_sha256': hashlib.sha256(updated.encode()).hexdigest(),
            'change': 'One Linux build asset URL points to the identical verified local release archive.',
            'runtime_algorithm_source_changed': False,
            'package_source': str(package)}
(root/'haddock_build_transport.json').write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
print(json.dumps(manifest))
