#!/usr/bin/env bash
# Run with: wsl -d Ubuntu -- bash /mnt/e/生物信息学/Script/launchers/install_peptide_structure_wsl.sh
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
ENV_DIR="$ROOT/peptide_envs/structure-py311"
ASSETS="$ROOT/小肽设计资源包"
export PIP_CACHE_DIR="$ROOT/peptide_envs/cache/pip-linux"
export TMPDIR="$ROOT/peptide_envs/cache/tmp-linux"
export HF_HOME="$ROOT/peptide_envs/cache/huggingface"
export TORCH_HOME="$ROOT/peptide_envs/cache/torch"
export PYTHONPYCACHEPREFIX="$ROOT/peptide_envs/cache/pycache-linux"
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_DATASETS_OFFLINE=1
mkdir -p "$ENV_DIR" "$TMPDIR" "$PIP_CACHE_DIR"
if [[ ! -x "$ENV_DIR/python/bin/python3.11" ]]; then
  tar -xzf "$ASSETS/installers/cpython-3.11.16+20260924-x86_64-unknown-linux-gnu-install_only_stripped.tar.gz" -C "$ENV_DIR"
fi
PY="$ENV_DIR/python/bin/python3.11"
"$PY" -m pip install --no-compile --no-index --find-links "$ASSETS/installers/wheels-structure-linux-py311" -r "$ROOT/Script/environments/peptide_structure_linux_requirements.txt"
"$PY" -m pip check
"$PY" -m pip freeze > "$ENV_DIR/installed_lock.txt"
