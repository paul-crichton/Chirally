export MLIP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TORCHANI_NO_WARN_EXTENSIONS=1
export TORCHANI_DATA_DIR=$MLIP/cache/torchani
export HF_HOME=$MLIP/cache/hf
export TORCH_HOME=$MLIP/cache/torch
export XDG_CACHE_HOME=$MLIP/cache/xdg
export PIP_NO_CACHE_DIR=1
