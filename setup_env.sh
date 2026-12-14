#!/bin/bash
# Creates the 'ap2check' environment from environment.yml. Uses micromamba, mamba or conda if one is on PATH,
# otherwise downloads micromamba (Linux x86-64) into ./bin.
set -e
cd "$(dirname "$0")"
M=$(command -v micromamba || command -v mamba || command -v conda || true)
if [ -z "$M" ]; then
  mkdir -p bin
  curl -sSL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o bin/micromamba
  chmod +x bin/micromamba; M=$PWD/bin/micromamba
fi
case $M in *micromamba) $M env create -y -f environment.yml ;; *) $M env create -f environment.yml ;; esac
echo "done. activate with: $(basename $M) activate ap2check   (micromamba users may need: eval \"\$($M shell hook -s bash)\")"
