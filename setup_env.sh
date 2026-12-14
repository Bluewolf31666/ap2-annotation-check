#!/bin/bash
# Creates the conda environment from environment.yml (needs micromamba, mamba or conda on PATH).
set -e
cd "$(dirname "$0")"
for m in micromamba mamba conda; do
  command -v $m >/dev/null && { $m env create -y -f environment.yml 2>/dev/null || $m create -y -f environment.yml; exit; }
done
echo "install micromamba first: https://mamba.readthedocs.io" >&2; exit 1
