#!/usr/bin/env bash
# Rebuild the clawbio-lab environment on Linux x86_64.
# Creates .venv (ClawBio 0.7.1) and tools/gwas-env (PLINK2 + REGENIE),
# and restores the GWAS demo genotype files that the pip package omits.
set -euo pipefail
cd "$(dirname "$0")"

python3 -m venv .venv
.venv/bin/pip install -r env/requirements.lock.txt

mkdir -p tools/bin
curl -sSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.9.0-0.tar.bz2 \
  | tar -xj -C tools bin/micromamba
export MAMBA_ROOT_PREFIX="$PWD/tools/mamba"
tools/bin/micromamba create -y -p "$PWD/tools/gwas-env" --file env/gwas-env.explicit.txt

DEMO="$(.venv/bin/python -c 'import clawbio,os;print(os.path.dirname(clawbio.__file__))')/skills/gwas-pipeline/example_data"
for f in example.bed example.bim example.fam example.bgen example.bgen.bgi; do
  [ -f "$DEMO/$f" ] || curl -sSfL -o "$DEMO/$f" \
    "https://raw.githubusercontent.com/rgcgithub/regenie/master/example/$f"
done
(cd "$DEMO" && sha256sum -c "$OLDPWD/env/regenie_example.sha256")

echo "Done. Before running ClawBio:"
echo "  source .venv/bin/activate && export PATH=\"$PWD/tools/gwas-env/bin:\$PATH\""
