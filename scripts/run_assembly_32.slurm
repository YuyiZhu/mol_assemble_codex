#!/bin/bash
#SBATCH --job-name=mol_assembly
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --output=mol_assembly_%j.log
set -euo pipefail

# Submit from the job directory after activating the Conda environment.
repo="${MOLASSEMBLY_ROOT:-$HOME/mol_assemble_codex}"
python_bin="${CONDA_PREFIX:?请先激活已有的 Conda 环境}/bin/python"
control="${1:-total.json}"
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1
exec "$python_bin" -u "$repo/scripts/run_assembly_from_control.py" "$control" --quiet
