"""The optional shell shortcut must keep the active Python and the job directory."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


@pytest.mark.parametrize("shell", ["bash", "zsh"])
def test_source_and_run_from_job_directory(tmp_path, shell):
    executable = shutil.which(shell)
    if not executable:
        pytest.skip(f"{shell} unavailable")
    root = Path(__file__).resolve().parents[1]
    job = tmp_path / "job with spaces"
    job.mkdir()
    (job / "examples").mkdir()
    shutil.copy(root / "examples/double_demo.csv", job / "examples")
    shutil.copy(root / "controls/double_symmetric_l1_full.json", job / "total.json")
    test_script = tmp_path / "check.sh"
    test_script.write_text('''set -eu
source "$1/scripts/enable_assembly.sh"
cd "$2"
python run_assembly_from_control.py total.json --validate-only
python -c 'import sys; print(sys.executable)'
cd ..
python run_assembly_from_control.py --help
printf '%s\\n' 'print("local file")' > run_assembly_from_control.py
python run_assembly_from_control.py
molassembly_disable
python -c 'import sys; print(sys.executable)'
''')
    env = {**os.environ, "PATH": str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]}
    result = subprocess.run([executable, str(test_script), str(root), str(job)],
                            env=env, cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert str(job / "total.json") in result.stdout and "local file" in result.stdout
    assert result.stdout.count(sys.executable) == 2
    assert not (job / "runs").exists()
