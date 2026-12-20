# 在已有 Conda 环境中从任意目录运行

以下示例使用 Bash 或 Zsh，项目放在 `$HOME/mol_assemble_codex`，任务目录自行选择。Python 入口为 [scripts/run_assembly_from_control.py](../scripts/run_assembly_from_control.py)。脚本从所在仓库加载源码，不需要安装项目包。

## 每台机器准备一次

```bash
conda activate 你的环境名
git clone https://github.com/YuyiZhu/mol_assemble_codex.git "$HOME/mol_assemble_codex"
python -c 'import sys, rdkit, numpy; print(sys.executable, sys.version, rdkit.__version__, numpy.__version__)'
xtb --version
```

已经克隆过的仓库可用 `git -C "$HOME/mol_assemble_codex" pull --ff-only` 更新。离线机器可直接复制完整仓库，至少保留 `scripts/` 和 `src/` 的相对位置，另带上需要的控制文件和输入数据。

需要 Python 3.11 或更高版本、NumPy ≥ 1.26、RDKit ≥ 2025.9.3。启用 xTB 时需要可执行的 `xtb`，也可以在对应阶段用 `xtb_bin` 指定绝对路径。依赖已满足时跳过安装。若缺少依赖，只补缺少的包，确认 Conda 提示的变更后再安装。

```bash
conda install -c conda-forge 'numpy>=1.26' 'rdkit>=2025.9.3' xtb
```

软件包信息见 [RDKit](https://anaconda.org/conda-forge/rdkit) 和 [xTB](https://anaconda.org/conda-forge/xtb)。可以先运行仓库自带的力场示例，无需 xTB。

```bash
cd "$HOME/mol_assemble_codex"
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --quiet
python scripts/audit_double_l1.py controls/double_symmetric_l1.json
```

## 在自己的任务目录运行

每个终端先激活环境、加载快捷方式。下列命令逐行执行。若希望新终端自动启用，可将 `source` 这一行放到 `~/.bashrc` 或 `~/.zshrc`。

```bash
conda activate 你的环境名
source "$HOME/mol_assemble_codex/scripts/enable_assembly.sh"
cd /path/to/job
python run_assembly_from_control.py total.json --validate-only
python run_assembly_from_control.py total.json
```

[快捷脚本](../scripts/enable_assembly.sh) 在当前 shell 定义一个可撤销的 `python` 别名。仅在首个参数恰为 `run_assembly_from_control.py` 且当前目录没有同名文件时，它才转到仓库的入口。其他命令继续用当前环境的 Python。已有同名别名或函数时会停止启用。运行 `molassembly_disable` 恢复原状。

在没有加载快捷方式的脚本或终端中，可用 `python "$HOME/mol_assemble_codex/scripts/run_assembly_from_control.py" total.json`。仅将 `scripts/` 加入 PATH 不能让 Python 搜索脚本文件名。

**所有相对路径按执行命令时的当前目录解析。** 建议每批任务各建一个目录，里面放 `total.json`、CSV 和该批次的输出。只把控制文件改成绝对路径不会改变 CSV 的解析目录。首次使用模板时，在包含 `fragments_dedupe.csv` 的任务目录执行下列命令。已存在的控制文件会保留。

```bash
cp -n "$HOME/mol_assemble_codex/controls/total.json" ./total.json
```

[total.json](../controls/total.json) 读取 `smiles` 列，自动生成片段编号。需要保留输入编号时将 `ingest.id_col` 设为实际列名。模板依次使用 MMFF 预处理、GFN2-xTB 核心优化、GFN-FF 双臂拼接优化，以及终产物 E/Z 枚举、力场松弛和三维 C2 复核。最终数据位于 `runs/total/`。默认保留数据库，复跑会追加记录并更新导出文件。

## 单节点 32 核

激活环境后在任务目录提交。计算节点须能读到仓库、Conda 环境和输入文件。脚本沿用提交时的 `CONDA_PREFIX` 和工作目录。集群要求分区、内存、时限或账号时，请按当地规则补充对应的提交选项。

```bash
export MOLASSEMBLY_ROOT="$HOME/mol_assemble_codex"
sbatch "$MOLASSEMBLY_ROOT/scripts/run_assembly_32.slurm" total.json
```

[提交脚本](../scripts/run_assembly_32.slurm) 启动一个 Python 主程序。模板按顺序用 32 个进程导入和准备核心，再同时运行最多 16 个拓展任务。每个任务接臂用 2 个线程，终产物评估用 2 个进程。两步交替进行。若并发任务较少，可降低 `parallel_runs` 并增大各运行内部的并行度。任务很小时，启用多进程的开销可能超过节省的时间。

提交脚本中已经设置以下单线程环境变量。直接从终端执行时也建议先设置，避免多个 xTB 同时申请大量线程。详见 [xTB 并行设置](https://xtb-docs.readthedocs.io/en/latest/setup.html#parallelisation)。

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1
```

运行后检查 `runs/total/summary.json` 中的 `verification_errors` 和每次运行的 `stats`。对于此模板的全双键、对称一层产物，还可用 `python "$HOME/mol_assemble_codex/scripts/audit_double_l1.py" total.json` 独立核验。
