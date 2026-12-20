# MolAssembly 0.3

用 JSON 控制文件从片段 CSV 构建分子，按位点、键级和左右臂规则枚举，生成三维结构，保留每步装配记录并导出 CSV 和 SDF。基于 [YuyiZhu/Mol_Assemble](https://github.com/YuyiZhu/Mol_Assemble) 的 [43c7b58](https://github.com/YuyiZhu/Mol_Assemble/commit/43c7b58927ebadc04772df3a4c1f7a497f5f676f) 继续开发，保留原项目的 [MIT 许可](LICENSE)。

[分子组合流程图与逐步参数](docs/08_workflow.md) · [控制文件指南](controls/README.md) · [完整参数手册](controls/parameters.md) · [参数路径 CSV](controls/parameters.csv) · [离线搜索版 HTML](controls/parameters.html) · [数据库结构与表关系](docs/07_database.md)

控制文件按阶段分区。使用 `ingest` 导入片段，用 `auto_core` 或 `manual_core` 构建核心，再由 `assembly` 拓展双臂、`final` 筛选终产物、`output` 导出。各段独立使用默认值。旧控制文件请查看[迁移说明](controls/README.md#从旧控制文件迁移)。

## 在任意任务目录运行

参见[已有 Conda 环境和 32 核集群](docs/09_conda.md)。激活环境后，从 Bash 或 Zsh 加载一次快捷方式。当前目录放自己的 `total.json` 和输入文件。入口始终使用项目的 [scripts/run_assembly_from_control.py](scripts/run_assembly_from_control.py)，无需安装项目。

```bash
source "$HOME/mol_assemble_codex/scripts/enable_assembly.sh"
python run_assembly_from_control.py total.json --validate-only
python run_assembly_from_control.py total.json
```

可选的 [32 核模板](controls/total.json) 用 GFN2-xTB 优化核心，接臂时用 GFN-FF，需要可用的 `xtb` 命令。输入为任务目录里的 `fragments_dedupe.csv`。终产物并行度由 `final.workers` 独立控制，任务包大小上限由 `final.chunk_size` 指定。

## 运行一个完整示例

在已有的 Conda 环境中运行。项目需要 Python 3.11+、NumPy ≥ 1.26 和 RDKit ≥ 2025.9.3。下面的示例使用随仓库提供的 5 个片段和 RDKit 力场，无需 xTB。

```bash
conda activate 你的环境名
git clone https://github.com/YuyiZhu/mol_assemble_codex.git "$HOME/mol_assemble_codex"
cd "$HOME/mol_assemble_codex"
python -c 'import sys, rdkit, numpy; print(sys.version, rdkit.__version__, numpy.__version__)'
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --validate-only
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --quiet
python scripts/audit_double_l1.py controls/double_symmetric_l1.json > runs/double_demo/audit.json
```

`--validate-only` 只读检查控制字段、路径冲突、CSV 表头与部分规则。片段三维构建、位点资格和可组合性在正式运行时判断。`--quiet` 省略逐个产物的打印。相对路径从**运行命令的当前目录**解析。

[全双键对称一层控制文件](controls/double_symmetric_l1.json) 生成 `A=B=B=A`。中间两个 B 是同一核心片段的两份副本，两端 A 也是同一片段的两份副本。A 和 B 可以相同。

需要逐项调整时，使用 [带中文说明的完整控制文件](controls/double_symmetric_l1_full.json)。它沿用上面的组装规则，另将结果和 PNG 预览写到 `runs/double_demo_full/`。见 [完整示例的运行命令](controls/README.md#使用完整控制文件)。

如需分别优化 E、Z 核心，可运行 [GFN2-xTB 示例](controls/double_core_ez_xtb.json)。自动核心先做结构去重，分别枚举并筛选立体异构体，再确定开放位点。拓展后仍会枚举新出现的 E/Z。详见 [两阶段枚举与结果核对](controls/README.md#核心与终产物的两阶段枚举)。

| 设置 | 含义 |
|---|---|
| `auto_core.workers = 2` | 最多用 2 个进程构建核心、优化各个 E/Z 构型并筛选开放位点。省略时串行，填 0 自动选择，自动模式最多 8 个进程 |
| `auto_core.types = ["double"]` | 只选择双片段核心 |
| `auto_core.join_bond_type = 2` | 两个核心单元之间建双键 |
| `auto_core.open_bond_type = 2` 和 `opposite_units = true` | 在两半核心上分别开放一个能成双键的位点 |
| `auto_core.dedupe_site_pairs = true` | 在每个核心构型内只拓展不等价的位点对。E、Z 分开保留 |
| `auto_core.prefer_c2 = true` | 在等价位点对中优先选择核心半转拟合误差小的代表 |
| `assembly.layers = 1` 和 `symmetric = true` | 左右各接一层，使用相同的接入模板 |
| `assembly.splice.bond_type = 2` | 两侧新键也必须为双键 |
| `final.verify_3d_c2 = true` | 在整图对称检查之后，要求最终重原子的 180° 旋转 RMSD 不超过 0.5 Å |

**换成自己的 CSV** 时先复制示例 JSON，再修改 `input_csv`、`ingest.id_col`、`ingest.smiles_col` 和全部输出路径。没有稳定 ID 列就删除 `id_col`。请为不同的数据集使用独立目录。`fragments: "input"` 只使用本次输入中的片段。详细规则、筛选和其他例子见 [控制文件指南](controls/README.md)。

## 查看结果

查阅 [数据库字段字典](docs/database_fields.csv) 或 [只读 SQL 示例](docs/07_database.md#queries)，可以从导出的 `product_id` 回溯核心和两臂。统计终产物记录时请筛选 `products.kind='product'`，跨运行统计至少一次入选的独立结构时请在 `molecules` 中筛选 `accepted_records > 0`。

| 示例输出 | 内容 |
|---|---|
| `runs/double_demo/products.csv` | 每个入选结构一行，含核心、端基、键级、分子身份、评级、警告、对称性和连接原子编号 |
| `runs/double_demo/products.sdf` | 与 CSV 顺序一致的三维结构，保留显式氢，采用最终评分坐标 |
| `runs/double_demo/summary.json` | 片段导入、每个核心的统计、装配回放、合并前后计数 |
| `runs/double_demo/audit.json` | 独立核验结果。程序从 SDF 断开 3 条新键，核对 4 个片段，重新计算身份并通过配对原子的中点拟合 C2 轴 |
| `runs/double_demo/fragments.db` 与 `products.db` | SQLite 片段库和产物库。后者保留运行、核心、中间态、终产物及候选构象 |

`pass` 表示通过本次结构筛选，`warn` 表示保留但有警告，`reject` 不计入最终产物。阅读 `flags` 和 `junctions_json` 可定位原因。`verification_ok` 表示可按来源重建选中分子，不能据此判断反应能否发生。导出里的原子编号从 0 开始，按**含显式氢**的 SDF 顺序。

## 主要变化

- **位点与键级**。片段导入、手工指定、核心拼接和延伸共用有效氢规则。保留有序的接入与延伸位置，提前合并对称等价任务。可指定每层片段角色、SMARTS、键级及共轭约束。
- **三维与立体化学**。双键采用平面初始构型，枚举可指定且尚未定义的非环 E/Z，记录相对取向供回放。每个连接都保留最终原子编号。松弛后重新计算所有连接、碰撞和质量指标，记录力场或 xTB 收敛情况。
- **对称性**。每一层同时检查两臂和继续生长的位点能否互换。终产物在 E/Z 赋值和可选松弛后再检查。三维 C2 检查拟合固定旋转角 180° 的轴，最多比较 64 个保留核心且交换两臂的二阶重原子映射。
- **搜索和保存**。分层轮转安排候选，分别限制拼接次数、中间态与入选产物数量。同一批的等价构象按评级和几何指标择优。允许不同运行保留不同构象，拒绝记录不会挡住再次评估。合并导出前逐条回放核验。
- **更多拓扑**。可显式指定分支、闭环、芳环共边稠合，以及用带映射的 SMARTS 指定保留原子和离去基。示例见 [星形](controls/star.json)、[闭环](controls/closure.json)、[稠合](controls/fusion.json)、[模板连接](controls/motif.json) 和 [不同端基的双臂](controls/donor_pi_acceptor.json)。

## 范围与复现

本工具按结构规则生成候选。共轭指标、几何阈值、SA Score、PAINS 和 Brenk 用于初筛。力场局部极小值与近似 C2 均依赖构象。该流程无法证明全局最低能量、热力学稳定性或合成可行性。E/Z 枚举不包含自由手性中心的全枚举。

使用旧数据库前建议备份。首次以写入模式打开时会升级到 schema 3。`clean: true` 会在运行前清除目标产物库及其 WAL 文件。新示例默认保留数据库，重新运行会写入新 run，并更新同名导出文件。历史接口和早期基准见 [上游 0.2 文档](README.v0.2.md)，当前行为以本页和 [控制文件指南](controls/README.md) 为准。

```bash
python -m pytest -q -o addopts=''
python -m ruff check src scripts tests
```
