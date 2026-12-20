# JSON 控制文件指南

[分子组合流程图](../docs/08_workflow.md) 按执行顺序说明各步的参数、判断条件和输出。

查找某个字段的默认值、取值范围或互斥条件，请看 [完整参数手册](parameters.md)。可直接跳转到 [自动选择核心](parameters.md#p3)、[手动指定核心和开放位点](parameters.md#p5)、[分层规则](parameters.md#p8) 和 [评分与松弛](parameters.md#p12)。也可以下载 [完整字段路径 CSV](parameters.csv) 或在浏览器中打开下载后的 [离线搜索版 HTML](parameters.html)。

以下示例从项目根目录执行。也可[在任务目录用已有的 Conda 环境运行](../docs/09_conda.md)。控制文件可以放在任意位置。JSON 中的相对路径相对于**当前工作目录**，路径中有空格时在 shell 中加引号。

```bash
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --validate-only
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --quiet
```

[32 核模板 total.json](total.json) 读取当前目录下的 `fragments_dedupe.csv`。下表中的示例自带 CSV。使用自己的数据时建议将输入和输出放在独立任务目录。

| 控制文件 | 任务 |
|---|---|
| [double_symmetric_l1.json](double_symmetric_l1.json) | 两个相同核心单元，三处新键全为双键，左右各一层，合并并核验 |
| [double_symmetric_l1_full.json](double_symmetric_l1_full.json) | 同一任务的完整配置，展开导入、几何、评分、过滤和导出设置，含中文说明及 PNG 预览 |
| [double_core_ez_xtb.json](double_core_ez_xtb.json) | 需要外部 xTB。用 GFN2-xTB 分别优化 E、Z 核心，拓展后再枚举新增的双键构型 |
| [donor_pi_acceptor.json](donor_pi_acceptor.json) | 两层双臂，第一层限定噻吩，第二层左右分别限定供体和受体 |
| [star.json](star.json) | 一个核心接三个臂 |
| [closure.json](closure.json) | 三个单元首尾闭环 |
| [fusion.json](fusion.json) | 两个芳香单元共享一条边 |
| [motif.json](motif.json) | 匹配芳基卤化物和芳基硼酸的连接位点 |
| [example_csv_to_products.json](example_csv_to_products.json) | 上游自带的双臂两层示例，含 `clean: true`，每类核心选一个，每次最多保留 200 个产物 |

部分上游示例引用外部片段库，如 `all_double_symmetric.json`。这类文件需要先提供其指定的 SQLite 库。

## 使用完整控制文件

从项目根目录运行下列命令。完整版使用 [自带的 5 个片段](../examples/double_demo.csv)，输出单独写到 `runs/double_demo_full/`。输入和输出文件均可替换，`_comment` 只作说明，保留或删除都可以。

```bash
python scripts/run_assembly_from_control.py controls/double_symmetric_l1_full.json --validate-only
python scripts/run_assembly_from_control.py controls/double_symmetric_l1_full.json --quiet
python scripts/audit_double_l1.py controls/double_symmetric_l1_full.json
```

本例自动选择对称的核心位点对，双臂拓展模式由 `assembly.symmetric` 控制。若要固定核心，删除 `auto_core`，再按 [手动核心示例](parameters.md#p5) 设置 `manual_core`。一层任务两侧共用 `layer_rules.both`，末层没有下一步延伸位点，因此省略 `growth_smarts`。

## 各段的作用范围

| 配置段 | 控制的步骤 | 例子 |
|---|---|---|
| 顶层 | 输入、数据库、片段范围、运行编号及并行运行数 | `fragments`、`parallel_runs`、`run_id` |
| `ingest` | CSV 解析、片段预优化、原始位点识别 | `method`、`site_elements` |
| `auto_core` 或 `manual_core` | 核心内部拼接与几何筛选。自动模式还负责核心 E/Z、初始碰撞和位点对选择 | `join_bond_type`、`splice`、`xtb_filter` |
| `assembly` | 选臂、分层接臂、逐步优化、装配树与搜索预算 | `layers`、`symmetric`、`splice` |
| [`final`](parameters.md#p16) | 完整分子的 E/Z 枚举、构象择优、松弛、评分、终检和入库 | `enumerate_ez`、`assess`、`verify_3d_c2` |
| `output` | 核验后的合并和文件导出 | `merge_runs`、`unique_structures` |

各段只接收前一步得到的结构或记录。同名设置各自取默认值。若核心只开放双键位点而臂只接受单键，核心筛选结果保持不变，接臂阶段找不到匹配连接。只希望核心使用 xTB 时，开启 `auto_core.xtb_filter.enabled` 即可，示例见 [double_core_ez_xtb.json](double_core_ez_xtb.json)。

## 从旧控制文件迁移

旧文件中的 `assembly.core`、`assembly.run_id` 及原有终产物字段可在读取时转换到相应位置。新旧两套终产物位置不可混用。参数语义以当前的独立分段规则为准，旧文件依赖隐式联动时请显式迁移。

| 旧写法或行为 | 现在的设置 |
|---|---|
| `assembly.core`、`assembly.core_ff_filter`、`assembly.core_xtb_filter` | 改为顶层 `manual_core`，过滤器写入其 `ff_filter` 或 `xtb_filter`。手动核心不继承臂优化。 |
| `auto_core.symmetric` | 删除此字段，仅在 `assembly.symmetric` 指定双臂模式。自动选点始终要求位点可交换。 |
| 核心共用臂的 `assembly.splice` | 核心的键长、采样、化学检查等写入核心段的 `splice`。键级单独使用核心段的 `join_bond_type`。 |
| 初始碰撞沿用终态容许次数与氢设置 | 在 `auto_core` 设置 `include_h_contacts`、`max_severe_clashes`，默认 false 和 0。 |
| 终态 C₂ 影响核心代表选择 | `auto_core.prefer_c2` 默认 false，三个双键示例显式开启。终态检查只由 `final.verify_3d_c2` 和 `final.c2_3d_tolerance` 控制。 |
| `assembly` 下的 `enumerate_ez`、`max_stereoisomers`、`max_conformers_per_product`、`assess`、`max_products`、`dedupe_against_db`、`store_rejected` 和两个 C₂ 字段 | 原字段名移至 `final`。仅开启臂过滤不会触发终产物 E/Z 再优化或二面角复核。 |
| `assembly.run_id` | 移至顶层，多任务时留空。 |

## 输入、导入与保存

- `input_csv` 为 UTF-8 CSV，允许 BOM。默认查找 `smiles` 和可选的 `name`，可用 `ingest.smiles_col`、`name_col` 改名。仅在明确配置 `ingest.id_col` 时沿用输入 ID，其余情况按分子身份生成稳定 ID。结构重复时复用片段库已有记录。
- `frag_db` 保存片段、导入状态和原始坐标。`prod_db` 保存每次装配用到的片段及产物。提供 CSV 时两个路径必须不同。若只使用已有库，省略 `input_csv`，提供 `frag_db`。兼容旧键名 `csv`、`source_db`、`db`，同一个字段只写一种名字。
- `fragments` 推荐在 CSV 模式写 `"input"`，限定本次 CSV 的结构，包括已在片段库出现的重复行。`"all"` 会使用片段库的全部记录。也可写 ID 列表，额外引用的手动核心、臂或角色会单独导入，不会扩大显式列表指定的自动核心范围。`assembly.fragment_ids` 单独限定延伸片段，缺省为全部已导入的 ID。
- `ingest.method` 可用 `"ff"`、`"none"`、`"auto"`、`"xtb"`。控制文件默认 `"ff"`。`ff` 默认 MMFF，缺少参数时回退 UFF。`ff_max_iters` 设置迭代上限。`strict: true` 有一行失败即停止组合。`workers` 控制导入并行度。外部 xTB 需自行安装，可设置 `xtb_bin`、`xtb_gfn` 和 `require_xtb`。
- `clean` 默认 `false`。`true` 会清除本次写入的已有产物库、WAL 和 SHM。建议使用新的输出目录。`parallel_runs` 默认 1，可并行不同核心或层数。`assembly.n_workers` 控制单次运行的工作进程或线程。
- 运行默认自动生成编号。仅有一个核心和一种层数时才能指定固定 `run_id`。已存在的运行编号不能复用。

## 各阶段的并行设置

| 参数 | 并行的任务 | 省略时 |
|---|---|---|
| `ingest.workers` | 导入片段并准备三维结构 | 8 个进程 |
| `auto_core.workers` | 拼接候选核心，分别优化各个构型并筛选开放位点 | 1，串行 |
| 顶层 `parallel_runs` | 对入选的核心、位点对与层数组合分别运行拓展 | 1，串行 |
| `assembly.n_workers` | 单次拓展中的候选任务 | 0，自动选择 |
| `final.workers` | 每次运行的终产物 E/Z、优化、评估和终检 | 1，串行 |
| `final.chunk_size` | 单个终产物任务包的候选数上限 | 16 |

只想并行准备核心，在现有 `auto_core` 内加入 `"workers": 4` 即可。填 0 时按 CPU 数自动选择，最多 8 个进程。填 1 或省略时在主进程执行。较小的任务可能串行更快。

主进程按枚举顺序对拼接结果去重，再将同一核心的 E、Z 分给不同任务。每个构型独立做碰撞检查、已启用的优化和开放位点筛选。主进程按原顺序汇总后排序、限量。核心进程池在分子拓展前关闭。并行时每个核心任务启动的 xTB 使用单线程环境，避免多份 xTB 同时占满全部 CPU。串行模式沿用当前环境。

运行后查看 `summary.json` 的 `core_preparation.requested_workers` 和 `core_preparation.workers`，分别表示配置值和解析后的并行上限。实际同时运行的任务数还取决于候选数量。

### 终产物并行

普通模式和对称模式都读取 `final.workers`。1 串行，0 自动选择，最多 8 个进程，正整数指定进程数上限。每次运行复用一个终产物进程池。不同装配路径可以并行枚举 E/Z，同一路径上的不同构型也能分开优化。随后按分子身份分组，分别进行松弛、评分、二面角和适用的对称性检查。主进程按原顺序择优、限量并写库。跨运行去重开启时，先写入的合格记录会占用该分子身份。

`final.chunk_size` 指定一个任务包最多装几个候选。小批次会自动缩小任务包，两个构型也能分给两个工作进程。这个参数不改变枚举上限、组内构象数和入库限额。最终并行设置记录在 `summary.json` 的 `runs[].stats.final_workers` 与 `runs[].stats.final_chunk_size` 中。任务很少时，设置 `workers=1` 可以省去启动进程的开销。

同一次运行的接臂和终检交替进行。若底层计算单线程，CPU 预算可按 `parallel_runs × max(assembly.n_workers, final.workers)` 估算，自动值先换成实际进程或线程数。导入和自动核心在更早的独立阶段执行。多次运行共享同一 SQLite 文件，建议留意内存和写入等待。

## 核心和键级

在 `auto_core` 和 `manual_core` 中选一种。`double` 表示**两个片段**。另用数值 `2` 表示**双键**。

```json
{
  "auto_core": {
    "workers": 2,
    "types": ["double"],
    "join_bond_type": 2,
    "open_bond_type": 2,
    "opposite_units": true,
    "all_sites": true,
    "dedupe_site_pairs": true,
    "prefer_c2": true,
    "max_per_type": "all",
    "dedupe_cores": true
  },
  "assembly": {
    "layers": 1,
    "symmetric": true,
    "splice": {"bond_type": 2},
    "layer_rules": {"both": [{"bond_order": 2}]}
  },
  "final": {
    "workers": 2,
    "chunk_size": 16,
    "verify_3d_c2": true,
    "c2_3d_tolerance": 0.5
  }
}
```

上面是核心、组装与终检部分，实际运行还需完整控制文件的输入和输出字段。

- `types` 可选 `single` 或 `double`。`join_bond_type` 约束两个核心单元的连接。`open_bond_type` 约束第一层的核心开放位点。`opposite_units` 让两个开放位点分布在不同核心单元上。`splice.bond_type` 对臂的拼接统一限定键级。核心与臂的键级分别判断。
- `dedupe_cores` 合并等价核心连接和相同核心结构。`dedupe_site_pairs` 默认也为 true，在每个核心的每个立体构型内独立合并等价开放位点对。两个位点同时标记，邻、间、对位分别保留。设为 false 可恢复等价路径。
- 每组优先选间距大的代表，间距相同取序号小的。开启 `auto_core.prefer_c2` 时先比较核心的 180° 旋转拟合 RMSD，再按间距和序号打破平局。核心拟合只用于选择代表，`c2_3d_tolerance` 在终产物上判定。等价位点的具体三维构象和评分可能不同。
- `all_sites: true` 保留每个构型去重后的全部位点对，false 只取其中间距最大的一对。`max_per_type` 默认每类取 1，`"all"` 表示不限制。`pick_mode` 默认 `"best"`，按开放位点间距降序，也可用 `"sequential"` 或 `"random"` 和 `pick_seed`。
- 固定核心使用 `manual_core.units`，例如 `{"units":["hub"],"open_sites":[0,3]}`。两个单元还要用 `"joins":[[0,0]]` 指定各自在原片段中的位点序号。`open_sites` 为核心连接后剩余位点列表中的两个序号。**位点序号从 0 开始，与原子序号是两套编号**。
- 内置 C–H 规则按有效氢数成键。双方各 1 个有效氢形成单键，双方各 2 个有效氢形成双键。混合键级、甲基和乙基中的 `R–CH2–CH3` 亚甲基不参与这类拼接。末端 `=CH2` 默认视作 1 个有效氢，可通过 `allow_unsaturated_2h_as_1h` 关闭。键级 `0` 自动判断，`1` 或 `2` 只接受匹配位点。

## 核心与终产物的两阶段枚举

在项目根目录运行 [示例](double_core_ez_xtb.json)。它读取 [两个片段](../examples/core_ez_demo.csv)，用力场预处理原始片段，使用外部 GFN2-xTB 优化拼好的核心。终产物采用力场松弛。执行前请确保 `xtb` 在 PATH 中，或修改 `auto_core.xtb_filter.xtb_bin`。

```bash
python scripts/run_assembly_from_control.py controls/double_core_ez_xtb.json --validate-only
python scripts/run_assembly_from_control.py controls/double_core_ez_xtb.json --quiet
python scripts/audit_double_l1.py controls/double_core_ez_xtb.json
```

1. **拼接和去重**　按位点规则拼接，默认执行 RDKit 化学合法性检查。`dedupe_cores: true` 合并等价连接及重复核心。此时只收集剩余位点。
2. **核心 E/Z**　`auto_core.enumerate_ez` 默认开启。仅枚举可区分、尚未指定的非环双键。两端取代路径等价的双键不产生额外分支。`preserve_assigned_stereo: true` 保留片段已有构型。设为 false 会重新枚举已指定的非环双键，仍保留手性中心。关闭核心枚举时忽略此选项。
3. **数量上限**　`auto_core.max_stereoisomers: 32` 对每个核心最多尝试 32 种原始赋值。例如 6 根独立可分辨双键有 64 种组合，只尝试前 32 种，再去重并筛选。需要检查 `summary.json` 中的 `core_preparation.stereo_truncated` 和 `truncated_cores`。若要让全部合格构型和不等价位点对进入拓展，设置 `all_sites: true`、`max_per_type: "all"`。后者默认仅取 1 项，限量在优化后生效。
4. **初始碰撞**　默认只查非键重原子对，排除相隔一至两根键的原子。若距离小于两原子范德华半径之和乘 `auto_core.initial_clash_scale`（默认 0.50），计一次严重碰撞。数量超过 `auto_core.max_severe_clashes`（默认 0）时跳过这次优化。是否包含氢由 `auto_core.include_h_contacts` 控制。初始结构留出松弛空间，最终评估仍使用 `final.assess.vdw_scale_severe`。
5. **分别优化**　启用核心 xTB 或力场过滤器后，每个构型单独优化。优化失败只淘汰该候选。`sample_select: "energy"` 仅在同一立体赋值内比较不同取向。两种过滤器都关闭时直接使用初始坐标。
6. **优化后核查**　按优化坐标和 1.25 倍共价半径和推断连接，逐原子比较断键和新增键，检查已指定的双键和四面体构型是否翻转，再检查适用的连接二面角。坐标推断不能单独判定所有键级变化，近距离非键接触也可能引起误判。
7. **开放位点与拓展**　用通过筛选的核心重新判断位点对称性和空间距离，再按构型分别去重。不同位点方案、不同层数共用同一构型的优化结果。每个入选方案在对应运行中先保存核心节点，再拓展双臂。终产物的 `final.enumerate_ez` 和 `final.max_stereoisomers` 单独控制最后一次枚举。此时核心中原先两侧等价的双键也可能变得可区分，已经赋值的构型保持不变。

查看 `runs/core_ez_xtb/summary.json`。在 `core_preparation` 中，`structures` 是进入枚举的核心数，`variants` 是枚举去重后的构型数，`accepted` 表示通过几何筛选，`raw_site_pairs` 是合格的原始位点对数，`equivalent_site_pairs_removed` 是对称去重移除数，`site_pairs` 是经过 `all_sites` 选择后、每类限量前的数量，`selected` 是限量后入选的数量。没有对称开放位点的构型不会进入拓展。失败原因见 `skipped_runs`。各轮的 `runs[].core.ez` 给出核心阶段的实际 E/Z 标签，`optimization` 记录优化方法、能量和适用的连接角。`-ez1`、`-ez2` 是枚举序号，实际标签请读 `ez`。

## 分层和搜索

`assembly.layers` 是**每个臂**的层数，可用 `[1,2]` 分别运行。双臂对称模式最少一层。`symmetric: true` 要求相同片段及相同的有序接入和延伸模板，并验证整个分子图可交换两臂。`final.verify_3d_c2` 可再检查最终重原子坐标的近似 180° 旋转对称性，默认关闭。

- `roles` 将名称映射至片段 ID 列表。`layer_rules` 支持 `both`、`L`、`R`，列表从第一层起向外排列。显式的左右列表分别覆盖 `both`。对称模式要求每层左右规则相同。可使用 `role`、`fragment_ids`、`bond_order`、`parent_smarts`、`attach_smarts`、`growth_smarts` 和 `conjugated`。SMARTS 的 `:1` 标记匹配位点，未标记时用首个原子。末层没有后续延伸位点。
- `conjugated` 要求单键连接端满足芳香或 sp/sp² 条件，内层检查片段内可连续到达的 π 路径。`assess.min_pi_fraction` 和 `min_pi_atoms` 控制最大连续共轭子图的警告阈值。
- `growth_site_strategy` 可选拓扑最远 `"farthest"`、首个 `"first"`、所有不等价位点对 `"all"`。`sampling_strategy` 默认 `"stratified"`，可改为 `"ordered"`。
- `max_splice_jobs` 限制每个 run 的臂拼接尝试数。一次对称生长最多计两次，不含核心筛选、扭转采样和 E/Z 赋值。`max_states_per_layer` 限制中间态，`final.max_products` 只限制保留的终产物。省略即不限制。汇总的 `truncated`、`budget_exhausted`、`stereo_truncated`、`conformer_truncated` 可检查搜索是否受限。

## 几何和立体结构

`final.enumerate_ez` 默认开启。仅枚举尚未指定且可区分的非环双键，保持已指定立体信息。`final.max_stereoisomers` 默认每条路径最多 16 种原始赋值。`final.max_conformers_per_product` 默认同批每个结构最多评估 4 个候选路径。先比 `pass`、`warn`、`reject`，再比总分、碰撞、扭转、可用的松弛能量和 C2 偏差。

`final.assess.relax` 默认关闭。开启后使用 MMFF 或 UFF，`relax_radius` 以 Å 为单位，超出所有新键端点半径的原子固定。`relax_max_iters` 控制最大迭代数。优化收敛后重新评分并导出对应坐标。未收敛或翻转双键时使用原坐标，记录 `RELAX_FAILED`。`junction_max_dihedral` 统计适用的芳环连接，`double_planarity_deviation` 记录双键碳局部键角和与 360° 的最大偏差。

每次接臂可用 `assembly.ff_filter` 或 `assembly.xtb_filter` 优化。自动核心和手动核心分别用自己段内的过滤器。每个阶段最多开启一种优化器。`splice.sample_select: "energy"` 仅配合本段启用的过滤器选择起始取向。

终产物新产生的 E/Z 可单独启用 `final.ez_ff` 或 `final.ez_xtb` 做优化。终态二面角硬筛选由 `final.core_max_dihedral_deg` 和 `final.arm_max_dihedral_deg` 独立指定，默认均为 null。

## 其他拓扑

`manual_core.edges` 按显式连接一次性组图，要求 `layers: 0`、`symmetric: false`。此模式整图嵌入和优化，不支持逐层规则和逐步过滤器。引用均为原始单元序号和位点序号。

| `kind` | `a` 和 `b` | 作用 |
|---|---|---|
| `couple` 或省略 | `[单元, 位点]` | 按有效氢数连接，可闭环和分支 |
| `fuse` | `[单元, 位点1, 位点2]` | 对齐相邻的芳香 C–H 边，合并两端原子 |
| `reaction` | `[单元, 匹配序号]` | 按 `template` 从两个片段移去指定基团后连接 |

内置模板有 `aryl_halide_boronic_acid`、`aryl_halide_amine`。自定义 `core.reaction_templates` 将名称映射至两个 SMARTS。`:1` 为保留原子，`:2` 为与其相邻、沿非环单键切除的基团起点。模板只描述图编辑。

## 导出、回放和复跑

参阅 [数据库结构、字段与表关系](../docs/07_database.md) 和 [位点编号示例](../docs/07_database.md#sites)，可对照控制文件的 `core.open_sites` 与数据库中的 `open_sites_json`。

- `output.csv`、`sdf`、`png`、`summary_json` 均可选。`merge_runs: true` 将本次多个 run 写入同一组文件。`unique_structures: true` 在全量回放通过后按 InChIKey 去重，缺失时按规范 SMILES。`verified_records` 为合并前核验条数，`redundant_records` 为合并掉的等价路径，`products` 为最终保留条数。
- `final.store_rejected: true` 可保存拒绝记录，控制文件导出仍只包含 `pass` 和 `warn`。`final.dedupe_against_db: true` 跳过库内历史合格结构。设为 `false` 适合比较不同运行，同时避免第二次导出变空。
- schema 3 的 `molecules` 视图按身份汇总记录。`products` 按 run 和路径保留核心、臂、终产物，`conformers` 保存候选装配坐标、评分及来源，`runs` 保存配置和统计。装配回放验证分子图和来源，几何优化结果以库中保存的坐标为准。
- 单独导出已有 run 时可运行下方命令。`latest` 仅指最近的一个 run。跨多个核心的合并结果请使用控制文件 `output`。

```bash
python scripts/export_products.py --db runs/double_demo/products.db --run-id latest \
  --out-sdf runs/double_demo/last.sdf --out-csv runs/double_demo/last.csv
```

针对 `A=B=B=A` 的单层全双键任务，启用 `merge_runs` 和 `unique_structures` 并同时导出 CSV、SDF 后可单独复核。

```bash
python scripts/audit_double_l1.py controls/double_symmetric_l1.json > runs/double_demo/audit.json
```

复核会断开三条新键，恢复氢并核对片段连接图，独立检查分子身份、数据库坐标、重原子二阶映射和 C2 偏差。图映射超过 100,000 个时报告上限。
