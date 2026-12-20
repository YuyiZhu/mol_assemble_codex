# MolAssembly 0.3 控制文件参数手册

[快速入门](README.md) · [可运行的 JSON](double_symmetric_l1.json) · [完整字段路径 CSV](parameters.csv) · [离线搜索版 HTML](parameters.html)

本页列出 [控制文件入口](../scripts/run_assembly_from_control.py) 接受的 16 组参数，包括默认值、可选值、单位、互斥条件和示例。配置采用 UTF-8 JSON。想按完整路径或关键词检索，可下载 HTML 文件并在浏览器中打开。

**阶段边界**　每段只使用自己的配置和默认值。旧字段移位见 [迁移说明](README.md#从旧控制文件迁移)。

**如何查表**　把每节的对象路径和字段名连起来，例如 `auto_core` 下的 `open_bond_type` 对应 `auto_core.open_bond_type`。示例值来自 [double_symmetric_l1.json](double_symmetric_l1.json) 及其默认设置。手动核心一节另用 `bridge` 演示。过滤器关闭时，其子项仅展示默认值。

## 运行示例

在项目根目录执行。示例使用 [自带的 5 个片段](../examples/double_demo.csv) 和 RDKit 力场，无需安装 xTB。

```bash
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --validate-only
python scripts/run_assembly_from_control.py controls/double_symmetric_l1.json --quiet
```

`--validate-only` 只检查 JSON、字段、部分规则、路径冲突和 CSV 表头。实际片段、位点和几何在运行时检查。`--quiet` 省略逐个产物的打印。`--help` 查看命令帮助。这些开关都在命令行指定。

结果写入 `runs/double_demo/`。先查看 `summary.json` 中的 `runs[].core` 和 `runs[].stats`，再查阅 `products.csv`、`products.sdf`。相对路径从运行命令所在目录解析。复跑会向数据库追加记录并更新同名导出文件。

<a name="cores"></a>

## 双单元核心、三条双键和对称延伸

`double` 表示核心由两个单元组成，键级 `2` 表示双键。示例 `A=B=B=A` 中，两个 B 是同一核心片段的两个副本，两个 A 是相同端基。每侧只延伸一层。

| 想控制的内容 | 字段 | 示例值 |
| --- | --- | --- |
| 用两个相同单元构成核心 | `auto_core.types` | `["double"]` |
| 两单元之间的键 | `auto_core.join_bond_type` | `2` |
| 核心向外的位点类型 | `auto_core.open_bond_type` | `2` |
| 左右开放位点各在一个单元 | `auto_core.opposite_units` | `true` |
| 遍历合格的不等价开放位点对，不限制每类个数 | `auto_core.all_sites` 和 `auto_core.max_per_type` | `true` 和 `"all"` |
| 左右臂对称，每边一层 | `assembly.symmetric` 和 `assembly.layers` | `true` 和 `1` |
| 臂统一用双键，第一层也显式声明 | `assembly.splice.bond_type` 和 `assembly.layer_rules.both[0].bond_order` | `2` 和 `2` |
| 检查三维 C₂ 对称性 | `final.verify_3d_c2` 和 `final.c2_3d_tolerance` | `true` 和 0.5 Å |

**核心位点的先后顺序**　先按原片段的 `joins` 形成核心，删除参与连接的位点，再按合并后的原子和氢索引排序，最后在剩余位点列表中确定 `open_sites`。两者都从 0 开始计数。更换片段库、位点识别参数或原子顺序后，需要重新核对编号。

**切换成手动核心**　删除顶层 `auto_core`，再添加 [manual_core](#p5)。例如两个 `bridge` 单元各取原片段序号为 4 的位点（第 5 个），成键后再取剩余位点列表中序号为 8 和 17 的两项向外延伸。若希望进一步限制端基，可将 `assembly.fragment_ids` 设为 `["cap"]`。

## 完整参数索引

1. [顶层与文件路径](#p1)　16 项
2. [片段导入与位点识别](#p2)　19 项
3. [自动选择核心](#p3)　22 项
4. [双臂拓展与搜索范围](#p4)　18 项
5. [手动指定核心](#p5)　10 项
6. [显式连接图中的每一条边](#p6)　5 项
7. [按臂指定层规则](#p7)　3 项
8. [每层可选的 7 个条件](#p8)　7 项
9. [拼接几何与键级](#p9)　7 项
10. [力场优化与二面角过滤](#p10)　4 项
11. [xTB 优化与二面角过滤](#p11)　6 项
12. [评分、拒绝条件与几何松弛](#p12)　28 项
13. [评分权重](#p13)　4 项
14. [导出文件和跨运行去重](#p14)　6 项
15. [说明文本与注释](#p15)　2 项
16. [终产物枚举、复核与入库](#p16)　15 项

JSON 字符串用双引号，布尔值用小写 true 或 false。表中的“省略”“继承”“自动生成”等是说明文字，不可直接写成配置值。路径中的 [] 表示数组的任一项。对象默认值若写作 {}，具体子字段按下表的默认值解析。

<a name="p1"></a>

## 01　顶层与文件路径

**位置**　顶层对象

同一参数的新旧名称不能同时出现。相对路径一律从执行命令的当前目录解析，支持 ~ 展开。输出路径不能与输入、控制文件、数据库或其他输出重名。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `input_csv` | 路径 | 省略 | `"examples/double_demo.csv"` | UTF-8 CSV，支持 BOM，需有表头。省略时必须指定现有片段库。 |
| `frag_db` | 路径 | 按输入推导 | `"runs/double_demo/fragments.db"` | 片段 SQLite 库。提供 CSV 时可省略，默认在产物库同目录生成〈产物库去扩展名〉_fragments.db。CSV 模式下两个库必须不同。 |
| `prod_db` | 路径 | 必填 | `"runs/double_demo/products.db"` | 产物 SQLite 库，保存片段副本、组合路径、构象、运行配置及评分。必须给出该字段或旧名 db。 |
| `fragments` | 字符串或 ID 数组 | `"all"` | `"input"` | "input" 仅限本次 CSV，包括库中已存在的相同结构。"all" 和 "*" 取整个来源库。也可写 ["bridge","cap"]。显式 ID 列表限定自动核心范围。额外引用的手动核心、臂与角色会单独导入。input 模式要求所有 ID 都在本次 CSV 中。 |
| `clean` | 布尔 | `false` | `false` | true 会在导入成功后清除旧产物库及其 -wal、-shm 文件，不能用于与片段来源共用的库。保留历史用 false 并更换输出目录。 |
| `parallel_runs` | 正整数 | `1` | `1` | 同时运行的核心与层数组合数。与每次组装内部的 n_workers 分开设置。 |
| `run_id` | 字符串 | `""` | 自动生成 | 只在顶层设置。只允许一个核心和一种层数，编号不可与库中旧记录重复。省略或空串自动生成。 |
| `ingest` | 对象 | `{}` | 见导入参数 | CSV 片段导入参数。使用现有片段库且不再导入 CSV 时省略。 |
| `auto_core` | 布尔或对象 | `false` | 启用，见自动核心 | true 采用默认自动筛选。建议写非空对象。false、空对象或省略时需要 manual_core.units。与非空的手动核心互斥。 |
| `manual_core` | 对象 | 省略 | 与自动核心互斥 | 按给定单元、连接和开放位点构建核心。 |
| `assembly` | 对象 | `{}` | 见组装参数 | 双臂的层数、片段、拼接、逐步优化及搜索预算。 |
| `final` | 对象 | `{}` | 见终产物 | 终产物 E/Z、几何复核、评分、入库和限量。 |
| `output` | 对象 | `{}` | 见输出参数 | 可选导出路径和跨运行合并设置。未设置文件路径时仍有 SQLite 结果。 |
| `csv` | 路径 | 旧名 | 未使用 | input_csv 的旧名。顶层 csv 指输入，output.csv 指输出。 |
| `source_db` | 路径 | 旧名 | 未使用 | frag_db 的旧名。新旧名称不能同时写。 |
| `db` | 路径 | 旧名 | 未使用 | prod_db 的旧名。新旧名称不能同时写。 |

<a name="p2"></a>

## 02　片段导入与位点识别

**位置**　`ingest`

控制文件在 ingest 下直接填写参数。此入口不接受 ingest.prep、ingest.dry_run、ingest.report_json 或 ingest.n_workers。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `smiles_col` | 字符串 | `""` | `"smiles"` | 留空或省略时按 smiles 忽略大小写查找。显式指定时要与 CSV 表头完全一致，且表头不能重名。 |
| `id_col` | 字符串 | `""` | `"id"` | 留空时按分子身份生成 ID。指定 "id" 才沿用该列。使用固定核心编号时请保留此设置。 |
| `name_col` | 字符串 | `""` | `""` | 可选显示名称列。留空自动寻找 name，读取器也识别 title。示例 CSV 自动使用 name 列。 |
| `limit` | 正整数或 null | `null` | `null` | 最多读取前 N 个数据行，空 SMILES 行也占行号。null 不限。 |
| `strict` | 布尔 | `false` | `true` | true 时，只要有行导入失败就停止后续组装。即便为 false，完全没有可用片段也会停止。重复行本身不算失败。 |
| `overwrite` | 布尔 | `false` | `false` | 允许用本次重新预处理的结果刷新库中同一结构。相同 ID 指向不同结构时仍会报冲突。批内相同结构只处理一次。 |
| `method` | 字符串 | `"ff"` | `"ff"` | "ff" 做三维嵌入和力场优化。"none" 只嵌入。"auto" 和 "xtb" 都会尝试力场后再用外部 xTB，是否强制成功由 require_xtb 决定。 |
| `ff` | 字符串 | `"MMFF"` | `"MMFF"` | "MMFF" 使用 MMFF94，缺少参数时使用 UFF。也可指定 "UFF"。 |
| `ff_max_iters` | 正整数 | `500` | `1200` | 导入阶段单次力场优化的迭代上限。与拼接过滤、末端松弛分开。 |
| `seed` | 整数 | `61453` | `61453` | 三维嵌入基础随机种子。程序结合规范 SMILES 派生各片段的种子，与 pick_seed 分开。 |
| `workers` | 非负整数 | `8` | `2` | 导入并行进程数。0 由程序选择，最多 4。省略为 8，1 为串行。 |
| `site_elements` | 字符串数组或字符串 | `["C"]` | `["C"]` | 识别位点的元素，如 ["C","N"] 或 "C,N"。扩展识别范围不会解除普通拼接的碳位点限制。 |
| `include_methyl` | 布尔 | `false` | `false` | 是否将甲基收入片段位点表。普通拼接仍排除 CH₃ 和乙基 R–CH₂–CH₃ 中的 CH₂。 |
| `allow_unsaturated_2h_as_1h` | 布尔 | `true` | `true` | true 把末端 =CH₂ 按 1 个有效氢识别，可形成单键。false 排除此类位点。此处只决定导入的位点表，各阶段只能在已有位点上筛选。 |
| `xtb_bin` | 字符串 | `"xtb"` | `"xtb"` | 外部 xTB 的命令名或可执行文件路径。仅 auto 或 xtb 方法尝试使用。 |
| `xtb_gfn` | 字符串 | `"2"` | `"2"` | 常用 "0"、"1"、"2" 或 "ff"。最后一项选择 GFN-FF。导入默认 "2"，拼接过滤默认 "1"。程序也将 gfnff、gfn-ff、gnff 识别为 ff。 |
| `xtb_timeout_sec` | 数值，秒 | `900.0` | `900.0` | 每个片段的 xTB 优化超时，建议为正数。 |
| `xtb_extra_args` | 字符串数组 | `[]` | `[]` | 传给导入阶段 xTB 的额外命令行参数，每个参数单独一项。 |
| `require_xtb` | 布尔 | `false` | `false` | 在 auto 或 xtb 方法中，true 要求 xTB 可用且成功，否则该行失败。false 允许保留先前的力场或嵌入结果。 |

<a name="p3"></a>

## 03　自动选择核心

**位置**　`auto_core`

程序先拼接核心并去重，分别枚举 E/Z、检查初始碰撞并执行已启用的优化和几何筛选，再按优化后的坐标选择开放位点。未启用优化时使用初始坐标。默认对每个构型的开放位点对做对称性去重。遍历全部合格的不等价位点对需同时设置 all_sites=true 和 max_per_type="all"。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `workers` | 非负整数 | `1` | `2` | 自动核心阶段的进程数。省略或填 1 为串行。0 按 CPU 数自动选择，最多 8。大于 1 时并行拼接候选核心、优化各个构型并筛选开放位点。各阶段的并行数独立设置。 |
| `types` | 字符串或非空数组 | `["single","double"]` | `["double"]` | "single" 取单片段。"double" 取同一片段的两个副本。可同时列出两类。此项只指定核心单元数。 |
| `join_bond_type` | 整数 | `0` | `2` | 两个核心单元之间的键级。0 仅按核心两端有效氢数判断。1 和 2 分别限定单键、双键。 |
| `double_bond_only` | 布尔 | `false` | `false` | 旧式开关。true 等效于把核心内部 join_bond_type 设为 2，不能与 1 同用。false 仍尊重显式的 2。此项不限制两臂。 |
| `open_bond_type` | 整数 | `0` | `2` | 只筛核心向外的两个开放位点。0 自动，1 单键，2 双键。只在核心阶段选点。接臂时需要能匹配第一层规则。 |
| `opposite_units` | 布尔 | `false` | `true` | 仅对 double 生效。true 要求左右两个开放位点分别来自两个不同单元。 |
| `all_sites` | 布尔 | `false` | `true` | true 保留每个立体异构体经位点对去重后的全部候选。false 从中取三维距离最远的一对。仍受 max_per_type 限制。 |
| `dedupe_cores` | 布尔 | `true` | `true` | 拼接前合并等价的连接方式，拼接后合并相同核心结构。开放位点对的去重由 dedupe_site_pairs 单独控制。 |
| `dedupe_site_pairs` | 布尔 | `true` | `true` | 在同一核心的同一立体构型内，按同时标记两个位点的分子图去重。E 和 Z 分开处理。开启 prefer_c2 时优先选核心 C₂ 拟合 RMSD 最小者，再按间距从大到小、位点序号从小到大选代表。false 保留等价路径。 |
| `enumerate_ez` | 布尔 | `true` | `true` | 枚举自动核心中可区分、尚未指定的非环双键 E/Z。每个构型单独筛选，开放位点共用优化结果。终产物枚举由 final.enumerate_ez 单独控制。 |
| `max_stereoisomers` | 正整数 | `32` | `32` | 每个核心最多尝试的原始立体赋值数，在异构体去重和筛选前计数。发生截断时查看 core_preparation.truncated_cores。 |
| `preserve_assigned_stereo` | 布尔 | `true` | `true` | 保留输入片段已指定的 E/Z。设为 false 时重新枚举非环双键，保留手性中心。仅在 auto_core.enumerate_ez 开启时生效。 |
| `initial_clash_scale` | 数值 | `0.50` | `0.50` | 范围 (0, 1]。初始非键距离小于范德华半径之和乘此值时计一次严重碰撞。计数规则由当前段内的 include_h_contacts 与 max_severe_clashes 决定。 |
| `include_h_contacts` | 布尔 | `false` | `false` | 是否在核心初始严重碰撞检查中纳入氢。 |
| `max_severe_clashes` | 非负整数 | `0` | `0` | 核心初始严重碰撞的允许次数，超限则跳过该起始几何。 |
| `prefer_c2` | 布尔 | `false` | `true` | 在等价位点对中优先取核心半转 RMSD 较小的代表，不按阈值淘汰。 |
| `splice` | 对象 | `{}` | 见拼接几何 | 仅控制核心拼接与取向。内部键级单列在 join_bond_type。 |
| `max_per_type` | 正整数、字符串或 null | `1` | `"all"` | 每类排序后的核心候选上限，立体异构体及其不同开放位点对分别计数。"all"、"*"、null 都表示不设此上限。 |
| `pick_mode` | 字符串 | `"best"` | `"best"` | "best"、"distance"、"ranked" 按开放原子三维距离降序。"sequential" 按枚举顺序。"random" 按种子打乱。 |
| `pick_seed` | 整数 | `0` | `0` | 仅 random 使用，与导入嵌入的 seed 无关。 |
| `ff_filter` | 对象 | 关闭，见第 10 节 | 关闭，见第 10 节 | 只用于自动核心的力场优化和几何过滤。默认关闭。 |
| `xtb_filter` | 对象 | 关闭，见第 11 节 | 关闭，见第 11 节 | 只用于自动核心的 xTB 优化和几何过滤。默认关闭。 |

<a name="p4"></a>

## 04　双臂拓展与搜索范围

**位置**　`assembly`

本段只设置双臂拓展。核心和终产物分别在各自的段内配置。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `layers` | 非负整数或非空数组 | `2` | `1` | 每条臂各自延伸的层数。[1,2] 会分别运行一层和两层，重复值去重。对称模式至少 1 层。线性双臂一共使用核心单元数加 2 × 层数个片段实例。 |
| `symmetric` | 布尔 | `false` | `true` | true 要求核心的开放位点等价，左右每层使用相同片段和接入方式，并检查分子图能否交换两臂。双单元核心必须使用相同片段。 |
| `fragment_ids` | 非空 ID 数组或 null | `null` | null → 全部 5 个片段 | 全局的臂片段候选池。null 使用本次导入的所有 ID。例如 ["cap"] 限定两端来源。自动选核心时仍会在导入库中搜索。 |
| `min_inner_sites` | 整数 | `2` | `2` | 内层片段至少需要的可用位点数，实际最低为 2。一层任务没有内层臂片段。 |
| `allow_terminal_monotopic` | 布尔 | `true` | `true` | 末层是否允许只有一个可用位点的片段。false 时末层至少需要两个。 |
| `growth_site_strategy` | 字符串 | `"farthest"` | `"farthest"` | 给已接入的内层片段选下一处位点。"farthest" 按拓扑键数最远，"first" 取最小原子序号，"all" 枚举不等价接入和延伸对。一层时无下一层。 |
| `roles` | 对象 | `{}` | `{}` | 自定义角色名映射到非空 ID 数组，例如 {"end":["cap","fluorene"]}。可在层规则里引用。 |
| `layer_rules` | 对象 | `{}` | `{"both":[{"bond_order":2}]}` | 按左右臂和层指定片段、位点、键级或共轭条件。下文列出所有子键。 |
| `sampling_strategy` | 字符串 | `"stratified"` | `"stratified"` | "stratified" 在候选分组之间轮转分配机会。"ordered" 遵循枚举次序。有限预算下会影响入选结构。 |
| `max_splice_jobs` | 正整数或 null | `null` | `null` | 每次运行尝试的臂拼接预算。对称模式至少要剩下两次才调度一对。不包含建核心、扭转采样和 E/Z 赋值。null 不限。 |
| `max_states_per_layer` | 正整数或 null | `null` | `null` | 限制每层保留的中间状态数。null 不限。控制最终产物数用 final.max_products。 |
| `assess_intermediates` | 布尔 | `false` | `false` | 为装配树中的核心节点与臂中间态记录独立的默认评分，不使用 final.assess，不参与核心筛选。 |
| `store_intermediates` | 布尔 | `true` | `true` | 保存回放用的中间态。layers 大于 0 时必须为 true。 |
| `n_workers` | 非负整数 | `0` | `2` | 每次运行的工作线程或进程数。0 自动选择，最多 8。1 适合串行调试。独立于 ingest.workers 和 parallel_runs。 |
| `chunk_size` | 正整数 | `64` | `64` | 每批候选任务的大小。对称模式还按工作线程数和剩余预算缩小批次。 |
| `splice` | 对象 | 见拼接几何 | 见拼接几何 | 新键的键级、长度、初始取向采样和化学检查。 |
| `ff_filter` | 对象 | 关闭 | 关闭 | 每次臂拼接后做力场优化和二面角过滤。与同一步 xTB 互斥。 |
| `xtb_filter` | 对象 | 关闭 | 关闭 | 每次臂拼接后做 xTB 优化和二面角过滤。需要可用的外部程序。 |

<a name="p5"></a>

## 05　手动指定核心

**位置**　`manual_core`

本节示例值取自下文的手动核心配置。units 默认空数组只是内部初值，手动运行必须填写 ID。这里的索引从 0 起，填写位点列表中的序号。原子编号和氢编号不能直接使用。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `core_id` | 字符串 | `"core"` | `"fixed-bridge"` | 核心的可读标签。负责标识来源，具体结构由 units、joins 和指定的键级决定。 |
| `units` | ID 数组 | `[]` | `["bridge","bridge"]` | 手动模式必填。普通核心为一个或两个片段。对称双单元示例 ["bridge","bridge"]。显式指定 edges 时允许更多实例。 |
| `joins` | 二维整数数组 | `[]` | `[[4,4]]` | 双单元核心恰好一项 [[i,j]]，依次取两个原片段各自位点表的第 i、j 项。单单元省略或写 []。 |
| `join_bond_type` | 整数 | `0` | `2` | 核心内部连接所用键级。0 按两端位点自动判断。1 或 2 显式限定单键或双键，必须与两端有效氢数匹配。 |
| `open_sites` | 两个非负整数或 null | `null` | `[8,17]` | [左,右] 指拼好核心后剩余位点表中的两个不同序号。null 在对称模式下寻找合格的远距离等价对，普通模式按代表位点和距离选择。显式指定后只使用这对位点。 |
| `edges` | 对象数组 | `[]` | `[]` | 指定完整连接图，用于多臂、闭环、稠合或反应模板。非空时不用 joins、open_sites 或非零 join_bond_type。 |
| `reaction_templates` | 对象 | `{}` | `{}` | 自定义模板名映射至 [左侧SMARTS,右侧SMARTS]。每个模式各含一个 :1 保留原子和一个相邻 :2 离去基起点，只能切断非环单键。同名可覆盖内置模板。 |
| `splice` | 对象 | `{}` | 见拼接几何 | 仅控制手动核心的拼接取向和几何，键级由 join_bond_type 指定。 |
| `ff_filter` | 对象 | 关闭 | 关闭 | 手动双单元核心力场优化与过滤。 |
| `xtb_filter` | 对象 | 关闭 | 关闭 | 手动双单元核心 xTB 优化与过滤。 |

**完整的手动核心示例**　将下列 JSON 保存为 `controls/fixed_bridge.json`。它沿用自动示例的两臂和几何规则，输出写入独立的 `runs/fixed_bridge/` 目录。

```json
{
  "description": "两个 bridge 副本在各自的位点 4 形成双键，核心剩余位点 [8,17] 分别连接一层相同端基。",
  "input_csv": "examples/double_demo.csv",
  "frag_db": "runs/fixed_bridge/fragments.db",
  "prod_db": "runs/fixed_bridge/products.db",
  "clean": false,
  "fragments": "input",
  "ingest": {
    "smiles_col": "smiles",
    "id_col": "id",
    "method": "ff",
    "workers": 2,
    "ff_max_iters": 1200,
    "strict": true
  },
  "manual_core": {
    "core_id": "fixed-bridge",
    "units": [
      "bridge",
      "bridge"
    ],
    "joins": [
      [
        4,
        4
      ]
    ],
    "join_bond_type": 2,
    "open_sites": [
      8,
      17
    ],
    "edges": [],
    "reaction_templates": {}
  },
  "assembly": {
    "symmetric": true,
    "layers": 1,
    "n_workers": 2,
    "splice": {
      "bond_type": 2
    },
    "layer_rules": {
      "both": [
        {
          "bond_order": 2
        }
      ]
    }
  },
  "final": {
    "assess": {
      "relax": true,
      "relax_max_iters": 1200,
      "relax_radius": 100
    },
    "c2_3d_tolerance": 0.5,
    "dedupe_against_db": false,
    "enumerate_ez": true,
    "max_stereoisomers": 32,
    "verify_3d_c2": true
  },
  "output": {
    "merge_runs": true,
    "csv": "runs/fixed_bridge/products.csv",
    "sdf": "runs/fixed_bridge/products.sdf",
    "summary_json": "runs/fixed_bridge/summary.json",
    "unique_structures": true
  }
}
```

```bash
python scripts/run_assembly_from_control.py controls/fixed_bridge.json --validate-only
python scripts/run_assembly_from_control.py controls/fixed_bridge.json --quiet
```

更换输入时，请核对 `units` 中的 ID 是否与 `ingest.id_col` 一致，并从新片段的位点表重新确定 `joins` 和 `open_sites`。

<a name="p6"></a>

## 06　显式连接图中的每一条边

**位置**　`manual_core.edges[]`

要求 layers=0、symmetric=false、无 layer_rules，并关闭逐步力场及 xTB 过滤器。a、b 的单元号对应 units 中的位置，使用最初片段的位点或匹配序号。整图必须连通。模板描述结构编辑，无法据此判断真实反应是否可行。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `kind` | 字符串 | `"couple"` | 未用 | "couple" 按位点成键，可闭环或多臂。"fuse" 让两个片段共享一条芳香边。"reaction" 按模板移去离去基并形成单键。 |
| `a` | 非负整数数组 | 必填 | 未用 | 左端。couple 用 [单元,位点]，fuse 用 [单元,位点1,位点2]，reaction 用 [单元,匹配序号]。序号从 0 起。 |
| `b` | 非负整数数组 | 必填 | 未用 | 右端，与 a 采用相同格式。fuse 要求两个不同实例各选一对相邻中性芳香 C–H，顺序决定合并方向。 |
| `order` | 整数 | 随 kind | 未用 | couple 省略时自动推导，手写只能是匹配的 1 或 2。reaction 省略或写 1。fuse 禁用，不能以 0 表示自动。 |
| `template` | 字符串 | 仅 reaction 必填 | 未用 | 仅 reaction 使用。内置 aryl_halide_boronic_acid 和 aryl_halide_amine，或引用 reaction_templates 中的自定义名称。 |

仓库示例有 [多臂](star.json)、[闭环](closure.json)、[稠合](fusion.json)、[反应模板](motif.json)。

<a name="p7"></a>

## 07　按臂指定层规则

**位置**　`assembly.layer_rules`

规则数组长度不得超过层数。若 layers 是多个值，规则必须同时适配每个层数。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `both` | 规则对象数组 | `[]` | `[{"bond_order":2}]` | 左右臂共用。数组第 0 项对应靠近核心的第一层，向外依次排列。可用空对象 {} 占位。 |
| `L` | 规则对象数组 | 继承 both | 继承 both | 只作用于左臂。若显式给出，整条左臂改用这个数组。未列出的更外层按空规则处理。 |
| `R` | 规则对象数组 | 继承 both | 继承 both | 只作用于右臂，覆盖方式同 L。对称模式下两臂每一层的有效规则必须完全相同。 |

<a name="p8"></a>

## 08　每层可选的 7 个条件

**位置**　`assembly.layer_rules.both[]`、`assembly.layer_rules.L[]`、`assembly.layer_rules.R[]`

位点 SMARTS 以 :1 标出锚点，如 [cH:1]。缺省时取第一个原子，最多一个 :1。只允许表内 7 个字段。示例值取 both 的第一层。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `role` | 字符串 | 省略 | 省略 | 必须先在 assembly.roles 定义。仅使用该角色的片段。 |
| `fragment_ids` | 非空 ID 数组 | 省略 | 省略 | 这一层允许的候选 ID。与全局候选池和角色取交集。请保证所列 ID 在本次片段库中。 |
| `parent_smarts` | SMARTS 字符串 | 省略 | 省略 | 匹配已建好一侧的待连接原子。第一层匹配核心，后续层匹配当前生长端。 |
| `attach_smarts` | SMARTS 字符串 | 省略 | 省略 | 匹配新片段接到母体上的原子。 |
| `growth_smarts` | SMARTS 字符串 | 省略 | 省略 | 匹配新片段留给下一层的原子。末层禁止使用，一层任务应省略。 |
| `bond_order` | 整数 | `0` | `2` | 本层键级。0 自动，1 单键，2 双键。非零键级须与 splice.bond_type 兼容。不同层用不同键级时，全局设为 0。 |
| `conjugated` | 布尔 | `false` | `false` | 对单键连接端要求芳香或 sp、sp² 特征，内层还检查片段内的连续 π 路径。仅作结构筛选。 |

可参考 [分层和角色示例](donor_pi_acceptor.json)。若每层都需要双键，可直接令 `assembly.splice.bond_type=2`，无需逐层重复指定。

<a name="p9"></a>

## 09　拼接几何与键级

**位置**　`auto_core.splice`、`manual_core.splice`、`assembly.splice`

三处分别使用本段默认值。bond_type 只在 assembly.splice 中有效。普通 C–H 偶联要求两端都是合格碳位点。各 1 个有效氢形成单键，各 2 个有效氢且两端都是饱和碳时形成双键，1H 与 2H 不匹配。显式指定键级不能让不兼容的位点成键。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `bond_type` | 整数 | `0` | `2` | 0 按有效氢数自动匹配，1 只接受单键，2 只接受双键。仅用于 assembly.splice，限制各层臂拼接。核心段使用 join_bond_type。 |
| `target_bond_length` | 正数，Å | `1.54` | `1.54` | 新键的初始目标长度。设为 1.54 时双键自动采用 1.34 Å。其他正数直接使用。后续优化可改变实际键长。 |
| `allow_unsaturated_2h_as_1h` | 布尔 | `true` | `true` | 普通拼接时，末端 =CH₂ 是否可作为 1H 位点参与单键。关闭时排除这类位点。不会将其变为双键位点。 |
| `sanitize` | 布尔 | `true` | `true` | 拼接后运行 RDKit 化学合法性检查。建议保留 true。关闭此处检查也不取消后续评估。 |
| `torsion_samples` | 非负整数 | `24` | `24` | 单键初始扭转角采样数。0 或 1 不扫描。双键初始取向仅考虑同平面 0° 和 180°，与 E/Z 枚举上限分开。 |
| `aromatic_planarity_weight` | 数值 | `0.08` | `0.08` | 对芳香连接扭转的几何惩罚权重，0 关闭此项。该权重与最终评分权重分开。 |
| `sample_select` | 字符串 | `"geometry"` | `"geometry"` | "geometry" 根据几何冲突等选初始角。"energy" 在对应步骤启用力场或 xTB 过滤时，对采样角优化后择优，否则沿用几何选择。已枚举的核心 E/Z 分开择优。 |

<a name="p10"></a>

## 10　力场优化与二面角过滤

**位置**　`auto_core.ff_filter`、`manual_core.ff_filter`、`assembly.ff_filter`、`final.ez_ff`

各段独立启用。同一阶段最多开启力场或 xTB 中的一种。final.ez_ff 只优化新赋值的 E/Z，不接受 max_dihedral_deg。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `enabled` | 布尔 | `false` | `false` | 开启当前步骤的力场优化。核心或接臂时同时检查适用的二面角。 |
| `ff` | 字符串 | `"MMFF"` | `"MMFF"` | "MMFF" 或 "UFF"。MMFF94 参数不足时可以改用 UFF。 |
| `max_dihedral_deg` | 数值，度 | `60.0` | `60.0` | 新键二面角偏离共面的允许上限。超过时淘汰该候选。终检阈值在 final 单独指定。 |
| `max_iters` | 正整数 | `500` | `500` | 每次力场优化的迭代上限。不能代替 ingest.ff_max_iters 或 assess.relax_max_iters。 |

<a name="p11"></a>

## 11　xTB 优化与二面角过滤

**位置**　`auto_core.xtb_filter`、`manual_core.xtb_filter`、`assembly.xtb_filter`、`final.ez_xtb`

各段分别指定程序、方法和超时。final.ez_xtb 只优化新赋值的 E/Z，不接受 max_dihedral_deg。导入阶段回退由 ingest.require_xtb 单独控制。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `enabled` | 布尔 | `false` | `false` | 开启当前步骤的外部 xTB 优化。核心或接臂时同时检查适用的二面角。运行成本较高。 |
| `xtb_bin` | 字符串 | `"xtb"` | `"xtb"` | 命令名或可执行文件路径。打开过滤器后环境中必须能调用它。 |
| `gfn` | 字符串 | `"1"` | `"1"` | 常用 "0"、"1"、"2"、"ff"。默认 "1"。gfnff、gfn-ff、gnff 也映射为 ff。与导入阶段 ingest.xtb_gfn 分开。 |
| `max_dihedral_deg` | 数值，度 | `60.0` | `60.0` | 允许的二面角偏离共面上限。超限淘汰该候选。终检阈值在 final 单独指定。 |
| `timeout_sec` | 数值，秒 | `600.0` | `600.0` | 每次 xTB 调用的超时，建议正数。 |
| `require_xtb` | 布尔 | `true` | `true` | 当前版本接受此键，但开启逐步过滤就会检查 xTB 是否可用，设成 false 也不会自动退回力场。想禁用时设 enabled=false。 |

<a name="p12"></a>

## 12　评分、拒绝条件与几何松弛

**位置**　`final.assess`

状态判定按顺序进行。有硬失败判 reject。其余结构达到 pass_score 且没有重要警告才是 pass，其他情况判 warn。正常导出同时包含 pass 和 warn。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `allowed_elements` | 元素字符串数组 | H、C、N、O、S、F、Cl、Br、I、P、B、Si | H、C、N、O、S、F、Cl、Br、I、P、B、Si | 允许的元素全集，包括显式 H。结构中含有未列元素会被拒绝。该列表与导入时识别连接位点的 site_elements 分开。 |
| `allow_radicals` | 布尔 | `false` | `false` | 是否允许自由基。false 时检测到自由基即拒绝。 |
| `allow_charges` | 布尔 | `false` | `false` | 是否允许原子带形式电荷。false 时即使分子总电荷为零，含带电原子的结构也会被拒绝。 |
| `max_abs_charge` | 整数 | `0` | `0` | 允许电荷时同时限制分子总电荷和每个原子的形式电荷绝对值。若允许 ±1，需同时设 allow_charges=true 和 max_abs_charge=1。 |
| `vdw_scale_clash` | 数值 | `0.82` | `0.82` | 普通非键合原子对的距离除以范德华半径和，小于此比值计为碰撞。排除拓扑距离不超过两键的原子对。 |
| `vdw_scale_severe` | 数值 | `0.7` | `0.7` | 严重碰撞的距离比阈值，适用于纳入统计的原子对。 |
| `vdw_scale_14` | 数值 | `0.78` | `0.78` | 对间隔三条化学键的 1–4 原子对使用此普通碰撞阈值。 |
| `include_h_contacts` | 布尔 | `false` | `false` | 碰撞统计是否包括氢原子。false 只看重原子。 |
| `max_clashes` | 整数 | `6` | `6` | 普通碰撞数超过此值添加提示，并影响位阻分。该提示本身不会直接拒绝结构。 |
| `max_severe_clashes` | 整数 | `0` | `0` | 严重碰撞数超过此值直接拒绝，0 表示不能有严重碰撞。 |
| `aromatic_ring_rmsd_max` | 数值，Å | `0.12` | `0.12` | 芳环和稠合芳环系的最大拟合平面 RMSD 超限时发出重要警告。 |
| `plane_tolerance` | 数值，Å | `0.25` | `0.25` | 统计重原子到整分子拟合平面的距离不超过该值的比例 plane_fraction。只做统计，不直接参与打分或拒绝。 |
| `double_planarity_max` | 数值，度 | `10.0` | `10.0` | 检查参与双键且有三个相邻原子的碳，其局部三键角之和与 360° 的最大偏差。超出时发出重要警告。 |
| `junction_dihedral_max` | 数值，度 | `75.0` | `75.0` | 适用的芳环连接二面角警告阈值。用于评估。要在拼接时直接淘汰，使用已启用过滤器的 max_dihedral_deg。 |
| `min_pi_fraction` | 数值，0 至 1 | `0.0` | `0.0` | 最大连续 π 子图原子数占全部重原子的比例下限。低于下限发出重要警告，0 不设下限。 |
| `min_pi_atoms` | 非负整数 | `0` | `0` | 最大连续 π 子图原子数下限，低于下限发出重要警告，0 不设下限。 |
| `max_sascore` | 数值 | `6.5` | `6.5` | SA 分数可用时，超过此值发出高合成难度警告并影响评分。建议不超过 reject_sascore。 |
| `reject_sascore` | 数值 | `8.5` | `8.5` | SA 分数可用时，超过此值直接拒绝。 |
| `max_undefined_stereo` | 整数 | `0` | `0` | 未定义立体中心及相关双键计数上限。超出会提示并影响合成分。 |
| `max_small_rings` | 整数 | `0` | `0` | 三元环和四元环计数上限。超出会提示并影响合成分。 |
| `use_pains` | 布尔 | `true` | `true` | 启用 PAINS 结构匹配。命中时记录重要警告并扣分。 |
| `use_brenk` | 布尔 | `true` | `true` | 启用 Brenk 结构匹配。命中时记录重要警告并扣分。 |
| `weights` | 数值对象 | 见第 13 节 | 见第 13 节 | 总分的四项相对权重，完整键名见下表。写入对象会整体替换默认对象。 |
| `pass_score` | 数值 | `0.62` | `0.62` | 没有硬失败且无重要警告、总分达到此阈值才判为 pass。分数范围为 0 到 1。 |
| `warn_score` | 数值 | `0.45` | `0.45` | 当前版本只把它写进阈值记录，不参与 pass、warn、reject 判定。调高此项不会删除低分分子。 |
| `relax` | 布尔 | `false` | `true` | 在评估时做力场几何松弛。若未收敛或双键立体翻转则保留原坐标并记录 RELAX_FAILED。 |
| `relax_max_iters` | 整数 | `300` | `1200` | 松弛时的最大迭代次数，relax=true 时至少 1。 |
| `relax_radius` | 数值，Å | `6.0` | `100` | 离所有新键端点都超过该半径的原子固定。启用时不能为负。示例设置 100 Å，涵盖示例分子的所有原子。 |

<a name="p13"></a>

## 13　评分权重

**位置**　`final.assess.weights`

只使用这四项。程序对正权重归一化。自定义对象中漏掉的项按 0 处理，非正值也按 0 处理。如果四项均不可用，则改为四项等权。建议每次写齐。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `validity` | 数值 | `0.3` | `0.3` | 化学有效性分量的权重。 |
| `steric` | 数值 | `0.25` | `0.25` | 位阻和原子碰撞分量的权重。 |
| `planarity` | 数值 | `0.2` | `0.2` | 芳环及连接平面性分量的权重。 |
| `synth` | 数值 | `0.25` | `0.25` | 合成难度、结构警告等分量的权重。 |

<a name="p14"></a>

## 14　导出文件和跨运行去重

**位置**　`output`

合并文件和按结构去重可以独立设置。合并前核验条数见 verified_records，等价记录数见 redundant_records，最终条数见 products。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `csv` | 路径或 null | `null` | `"runs/double_demo/products.csv"` | 导出终产物表，含结构、评分及来源信息。未设置或为 null 时跳过。 |
| `sdf` | 路径或 null | `null` | `"runs/double_demo/products.sdf"` | 导出终产物的三维坐标和属性。未设置或为 null 时跳过。 |
| `png` | 路径或 null | `null` | `null` | 导出二维结构预览图，每个导出分组最多取前 12 条。未设置或为 null 时跳过。 |
| `summary_json` | 路径或 null | `null` | `"runs/double_demo/summary.json"` | 整批汇总，含核心、运行编号、导入、评分状态、搜索截断及回放校验统计。指定后建议优先查看。 |
| `merge_runs` | 布尔 | `false` | `true` | true 将本批所有运行合在一组文件里。false 且多次运行时，CSV、SDF、PNG 文件名加上运行编号。汇总始终一份。 |
| `unique_structures` | 布尔 | `false` | `true` | 回放通过后在整批结果中按 InChIKey 去重，缺失时按规范 SMILES，保留排名较优的记录。不会删除数据库中的其他路径。 |

<a name="p15"></a>

## 15　说明文本与注释

**位置**　顶层对象、`ingest`、`auto_core`、`manual_core`、`assembly`、`final`、`output`、`auto_core.splice`、`manual_core.splice`、`assembly.splice`、`auto_core.ff_filter`、`manual_core.ff_filter`、`assembly.ff_filter`、`auto_core.xtb_filter`、`manual_core.xtb_filter`、`assembly.xtb_filter`、`final.ez_ff`、`final.ez_xtb`、`final.assess`

这两个字段只建议写在列明的位置。请勿放进单条层规则、edges 元素、roles、reaction_templates 或 weights。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `description` | 字符串 | 省略 | 顶层已写说明 | 供人阅读的说明，运行器忽略。 |
| `_comment` | 字符串 | 省略 | 未用 | 可选的行内说明字段，运行器忽略。不要使用 // 或块注释。 |

<a name="p16"></a>

## 16　终产物枚举、复核与入库

**位置**　`final`

完整分子才进入此段。保留既有 E/Z。新赋值的几何优化、终态二面角硬阈值、力场松弛相互独立。终态硬阈值省略时不复用核心或臂的阈值。

| 参数 | 类型 | 默认值 | 示例值 | 用途、可选值与限制 |
| --- | --- | --- | --- | --- |
| `workers` | 非负整数 | `1` | `2` | 每次运行的终产物并行进程数。省略或填 1 为串行。0 自动选择，最多 8。大于 1 时并行枚举、优化、评估和终检。按输入顺序汇总，独立于 assembly.n_workers。 |
| `chunk_size` | 正整数 | `16` | `16` | 终产物每个任务包的候选数上限。小批次会自动缩小任务包。与 assembly.chunk_size 独立，不改变构象分组、择优顺序或产物限额。 |
| `enumerate_ez` | 布尔 | `true` | `true` | 枚举终产物中可区分、尚未定义的非环双键 E/Z。保留已指定的立体信息。 |
| `max_stereoisomers` | 正整数 | `16` | `32` | 每条装配路径最多尝试的原始 E/Z 赋值数，去重前计数。检查汇总的 stereo_truncated。 |
| `ez_ff` | 对象 | 关闭 | 关闭 | 有新 E/Z 赋值时用力场重新优化。与 ez_xtb 互斥，见第 10 节。 |
| `ez_xtb` | 对象 | 关闭 | 关闭 | 有新 E/Z 赋值时用 xTB 重新优化。与 ez_ff 互斥，见第 11 节。 |
| `max_conformers_per_product` | 正整数 | `4` | `4` | 同批内同一结构最多评估的候选路径或构象数，从中择优。检查 conformer_truncated。 |
| `dedupe_against_db` | 布尔 | `true` | `false` | true 跳过产物库中已有的合格结构。重复实验可设 false，再由 output.unique_structures 合并本次导出。 |
| `assess` | 对象 | 见结构评估 | 见结构评估 | 结构评分、警告和拒绝条件及松弛设置。 |
| `core_max_dihedral_deg` | 数值或 null | `null` | `null` | 用最终坐标复核核心内部连接的二面角。0 到 180 度，null 关闭。 |
| `arm_max_dihedral_deg` | 数值或 null | `null` | `null` | 用最终坐标复核各臂连接的二面角。0 到 180 度，null 关闭。 |
| `verify_3d_c2` | 布尔 | `false` | `true` | 再检查最终重原子坐标在绕轴旋转 180° 后能否近似重合并交换两臂。要求 assembly.symmetric=true。当前最多尝试 64 个二阶映射。 |
| `c2_3d_tolerance` | 数值，Å | `0.5` | `0.5` | 上述检查允许的最小拟合 RMSD 上限。启用时必须大于 0。阈值越小筛选越严格。 |
| `max_products` | 正整数或 null | `null` | `null` | 每次运行保留的非拒绝终产物上限，合并多个核心前生效。null 不限。 |
| `store_rejected` | 布尔 | `false` | `false` | 保留评分为 reject 的终产物到数据库。控制文件的导出仍仅含 pass 与 warn，较早被淘汰的分支不会因此保存。 |

## 实现参考

字段与默认值见 [控制入口](../src/molassembly/control.py) 和 [配置定义](../src/molassembly/config.py)。核心与位点见 [对称筛选](../src/molassembly/symmetric.py) 和 [核心构建](../src/molassembly/provenance.py)。其他约束见 [层规则](../src/molassembly/templates.py)、[显式连接](../src/molassembly/topology.py)、[候选选择](../src/molassembly/selection.py) 和 [评分](../src/molassembly/assess.py)。
