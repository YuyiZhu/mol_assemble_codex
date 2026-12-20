# MolAssembly 0.3 数据库结构与字段说明

[项目首页](../README.md) · [字段字典 CSV](database_fields.csv) · [控制文件参数](../controls/parameters.md) · [建表与迁移源码](../src/molassembly/db.py)

本文对应 SQLite **Schema v3**，数据库文件的版本由 `PRAGMA user_version` 标识。同一套结构用于片段库和产物库，共有 **5 张业务表、1 个视图**。SQLite 为自增主键维护的 `sqlite_sequence` 属于系统表。

| 想查什么 | 打开哪个文件 | 主要对象 | 每行代表什么 |
|---|---|---|---|
| 运行配置、状态、统计 | 对应的库 | [runs](#runs) | 一轮导入或一次组装 |
| 输入片段、三维结构、原始位点 | 片段库或产物库 | [fragments](#fragments) | 一个片段 ID |
| CSV 哪一行失败、重复或成功 | 片段库 | [fragment_ingest_rows](#ingest) | 一轮导入中的一行输入 |
| 核心、臂、终产物及选中坐标 | 产物库 | [products](#products) | 装配树上的一个节点 |
| 候选构象及其路径、评分 | 产物库 | [conformers](#conformers) | 某个节点保存的一个候选 |
| 同一分子在多次运行中的出现次数 | 产物库 | [molecules](#molecules) | 一个可识别的终产物身份 |

[库与表的关系](#relations) · [位点与原子编号](#sites) · [索引和去重](#indexes) · [只读 SQL 示例](#queries) · [旧库升级](#migration)

<a name="relations"></a>

## 1. 两个库与表之间的关系

使用 [双单元核心示例](../controls/double_symmetric_l1.json) 时，`frag_db` 指向 `runs/double_demo/fragments.db`，`prod_db` 指向 `runs/double_demo/products.db`。文件名可由控制文件修改。

1. **导入**。程序在片段库登记导入运行，逐行写入 `fragment_ingest_rows`。成功准备的片段写入 `fragments`，遇到已有结构可以复用。
2. **选择并复制片段**。控制文件运行器把本次需要的片段复制到产物库的 `fragments`。它保留选用的结构和位点，方便本库内回放。片段库之后的编辑不会自动同步过来。目标库中同 ID 的 MolBlock 不同会报错。
3. **组装**。每一轮组装对应一个核心和一个层数，在产物库登记一条 `runs` 记录。程序写入装配节点，必要时保存候选构象。`molecules` 查询时从终产物动态汇总。

**不要用导入的 `run_id` 匹配组装的 `run_id`。** 两者属于不同任务。在控制文件入口中，`summary.json` 的 `ingest.run_id` 和 `run_ids` 分别记录导入和组装编号。复用旧片段时，`props_json.ingest_run_id` 可能指向更早的导入。只从已有片段库读取时，本次没有新的 CSV 导入。

### 关系图

箭头从引用方指向数据来源。实线表示 SQLite 外键，虚线表示程序关联或视图读取。图中展示同一套结构，两份文件之间没有跨库外键。

```mermaid
flowchart LR
    I["fragment_ingest_rows<br/>导入行"]
    R["runs<br/>运行"]
    F["fragments<br/>片段"]
    P["products<br/>装配节点"]
    C["conformers<br/>候选构象"]
    M["molecules<br/>结构汇总视图"]
    I -.->|run_id| R
    I -.->|fragment_id| F
    P -.->|run_id| R
    P -.->|fragment_id 或核心单元| F
    P -->|parent_id| P
    C -->|product_id| P
    M -.->|按分子身份汇总| P
```

| 引用或来源 | 目标 | 基数与约束 |
|---|---|---|
| `products.parent_id` | `products.product_id` | 每个节点有 0 或 1 个父节点，父节点可有多个子节点。外键采用 `NO ACTION`。 |
| `conformers.product_id` | `products.product_id` | 每个候选属于一个节点，节点有 0 到多个候选。外键采用 `ON DELETE CASCADE`。 |
| `fragment_ingest_rows.run_id` | 片段库 `runs.run_id` | 一个导入运行有 0 到多行记录，程序关联。 |
| `fragment_ingest_rows.fragment_id` | 片段库 `fragments.fragment_id` | 多行可指向同一片段。失败或重复行可能无法按 ID 关联，排查时保留原行并核对 InChIKey。 |
| `products.run_id` | 产物库 `runs.run_id` | 一个组装运行可有多个装配节点，程序关联。 |
| `products.fragment_id` | 产物库 `fragments.fragment_id` | 一步拼接使用一个新片段，多个节点可复用同一片段。核心及零层终产物常为空。 |
| `products.seed_fragment_ids_json`、`products.atom_sources_json` | 产物库 `fragments.fragment_id` | JSON 记录有序核心单元或逐原子来源。一个节点能包含多个片段实例，同一 ID 可出现多次。 |
| `molecules.identity` | `products.inchi_key` 或 `products.smiles` | 每个身份可对应不同运行的多条终产物记录。视图不持有独立坐标。 |

程序的 `Database` 连接启用 `PRAGMA foreign_keys=ON`。手工连接时该设置按连接生效。直接删除仍有子节点的父节点将受外键限制，`Database.delete_product(cascade=True)` 由程序先删除后代。逻辑关联不会随删除自动清理。排查外键错误可运行 `PRAGMA foreign_key_check`，逻辑关联需另行检查。

## 2. 字段字典

列按 SQLite 的声明顺序排列。`PK` 是主键，`PK1` 和 `PK2` 表示联合主键的先后顺序，`FK` 是声明的外键，`NN` 表示 SQL 明确写了 `NOT NULL`。默认值“—”表示没有 `DEFAULT` 子句，`''` 表示空字符串。两个文本主键 `runs.run_id`、`fragments.fragment_id` 没有单独声明 `NOT NULL`，程序写入时要求非空。时间字段通常采用 UTC 字符串 `YYYY-MM-DDTHH:MM:SSZ`。

<a name="runs"></a>

### 2.1 运行记录 · `runs`

按 `run_id` 关联同库的导入行或装配节点。导入运行在 `config_json` 中标记 `"kind":"fragment_ingest"`。组装运行保存已解析的 `AssemblyConfig`，其中 `core`、`layers` 位于对象顶层。系统生成的实际编号以 `runs.run_id` 为准，配置中的 `run_id` 可能是空串。

| 字段 | 类型 | 约束 | 默认值 | 含义 |
| --- | --- | --- | --- | --- |
| `run_id` | `TEXT` | PK | — | 库内一次导入或组装的标识。以此列关联同库的行记录或装配节点。程序要求非空且不能复用。 |
| `config_json` | `TEXT` | NN | `'{}'` | 本次运行的配置对象。导入记录含 kind、csv 和 config。组装记录含 core、layers、fragment_ids、assess 等解析后的组装参数。 |
| `started_at` | `TEXT` | NN | `''` | 运行开始时间，程序通常写 UTC。 |
| `finished_at` | `TEXT` | 可空 | — | 运行结束时间。刚创建或未正常结束时可为 NULL。 |
| `status` | `TEXT` | NN | `'running'` | 运行状态。初始 running，正常结束 completed，导入部分失败 completed_with_errors，组装异常可为 failed。 |
| `stats_json` | `TEXT` | NN | `'{}'` | 结束时写入的统计对象。导入可查 counts、n_rows，组装可查 final_products、rejected、truncated、timings 等。两种任务的键不同。 |

保留原始控制文件和汇总文件，才能同时查到顶层的 `auto_core` 选择规则、导出路径和各轮运行的对应关系。`runs.config_json` 保存该轮任务的执行配置。控制文件中的 `manual_core` 映射到 `core`，核心与臂拼接分别为 `core_splice` 和 `splice`。终产物设置在快照中按运行字段展开，如 `final.assess` 对应 `assess`，`final.ez_xtb` 对应 `final_ez_xtb`。普通核心的 `seed_json.splice` 记录该核心独立的拼接参数，旧记录缺少此项时仍可按原逻辑回放。

<a name="fragments"></a>

### 2.2 片段 · `fragments`

| 字段 | 类型 | 约束 | 默认值 | 含义 |
| --- | --- | --- | --- | --- |
| `fragment_id` | `TEXT` | PK | — | 片段 ID。CSV 导入可沿用 ingest.id_col 指定的值，未指定时程序按结构身份生成。作为字符串使用，保留前导零。 |
| `name` | `TEXT` | NN | `''` | 片段显示名，允许重名或空串。 |
| `molblock` | `TEXT` | NN | `''` | 片段的三维 MolBlock 文本，通常含显式氢。片段位点与来源原子都按这里的顺序编号。 |
| `smiles` | `TEXT` | NN | `''` | 片段的规范 SMILES，保留已指明的立体信息。 |
| `inchi_key` | `TEXT` | NN | `''` | 片段的完整 InChIKey。导入流程按此识别重复结构，数据库只建普通索引。 |
| `formula` | `TEXT` | NN | `''` | 分子式。 |
| `n_atoms` | `INTEGER` | NN | `0` | MolBlock 中的原子数，包含显式氢。 |
| `n_heavy_atoms` | `INTEGER` | NN | `0` | 重原子数，按原子序数大于 1 统计。 |
| `sites_json` | `TEXT` | NN | `'[]'` | 候选位点的有序数组。数组下标是片段位点序号，元素内的 atom_idx 和 h_idx 是原子序号。 |
| `source` | `TEXT` | NN | `''` | 片段来源说明。CSV 导入示例为 csv:double_demo.csv#row0。 |
| `props_json` | `TEXT` | NN | `'{}'` | 附加属性对象。常见键有 n_sites、n_site_classes、mw、prep、source_smiles 和 ingest_run_id。手工入库时可能只有部分键。 |
| `created_at` | `TEXT` | NN | `''` | 片段记录创建时间。 |
| `updated_at` | `TEXT` | NN | `''` | 片段记录最近更新时间。 |

`sites_json` 的每项包含 `atom_idx`（连接原子）、`h_idx`（代表氢）、`element`（元素）、`heavy_degree`（重原子邻居数）、`aromatic`（芳香性）、`symmetry_rank`（对称等价类别）及 `h_count`（成键有效氢数）。例如开启 `allow_unsaturated_2h_as_1h` 时，末端 `=CH₂` 的有效氢数为 1。读取器也兼容旧的 `[atom_idx, h_idx]` 简写。

<a name="ingest"></a>

### 2.3 导入行 · `fragment_ingest_rows`

联合主键为 `(run_id, row_index)`。同一行通过更新记录当前状态，历史事件按顺序保存在 `history_json`。

| 字段 | 类型 | 约束 | 默认值 | 含义 |
| --- | --- | --- | --- | --- |
| `run_id` | `TEXT` | PK1 · NN | — | 本轮导入编号，逻辑关联片段库的 runs.run_id。 |
| `row_index` | `INTEGER` | PK2 · NN | — | CSV 数据记录序号，从 0 开始，不含表头。空 SMILES 会跳过，序号可能不连续。 |
| `name` | `TEXT` | NN | `''` | 输入行的显示名，未提供时为空串。 |
| `smiles_input` | `TEXT` | NN | `''` | CSV 中读取并去掉首尾空白的 SMILES，供核查原始输入。 |
| `smiles` | `TEXT` | NN | `''` | 解析后写入的规范 SMILES。解析失败时可为空串。 |
| `inchi_key` | `TEXT` | NN | `''` | 校验阶段得到的完整 InChIKey。可用来查找已存在的同结构片段，失败时可能为空串。 |
| `fragment_id` | `TEXT` | 可空 | — | 输入指定或导入后解析出的片段 ID。失败、批内重复或跳过的行可能为空或没有对应片段。 |
| `state` | `TEXT` | NN | `'RECEIVED'` | 当前导入状态。按同一复合主键反复更新，所有状态变化另记在 history_json。 |
| `method` | `TEXT` | NN | `''` | 实际完成的预处理方式，常见 ff、xtb、none。未执行或未成功时可能为空串。 |
| `energy` | `REAL` | 可空 | — | 预处理能量。ff 用 kcal/mol，xtb 用 Hartree（Eh），无可用结果为 NULL。需结合 method 解读。 |
| `error` | `TEXT` | NN | `''` | 失败原因。没有错误时通常为空串。 |
| `history_json` | `TEXT` | NN | `'[]'` | 按时间排列的事件数组，每项含 state、at，可附带 reason、duplicate_of_row、error、n_sites 等。 |
| `created_at` | `TEXT` | NN | `''` | 首次登记时间，通常取第一条状态事件时间。 |
| `updated_at` | `TEXT` | NN | `''` | 最近状态更新时间，通常取最后一条事件时间。 |

正常路径为 `RECEIVED → VALIDATED → PREPARING → READY`。重复行标为 `DUPLICATE`，校验或预处理出错时为 `FAILED`，仅演练导入可出现 `SKIPPED`。批内重复行可通过历史事件中的 `duplicate_of_row` 找到本批先出现的行。`READY` 也可能表示刷新了已有结构。

<a name="products"></a>

### 2.4 装配节点 · `products`

用 `kind` 区分装配步骤，再用 `status` 筛选评分结果。对称一层的常见父链是 `core → arm（左臂）→ product（右臂接入完成）`。设为零层时可直接形成 `core → product`。不同立体赋值可以共享同一父节点。

| 字段 | 类型 | 约束 | 默认值 | 含义 |
| --- | --- | --- | --- | --- |
| `product_id` | `INTEGER` | PK · 自增 | — | 当前库内的自增节点编号。核心、中间态、终产物共用同一编号序列，跨库不保证相同。 |
| `run_id` | `TEXT` | NN | `''` | 组装运行编号，逻辑关联产物库的 runs.run_id。 |
| `kind` | `TEXT` | NN | `'product'` | 节点类别。core 为种子核心，arm 为双臂生长中的中间态，product 为终产物记录。 |
| `layer` | `INTEGER` | NN | `0` | 核心为 0。对称模式记录当前成对生长的层数，普通双臂模式的拼接节点写入目标层数。判断实际进度用 depth_l 和 depth_r。 |
| `depth_l` | `INTEGER` | NN | `0` | 截至当前节点，左臂已经接入的片段层数。 |
| `depth_r` | `INTEGER` | NN | `0` | 截至当前节点，右臂已经接入的片段层数。 |
| `parent_id` | `INTEGER` | FK · 可空 | — | 直接父节点的 product_id。根节点为 NULL，沿此字段可以逆向回到核心。 |
| `fragment_id` | `TEXT` | 可空 | — | 当前一步新接入的片段 ID。核心和零层终产物通常为 NULL。完整组成要沿父链追溯。 |
| `seed_fragment_ids_json` | `TEXT` | NN | `'[]'` | 核心节点的片段 ID 有序数组，重复 ID 表示多个实例。普通臂节点和终产物通常为空数组。 |
| `smiles` | `TEXT` | NN | `''` | 该节点的规范 SMILES。核心和终产物都可能包含本次枚举的 E/Z 标记。 |
| `inchi_key` | `TEXT` | 可空 | — | 该节点完整 InChIKey。插入时空键存为 SQL NULL，可用 SMILES 作为身份后备。 |
| `molblock` | `TEXT` | NN | `''` | 该节点的三维结构。终产物保存选中的坐标，成功松弛后使用松弛结果。与 SDF 导出的结构相对应。 |
| `formula` | `TEXT` | NN | `''` | 该节点分子式。 |
| `n_atoms` | `INTEGER` | NN | `0` | 该节点原子总数，包含显式氢。 |
| `n_heavy_atoms` | `INTEGER` | NN | `0` | 该节点重原子数。 |
| `exact_mass` | `REAL` | NN | `0.0` | RDKit ExactMolWt 计算的精确分子质量，单位 Da。 |
| `mw` | `REAL` | NN | `0.0` | RDKit MolWt 计算的平均相对分子质量，对应摩尔质量的数值（g/mol）。 |
| `bond_type` | `INTEGER` | NN | `1` | 本步新键的键级，1 为单键，2 为双键。核心可记录内部连接键级，无单个连接时可为 0。多条连接见评估明细。 |
| `site_parent_atom` | `INTEGER` | 可空 | — | 成键前，在父节点 MolBlock 中参与本次连接的重原子序号。 |
| `site_parent_h` | `INTEGER` | 可空 | — | 成键前，父节点位点的代表氢原子序号。双键时这里只记一个代表氢。 |
| `site_fragment_atom` | `INTEGER` | 可空 | — | 成键前，新接片段在 fragments.molblock 中的连接重原子序号。 |
| `site_fragment_h` | `INTEGER` | 可空 | — | 成键前，新接片段位点的代表氢原子序号。 |
| `side` | `TEXT` | NN | `''` | 本次生长的一侧，L 为左臂，R 为右臂，核心及没有生长步骤的节点通常为空串。 |
| `atom_sources_json` | `TEXT` | NN | `'[]'` | 当前节点原子来源的游程编码数组，按节点原子顺序展开，可回溯片段及其原始原子。 |
| `open_sites_json` | `TEXT` | NN | `'[]'` | 当前节点保存的开放位点数组。每项为 [重原子序号, 代表氢序号, 侧别]，按当前 MolBlock 编号。终产物通常为空数组。 |
| `seed_json` | `TEXT` | NN | `''` | 核心构建配方或额外回放信息。核心和终产物可含 double_stereo。无附加信息时可以是空串。 |
| `status` | `TEXT` | NN | `''` | 节点状态。核心通常为 core，未评估的臂为 intermediate。已评分节点可为 pass、warn、reject。筛选终产物时还要限定 kind。 |
| `score_total` | `REAL` | NN | `0.0` | 综合评分，通常为 0 到 1。未评分也可写入 0，应结合 assessment_json 判断。 |
| `assessment_json` | `TEXT` | NN | `''` | 评估结果对象，含 scores、metrics、flags、hard_failures、details 等。未评分时通常为空串。 |
| `created_at` | `TEXT` | NN | `''` | 节点创建时间。 |
| `updated_at` | `TEXT` | NN | `''` | 节点最近更新时间。 |

**怎样读取 JSON**

- `atom_sources_json` 的每段是 `[fragment_id, 起始原子序号, 连续个数]`。例如 `[["bridge",0,3],["cap",5,2]]` 展开后，节点原子 0、1、2 源自 `bridge` 的 0、1、2，节点原子 3、4 源自 `cap` 的 5、6。删除氢会把同一片段拆成多段。段数和不同 ID 数都不能直接当作片段实例数。可用 [atom_sources_from_json](../src/molassembly/models.py) 解码。
- `open_sites_json` 只记录当前节点保留的延伸点。对称算法在左臂接完、右臂还未接时可存 `[]`，所以不能靠数组是否为空判断终产物。
- 线性核心的 `seed_json` 含 `units`、`joins`、`join_bond_type`、解析后的 `open_sites` 和 `join_junction`。显式连接图在这里保存 `edges`、`junctions` 等，稠合时还可通过 `shared_sources` 查到共享原子的两份来源。
- 自动核心的 `seed_json.ez` 记录带有 E/Z 标签的双键原子编号和当时的 CIP 标签。编号后缀如 `-ez1` 只代表候选序号。`optimization` 保存优化能量、方法和连接角等信息。`stereo_truncated` 表示本次是否达到枚举截断条件。回放时若 `reset_double_stereo` 为真，先清除可重新赋值的非环双键标记。旧库没有这些项时仍可回放。
- 核心和终产物的 `seed_json.double_stereo` 如有值，每项为 `[x,a,b,y,trans]`，记录双键 a=b 两侧指定邻居 x 和 y 的相对方向。1 表示反式，0 表示顺式，不能直接把这两个数当作 CIP 的 E/Z 标签。
- `assessment_json` 含 `status`、`valid`、`hard_failures`、`flags`、`scores`、`metrics`、`details` 和 `relaxed_molblock`。`scores.total` 对应 `score_total`。`details.junctions` 保存连接原子与几何，`metrics.c2_rmsd_A` 只在相应检查有结果时出现。导出表里的 `flags`、`junctions_json`、`core_id` 都来自评估信息。

<a name="conformers"></a>

### 2.5 候选构象 · `conformers`

联合主键为 `(product_id, ordinal)`。同一批次同一结构有多个候选，或选中结果有松弛后坐标时，程序保存该组的候选信息。只评估一个候选且未产生松弛后坐标时，此表可以没有对应行。关联时用 `LEFT JOIN` 可保留这类终产物。

| 字段 | 类型 | 约束 | 默认值 | 含义 |
| --- | --- | --- | --- | --- |
| `product_id` | `INTEGER` | PK1 · NN · FK | — | 所属装配节点的 products.product_id，程序为需要保存候选信息的终产物写入。 |
| `ordinal` | `INTEGER` | PK2 · NN | — | 同一节点内按选择顺序从 0 编号。0 对应被选中的候选输入几何。 |
| `route_json` | `TEXT` | NN | — | 候选路径对象，可含 route、parent_product_id、fragment_id、各连接位点、junctions、sources_rle、seed_json 和 assessment。 |
| `molblock` | `TEXT` | NN | — | 候选在本次评估松弛之前的三维坐标。获取最终选中坐标请读 products.molblock。 |
| `status` | `TEXT` | NN | — | 该候选的评估状态，通常为 pass、warn 或 reject。 |
| `score_total` | `REAL` | NN | — | 该候选自己的综合评分。 |

`ordinal=0` 表示排序第一的候选。程序先比较状态，再比较总分、碰撞、连接扭转、松弛能量和 C₂ 偏差。`route_json.assessment` 保存该候选的评估快照。其他候选的父节点可能与选中路径不同，须查看各自的 `route_json.parent_product_id`。

<a name="molecules"></a>

### 2.6 分子身份汇总 · `molecules`

该视图只读取 `kind='product'` 的记录，按 `COALESCE(NULLIF(inchi_key, ''), NULLIF(smiles, ''))` 分组。表中类型为计算结果的常见类型，视图没有独立主键或默认值。

| 字段 | 结果类型 | 计算方式和含义 |
| --- | --- | --- |
| `identity` | `TEXT` | 分组键。先用非空 InChIKey，否则用非空 SMILES。两者都缺失的终产物不参与汇总。 |
| `inchi_key` | `TEXT` | 组内 MIN(inchi_key)。只有 SMILES 可用时可能为 NULL。 |
| `representative_smiles` | `TEXT` | 组内 MIN(smiles)，按文本顺序选取，和评分高低无关。 |
| `n_records` | `INTEGER` | 该身份在所有运行中保存的终产物记录总数，包含已入库的 reject。 |
| `n_runs` | `INTEGER` | 这些记录涉及的不同 run_id 数。 |
| `accepted_records` | `INTEGER` | 组内 status 不为 reject 的记录数，正常流程对应 pass 加 warn。 |
| `rejected_records` | `INTEGER` | 组内 status 为 reject 的记录数，只统计实际入库的拒绝记录。 |

只统计至少有一次非拒绝记录的分子时，使用 `WHERE accepted_records > 0`。单独对视图执行 `COUNT(*)` 还会计入只有拒绝记录的身份。若要限定某些运行，应先筛选 `products.run_id` 再分组。

<a name="sites"></a>

## 3. 从核心配置追到终产物原子

下面取自自带示例中两个 `bridge` 单元组成的核心，左右各接一个 `cap`。位点和原子序号均从 **0** 开始，原子顺序保留显式氢。重新导入或调整位点规则后请以实际数据为准。

| 阶段 | 从哪里读取 | 示例值 | 怎样解释 |
|---|---|---|---|
| 选内部连接 | `runs.config_json` 中的 `core.joins` | `[[4,4]]` | 两份原始片段分别使用各自位点数组的第 5 项。 |
| 解析原始位点 | `fragments.sites_json[4]` | `atom_idx=6, h_idx=18, h_count=2` | 原片段的连接碳编号是 6，代表氢编号是 18。 |
| 核心连接完成 | 核心的 `seed_json.join_junction` | `parent_atom=6, fragment_atom=30` | 两份片段形成双键后，连接碳在核心中的编号为 6 和 30。 |
| 选择开放位点 | `runs.config_json` 中的 `core.open_sites` | `[8,17]` | 在核心剩余位点列表中选择左右两项。手动模式允许此参数为 null，由程序选点。 |
| 解析开放原子 | 核心节点的 `open_sites_json` | `[[13,22,"L"],[37,46,"R"]]` | 左侧碳和代表氢为 13、22，右侧为 37、46。 |
| 左臂接入后 | 右臂接入记录的 `site_parent_atom`、`site_parent_h` | `35,44` | 左侧成双键删去了两个排在右侧之前的氢，原来右侧的 37、46 变成 35、44。 |
| 两臂接入完成 | 终产物的 `assessment_json.details.junctions` | 核心内部键的 `atoms=[6,28]` | 后续删除氢又改变了原子编号。定位最终结构中的新键，应使用终产物自身的连接明细。 |

要复用一个核心，优先看组装运行的 `config_json.core` 和对应根节点的 `seed_json`。控制文件的 `open_sites` 填的是两个剩余位点序号。数据库中三元组形式的 `open_sites_json` 不能直接填回该参数。

<a name="indexes"></a>

## 4. 索引与去重范围

| 作用范围 | 规则 | 对结果的影响 |
|---|---|---|
| 片段导入 | `fragment_id` 是主键，导入器按 InChIKey 识别结构重复 | 同一结构可复用已有片段。片段表的 InChIKey 索引不强制唯一。 |
| 同一次组装 | 部分唯一索引 `ux_products_final_inchi` 限定 `(run_id, inchi_key)`，条件为 `kind='product' AND status <> 'reject'` | 对有 InChIKey 的非拒绝终产物，同一运行只保留一条。核心、中间态和已拒绝记录不占名额。 |
| 跨组装运行 | `final.dedupe_against_db` 默认 `true` | 开启时跳过产物库中已有的非拒绝终产物。关闭时同一身份可以保存在不同运行中。 |
| 本次控制文件的导出 | `output.unique_structures` 默认 `false` | 开启后先回放核验，再在本批非拒绝记录中按身份择优。导出合并不删除数据库记录。`merge_runs` 另行控制输出文件分组。 |
| 整个库 | `molecules` 视图 | 聚合所有有身份的终产物记录，包括保留的拒绝记录。 |

缺失 InChIKey 时，SQLite 的唯一索引允许多条 NULL。组装与导出在可用时按规范 SMILES 回退处理。`final.store_rejected` 默认关闭，开启后可保存评分被拒绝的终产物，但早期被剪掉的分支不一定入库。

### 显式创建的索引

以下清单不含 SQLite 自动创建的主键索引。

| 名称 | 表 | 列（按索引顺序） | 类型 |
| --- | --- | --- | --- |
| `idx_ingest_rows_run` | `fragment_ingest_rows` | `run_id, state` | 普通 |
| `idx_fragments_inchi_key` | `fragments` | `inchi_key` | 普通 |
| `idx_products_formula` | `products` | `formula` | 普通 |
| `idx_products_fragment_id` | `products` | `fragment_id` | 普通 |
| `idx_products_inchi` | `products` | `inchi_key` | 普通 |
| `idx_products_kind` | `products` | `kind` | 普通 |
| `idx_products_layer` | `products` | `layer` | 普通 |
| `idx_products_parent_id` | `products` | `parent_id` | 普通 |
| `idx_products_run_id` | `products` | `run_id` | 普通 |
| `idx_products_score_total` | `products` | `score_total` | 普通 |
| `idx_products_smiles` | `products` | `smiles` | 普通 |
| `idx_products_status` | `products` | `status` | 普通 |
| `ux_products_final_inchi` | `products` | `run_id, inchi_key` | 部分唯一 |

<a name="queries"></a>

## 5. 可直接执行的只读查询

按 [项目首页](../README.md) 的步骤运行 [示例控制文件](../controls/double_symmetric_l1.json) 后，可以用 SQLite 命令行打开以下任一文件。两条命令分别用于不同的会话。查询 JSON 内容需要 SQLite 的 JSON 函数。

```bash
sqlite3 -readonly -header -column runs/double_demo/fragments.db
sqlite3 -readonly -header -column runs/double_demo/products.db
```

### 5.1 查看版本、对象与外键（任一库）

```sql
PRAGMA user_version;

SELECT type, name, tbl_name
FROM sqlite_master
WHERE name NOT LIKE 'sqlite_%'
ORDER BY type, name;

PRAGMA table_info(products);
PRAGMA foreign_key_list(products);
PRAGMA foreign_key_list(conformers);
PRAGMA foreign_key_check;
```

最后一条语句没有返回行，表示未发现违反声明外键的数据。

### 5.2 追踪每一行 CSV 的导入结果（片段库）

检查重复或失败的行时，可在 `ORDER BY` 前加 `WHERE i.state IN ('DUPLICATE','FAILED')`。保留未能关联到片段的行，避免把失败记录漏掉。

```sql
SELECT i.run_id, i.row_index, i.name, i.state, i.fragment_id,
       i.method, i.energy, i.error, f.formula,
       json_array_length(f.sites_json) AS n_sites
FROM fragment_ingest_rows AS i
LEFT JOIN fragments AS f
  ON f.fragment_id = i.fragment_id AND f.inchi_key = i.inchi_key
ORDER BY i.run_id, i.row_index;
```

### 5.3 查原始片段的位点序号、碳原子与代表氢（任一有该片段的库）

```sql
SELECT f.fragment_id, s.key AS site_index,
       json_extract(s.value, '$.atom_idx') AS atom_idx,
       json_extract(s.value, '$.h_idx') AS h_idx,
       json_extract(s.value, '$.h_count') AS h_count,
       json_extract(s.value, '$.symmetry_rank') AS symmetry_rank
FROM fragments AS f, json_each(f.sites_json) AS s
WHERE f.fragment_id = 'bridge'
ORDER BY s.key;
```

### 5.4 对照核心连接位点和实际开放原子（产物库）

```sql
SELECT r.run_id, c.product_id AS core_node,
       json_extract(r.config_json, '$.core.core_id') AS core_id,
       c.seed_fragment_ids_json AS units,
       json_extract(r.config_json, '$.core.joins') AS joins,
       json_extract(r.config_json, '$.core.open_sites') AS site_indices,
       c.open_sites_json AS resolved_sites
FROM runs AS r
JOIN products AS c ON c.run_id = r.run_id AND c.kind = 'core'
ORDER BY c.product_id;
```

### 5.5 分清节点数、终产物记录数和独立结构数（产物库）

```sql
SELECT kind, status, COUNT(*) AS n
FROM products
GROUP BY kind, status
ORDER BY kind, status;

SELECT COUNT(*) AS accepted_rows
FROM products
WHERE kind = 'product' AND status IN ('pass', 'warn');

SELECT COUNT(*) AS accepted_structures
FROM molecules
WHERE accepted_records > 0;
```

在空目录运行[完整双键示例](../controls/double_symmetric_l1_full.json)的一次实测中，18 对合格开放位点经对称去重后留下 6 对。6 个核心节点、30 个臂节点和 49 条非拒绝终产物记录共占 85 行。关闭 `auto_core.dedupe_site_pairs` 的对照运行产生 18 个核心节点、90 个臂节点和 102 条非拒绝终产物记录。两次运行各有 49 个独立结构，启用导出结构去重后 CSV 都有 49 行数据。上述数量用于说明统计口径，换库、复跑或改变优化与筛选设置都可能改变结果。

只看某个控制文件批次时，从 `summary.json` 取 `run_ids`，在下方查询的 `WHERE` 后追加对应的 `AND run_id IN (...)`，并换成实际的字符串 ID 列表。整库视图不区分控制文件批次。

```sql
SELECT COUNT(DISTINCT COALESCE(NULLIF(inchi_key, ''), NULLIF(smiles, '')))
       AS accepted_structures
FROM products
WHERE kind = 'product' AND status IN ('pass', 'warn');
```

### 5.6 从一个终产物沿父链回到核心（产物库）

默认选择编号最小的非拒绝终产物。查询指定记录时，把 `target` 内的筛选条件改成例如 `WHERE product_id = 7 AND kind = 'product'`。实际编号可从导出 CSV 的 `product_id` 列读取。

```sql
WITH RECURSIVE
target AS (
    SELECT product_id
    FROM products
    WHERE kind = 'product' AND status IN ('pass', 'warn')
    ORDER BY product_id
    LIMIT 1
),
path AS (
    SELECT p.product_id, p.parent_id, p.run_id
    FROM products AS p JOIN target AS t ON t.product_id = p.product_id
    UNION
    SELECT parent.product_id, parent.parent_id, parent.run_id
    FROM path AS child
    JOIN products AS parent
      ON parent.product_id = child.parent_id AND parent.run_id = child.run_id
)
SELECT p.product_id, p.parent_id, p.kind, p.side, p.depth_l, p.depth_r,
       p.seed_fragment_ids_json AS core_units, p.fragment_id, f.name,
       p.site_parent_atom, p.site_fragment_atom, p.bond_type
FROM path
JOIN products AS p ON p.product_id = path.product_id
LEFT JOIN fragments AS f ON f.fragment_id = p.fragment_id
ORDER BY p.depth_l + p.depth_r, CASE p.kind WHEN 'core' THEN 0 ELSE 1 END;
```

### 5.7 查看终产物的连接明细和评分（产物库）

`assessment_json` 可能为空串。使用 `NULLIF` 后再解析。`atoms` 中的序号按当前终产物编号，长度单位为 Å。未执行三维 C₂ 检查时，`c2_rmsd_A` 可以为空。

```sql
SELECT p.product_id, p.status, p.score_total,
       json_extract(NULLIF(p.assessment_json, ''), '$.metrics.c2_rmsd_A') AS c2_rmsd_A,
       j.key AS junction_no, json_extract(j.value, '$.atoms') AS atoms,
       json_extract(j.value, '$.bond_type') AS bond_type,
       json_extract(j.value, '$.bond_length') AS length_A
FROM products AS p
JOIN json_each(NULLIF(p.assessment_json, ''), '$.details.junctions') AS j
WHERE p.kind = 'product' AND p.status IN ('pass', 'warn')
ORDER BY p.product_id, j.key;
```

### 5.8 对照候选构象与终产物的评分和松弛状态（产物库）

```sql
SELECT p.product_id, p.status AS final_status, p.score_total AS final_score,
       c.ordinal, c.status AS candidate_status, c.score_total AS candidate_score,
       json_extract(c.route_json, '$.parent_product_id') AS candidate_parent,
       json_extract(NULLIF(p.assessment_json, ''), '$.details.relax.converged') AS relaxed,
       CASE WHEN c.ordinal IS NULL THEN 'no candidate saved'
            WHEN c.ordinal = 0 THEN 'selected input'
            ELSE 'alternative' END AS candidate_role
FROM products AS p
LEFT JOIN conformers AS c ON c.product_id = p.product_id
WHERE p.kind = 'product' AND p.status IN ('pass', 'warn')
ORDER BY p.product_id, c.ordinal;
```

`relaxed` 为终产物的松弛收敛标记，未记录时为 NULL。提取坐标时在 SELECT 列表中增加 `p.molblock`（最终结构）和 `c.molblock`（本条候选）。若只需要选中候选的输入坐标，在 `ON` 条件中加 `AND c.ordinal = 0`，可以保留没有候选行的产物。

<a name="migration"></a>

## 6. 旧库升级与兼容性

| 项目 | v2 | v3 |
|---|---|---|
| 原有业务表 | `runs`、`fragments`、`fragment_ingest_rows`、`products` | 四张表的列保持不变 |
| 候选构象、跨运行汇总 | 无对应表和视图 | 增加 `conformers` 表和 `molecules` 视图 |
| 终产物唯一索引 | 全库对 `kind='product'` 的 InChIKey 去重，含拒绝记录 | 同一运行内对非拒绝终产物去重，另建普通索引 `idx_products_inchi` |

- **升级前先备份**。在没有写入任务时备份，或使用 SQLite 的备份功能。程序使用 WAL，正在写入时仅复制主文件可能漏掉尚未合并的事务。
- **升级入口**。默认 `Database(path)` 会在事务中替换旧唯一索引、补建对象并更新 `user_version`。原有数据保留，历史记录不会自动补生成构象，已保存的片段、位点和评分也不会自动重算。
- **打开旧库**。`Database(path, create=False)` 可以校验并读取具备四张基础表的 v2 库。它仍是可写连接，首次插入装配节点时可触发升级。仅查看数据建议使用上文的 `sqlite3 -readonly`。旧版程序会拒绝比自身支持版本更高的库。
- **配置提醒**。`clean=true` 会清理并重建目标产物库。希望升级并保留历史记录时请使用 `clean=false`。如果需要按新位点规则重新识别旧片段，建议新建片段库和输出目录，并保留原始输入。

## 7. 代码对照

[建表、索引和迁移](../src/molassembly/db.py) · [模型与 JSON 编码](../src/molassembly/models.py) · [CSV 导入](../src/molassembly/pipeline.py) · [双库运行与导出](../src/molassembly/control.py) · [普通组装](../src/molassembly/assembly.py) · [对称组装](../src/molassembly/symmetric.py) · [构象选择](../src/molassembly/selection.py) · [回放与来源](../src/molassembly/provenance.py)
