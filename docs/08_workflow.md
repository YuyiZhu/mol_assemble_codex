# 从片段到终产物的分子组合流程

以 [GFN2-xTB 示例](../controls/double_core_ez_xtb.json) 为主线。目标为 **A=B=B=A**，中间两个 B 是同一片段的两个副本，两端 A 使用相同的臂模板。三条等号只表示三处新双键。**先确定核心结构及其 E/Z 构型，再确定每个构型的开放位点对，最后拓展双臂。**

[控制文件指南](../controls/README.md) · [完整参数与默认值](../controls/parameters.md) · [数据库与回放](07_database.md) · [无需 xTB 的完整示例](../controls/double_symmetric_l1_full.json)

**参数作用范围**　`ingest`、`auto_core` 或 `manual_core`、`assembly`、`final` 和 `output` 分别使用本段的设置与默认值。旧文件请参考[迁移说明](../controls/README.md#从旧控制文件迁移)。

## 总览

```mermaid
flowchart TD
    A["01 校验控制文件与路径"] --> B{"02 片段来源"}
    B -->|"input_csv"| C["导入、生成三维结构、识别位点<br/>ingest"]
    B -->|"仅 frag_db"| D["03 选择本批片段<br/>fragments"]
    C --> D
    D --> E{"04 核心来源"}
    E -->|"auto_core"| F["拼接与去重 → 核心 E/Z → 逐构型筛选"]
    F --> G["枚举对称开放位点对 → 去重 → 限量"]
    E -->|"manual_core"| H["指定单元与连接、开放位点或完整连接图"]
    G --> I["05 创建运行并保存核心<br/>入选方案 × layers 的不同取值"]
    H --> I
    I --> J{"06 每臂层数"}
    J -->|"大于 0"| K["按层接臂与筛选<br/>symmetric / layer_rules / splice"]
    J -->|"等于 0"| L["07 终产物 E/Z 与构象分组"]
    K --> L
    L --> M["08 松弛、评分、终检与择优入库"]
    M --> N["09 回放核验 → 按需合并、去重和导出"]
```

下表的取值来自示例或标明的可选分支。表中同一行的短字段名都属于该行注明的配置对象。图中各筛选分支针对**当前候选**，其他候选继续执行。控制文件无效、所需程序缺失或没有可用核心等运行错误会单独报告。

## 01–03　准备片段库

| 步骤 | 对应参数 | 作用与结果 |
|---|---|---|
| 01 预检 | 顶层 `input_csv`、`frag_db`、`prod_db`、`output` | 按运行目录解析路径，检查字段、输入表头、互斥设置及路径冲突。`--validate-only` 到此结束，不做分子计算。 |
| 02 读取 | `ingest.smiles_col`、`id_col`、`name_col`、`limit` | 分别指定结构列、ID、显示名和最大读取行数。无 CSV 时直接读已有片段库，跳过整个导入阶段。 |
| 02 去重 | `ingest.strict`、`overwrite` | 批内相同结构只处理一次。前者决定导入失败是否终止组装，后者允许刷新库中同一结构。 |
| 02 建三维 | `ingest.seed`、`workers`、`method`、`ff`、`ff_max_iters` | 控制嵌入种子、并行度、方法、力场和迭代上限。示例用 `"ff"`。`"none"` 只嵌入。`"auto"` 和 `"xtb"` 先尝试力场再调用 xTB。 |
| 02 可选 xTB | `ingest.xtb_bin`、`xtb_gfn`、`xtb_timeout_sec`、`xtb_extra_args`、`require_xtb` | 选择可执行程序、方法、超时和额外参数。最后一项为 true 时，xTB 失败会导致该行失败。 |
| 02 识别原始位点 | `ingest.site_elements`、`include_methyl`、`allow_unsaturated_2h_as_1h` | 决定位点表中的元素、甲基和末端 =CH₂ 的处理。普通 C–H 拼接仍检查有效氢数及碳位点资格。这里得到的是片段位点表。 |
| 03 选库 | 顶层 `fragments`、`clean`、`prod_db` | `"input"` 只用本次 CSV 对应结构，含来源库中已有的匹配项。`"all"` 用整个来源库，也可给 ID 列表。将选中片段复制到产物库。**`clean=true` 会删除旧产物库**，示例为 false。 |

[路径与片段范围](../controls/parameters.md#p1) · [片段导入](../controls/parameters.md#p2)

## 04　自动构建核心，逐个构型确定开放位点

```mermaid
flowchart TD
    A["选择 single 或 double<br/>types / join_bond_type"] --> B{"拼接合法且核心未重复？<br/>sanitize / dedupe_cores"}
    B -->|"否"| X["跳过当前连接或候选"]
    B -->|"是"| C["枚举核心 E/Z<br/>enumerate_ez / max_stereoisomers"]
    C -->|"可区分"| D["E、Z 等构型分开处理"]
    C -->|"无新赋值或关闭"| E["沿用当前构型"]
    D --> F{"初始严重碰撞数合格？<br/>initial_clash_scale"}
    E --> F
    F -->|"否"| X
    F -->|"是"| G{"启用核心过滤器？"}
    G -->|"xtb_filter 或 ff_filter"| H{"收敛、连接、立体及适用二面角合格？"}
    H -->|"否"| X
    G -->|"都关闭"| I["枚举可交换的开放位点对<br/>open_bond_type / opposite_units"]
    H -->|"是"| I
    I -->|"无可用对"| X
    I -->|"有"| J["当前构型内合并等价对<br/>dedupe_site_pairs"]
    J --> K["保留全部代表或最远一对<br/>all_sites"]
    K --> L["按类型汇总、排序、截取<br/>pick_mode / pick_seed / max_per_type"]
```

| 步骤 | 对应参数 | 作用与判断 |
|---|---|---|
| 调度核心任务 | `auto_core.workers` | 默认 1，串行。0 自动选择，最多 8 个进程。并行拼接后按顺序去重，逐个构型并行优化和选点，再按枚举顺序汇总。核心进程池在步骤 05 前关闭。 |
| 选核心单元 | `auto_core.types` | `["double"]` 用同一片段的两个副本，`["single"]` 用一份。双单元只尝试两端成键能力匹配的组合。 |
| 指定内部键 | `auto_core.join_bond_type`、`double_bond_only`、`auto_core.splice.sanitize` | `2` 指定 B=B，`1` 指定单键，`0` 按核心两端有效氢数自动判断。旧开关置 true 也指定双键。开启 sanitize 做化学合法性检查。 |
| 核心起始几何 | `auto_core.splice` 内的 `target_bond_length`、`torsion_samples`、`sample_select`、`aromatic_planarity_weight`、`allow_unsaturated_2h_as_1h` | 控制核心键长、单键采样、取向选择、平面惩罚与有效氢规则。与接臂阶段同名字段独立。 |
| 核心去重 | `auto_core.dedupe_cores` | 先跳过对称等价的连接尝试，拼好后再按核心身份去重。此时尚未指定向外延伸的一对位点。 |
| 第一次 E/Z | `auto_core.enumerate_ez`、`preserve_assigned_stereo`、`max_stereoisomers` | 默认保留已赋值立体信息，仅枚举可区分、未赋值的非环双键。关闭保留选项可重新分配非环双键。每个核心最多尝试 32 组原始赋值，再去重筛选，可能少于 32 个构型。 |
| 初始碰撞 | `auto_core.initial_clash_scale`、`auto_core.include_h_contacts`、`max_severe_clashes` | 排除相隔一至两根键的原子对。默认重原子距离小于范德华半径和的 0.50 倍计严重碰撞。超过允许次数则跳过该起始几何。 |
| 优化核心 | `auto_core.xtb_filter.enabled`、`xtb_bin`、`gfn`、`timeout_sec`、`require_xtb` | 逐构型调用外部优化器。示例 `gfn="2"` 使用 GFN2-xTB，`"ff"` 选择 GFN-FF。启用过滤器需有可用的 xTB，单个候选优化失败就淘汰该候选。 |
| 力场选项 | `auto_core.ff_filter.enabled`、`ff`、`max_iters` | 使用 MMFF 或 UFF。与同一步的 xTB 过滤器互斥。两者都关闭则沿用初始坐标，跳过优化后核查。 |
| 优化后核查 | 所启用过滤器的 `max_dihedral_deg`，其余为程序内置检查 | 检查收敛、原子顺序、连接和已定义立体构型。按 1.25 倍共价半径和从坐标推断邻接关系，排查断键和新增键。再检查适用的连接二面角。仅凭坐标不能可靠识别所有键级改变。 |
| 枚举开放位点对 | `auto_core.open_bond_type`、`opposite_units` | 在成形的核心上重新计算对称性。`2` 要求可向外接双键，`opposite_units=true` 要求两个 B 各出一个位点。两点互换后需得到相同的带标记立体分子图。 |
| 合并等价对 | `auto_core.dedupe_site_pairs`、`auto_core.prefer_c2` | 默认每个构型独立去重。开启 prefer_c2 时，同一等价类优先取核心半转拟合 RMSD 最小的一对，再按间距从大到小、位点序号从小到大选代表。未开启时直接按间距和序号选。 |
| 排序限量 | `auto_core.all_sites`、`pick_mode`、`pick_seed`、`max_per_type` | `all_sites=true` 保留该构型的全部代表，false 取最远一对。再按核心类型汇总。`best` 按三维间距降序，`sequential` 沿用枚举顺序，`random` 按种子打乱。每类默认只取 1 项，`"all"` 取消该上限。 |

### 为什么先检查互换，再对位点对去重

先同时标记两个位点，交换两个标记，比较含立体信息的规范 SMILES，判断这一对能否作为对称的左右臂起点。再比较不同位点对的双标记结果，合并等价路径。例如苯环上 6 个位置可组成 15 对，最终保留邻、间、对 3 类。E 核心与 Z 核心各自分组。核心的 C₂ 拟合只用于选代表，最终阈值应用于完整分子。等价位点的具体三维几何可能不同，选一个代表可能影响后续几何筛选。

**让所有合格的不等价位点对都参加拓展**，在现有 `auto_core` 内设置以下字段。若想对照旧路径，把 `dedupe_site_pairs` 改为 false。枚举上限和几何筛选仍然生效。

```json
{
  "dedupe_cores": true,
  "enumerate_ez": true,
  "preserve_assigned_stereo": true,
  "max_stereoisomers": 32,
  "dedupe_site_pairs": true,
  "prefer_c2": true,
  "all_sites": true,
  "max_per_type": "all"
}
```

**手动分支**　删去 `auto_core`，通过 `manual_core.units`、`joins`、`join_bond_type` 固定连接。用 `open_sites` 指定核心连接后剩余位点表里的两个从 0 起算的序号，省略则按规则选点。手动分支跳过自动核心的独立 E/Z 枚举和批量选点。手动双单元使用 `manual_core.splice`、`manual_core.ff_filter`、`manual_core.xtb_filter`，省略时按本段默认值运行。完整连接图可用 `edges[].kind`、`a`、`b`、`order`、`template` 和 `reaction_templates` 表示多臂、闭环、稠合或模板连接，要求零层、非对称、无逐步过滤器和层规则。

[自动核心](../controls/parameters.md#p3) · [手动核心](../controls/parameters.md#p5) · [完整连接图](../controls/parameters.md#p6) · [力场过滤](../controls/parameters.md#p10) · [xTB 过滤](../controls/parameters.md#p11)

## 05–06　按层拓展双臂

```mermaid
flowchart TD
    A["保存核心和起始位点<br/>run_id / layers"] --> B{"symmetric"}
    B -->|"true"| C["当前层选择相同片段与有序模板<br/>fragment_ids / roles / layer_rules"]
    C --> D["先接左臂，再接右臂<br/>splice 与逐步过滤器"]
    D --> E{"整图两臂能否交换？"}
    E -->|"否"| X["淘汰当前路径"]
    E -->|"是"| F{"到达末层？"}
    F -->|"否"| G["选择并验证下一对生长位点<br/>growth_site_strategy"]
    G -->|"可交换，进入下一层"| C
    G -->|"无可用对"| X
    F -->|"是"| I["完整候选 → 终产物 E/Z"]
    B -->|"false"| H["按 L、R 规则先长完左臂再长右臂<br/>零层时直接使用核心"]
    H --> I
```

| 步骤 | 对应参数 | 作用与判断 |
|---|---|---|
| 05 分配任务 | `assembly.layers`、顶层 `run_id` 和 `parallel_runs` | 每个入选的核心构型与位点对，按不同层数各建一次运行。`[1,2]` 分别运行一层、两层，复用该构型的核心坐标。多运行留空编号。顶层并行数控制同时执行的运行数。 |
| 05 记录路径 | `assembly.store_intermediates`、`assess_intermediates` | 保存核心与分步连接来源，正层数时必须保留中间态。可为装配树各中间节点附加默认评分，独立于终产物评估。 |
| 06 选择模式 | `assembly.symmetric`、`layers` | 对称模式要求每臂至少一层。每层左右使用相同片段和相同的接入、延伸模板，并检查能否交换。`layers=1` 表示左右各接一个片段。 |
| 06 选臂 | `assembly.fragment_ids`、`roles`、`layer_rules.both[]`、`L[]`、`R[]` | 全局候选、层内 `fragment_ids` 及 `role` 取交集。示例限定臂为 `["cap"]`，自动核心仍从本批片段库搜索。对称示例两臂共用 `both`。 |
| 06 选位点 | `assembly.min_inner_sites`、`allow_terminal_monotopic`、`growth_site_strategy` | 内层至少需两个可用位点，末层可允许单个位点。`farthest` 按拓扑键数选最远，`first` 取最小原子序号，`all` 枚举不等价接入与生长组合。一层时没有下一处生长位点。 |
| 06 层条件 | `layer_rules.both[]` 内的 `parent_smarts`、`attach_smarts`、`growth_smarts`、`bond_order`、`conjugated` | 依次限定母体位点、新片段接入点、下一生长点、该层键级及共轭要求。末层省略 `growth_smarts`。 |
| 06 成键 | `assembly.splice.bond_type`、`target_bond_length`、`allow_unsaturated_2h_as_1h`、`sanitize` | 对所有臂层限制键级并检查有效氢、化学合法性。初始键长为默认 1.54 Å 时，双键自动以 1.34 Å 起始。 |
| 06 初始取向 | `assembly.splice.torsion_samples`、`aromatic_planarity_weight`、`sample_select` | 采样单键扭转并施加芳香平面惩罚。双键只尝试 0°、180° 平面取向。`geometry` 按几何选，`energy` 有相应过滤器时按优化能量选。 |
| 06 逐步优化 | `assembly.ff_filter` 或 `assembly.xtb_filter` | 每次接臂后可优化并检查连接二面角。子参数同核心过滤器，独立启用。前述 GFN2-xTB 示例只对核心启用 xTB。 |
| 06 搜索预算 | `assembly.sampling_strategy`、`max_splice_jobs`、`max_states_per_layer`、`n_workers`、`chunk_size` | 分组轮转或按枚举顺序调度。分别限制每轮实际接臂尝试数、每层中间态数、轮内并行数和批大小。对称拓展调度一对至少需两次拼接预算。 |

[运行和预算](../controls/parameters.md#p4) · [双臂层规则](../controls/parameters.md#p7) · [逐层条件](../controls/parameters.md#p8) · [拼接几何](../controls/parameters.md#p9)

## 07–09　终产物、核验与导出

```mermaid
flowchart TD
    A["完整候选<br/>final.workers / final.chunk_size"] --> B["按路径枚举 E/Z，逐构型优化<br/>final.enumerate_ez / ez_ff / ez_xtb"]
    B --> C["按结构身份分组，限制构象数<br/>max_conformers_per_product"]
    C --> D{"需跳过库内已有合格结构？<br/>dedupe_against_db"}
    D -->|"是"| X["跳过候选"]
    D -->|"否"| E["可选力场松弛并评分<br/>final.assess"]
    E --> F{"最终二面角、对称性检查合格？"}
    F -->|"否"| X
    F -->|"是"| G["每组择优"]
    G -->|"reject"| H["按 store_rejected 决定是否写库"]
    G -->|"pass 或 warn"| I["限量写入产物库<br/>max_products"]
    I --> J{"逐条来源回放成功？"}
    J -->|"否"| K["报告校验错误"]
    J -->|"是"| L["按需去重、分组导出<br/>unique_structures / merge_runs"]
```

| 步骤 | 对应参数 | 作用与判断 |
|---|---|---|
| 07–08 并行调度 | `final.workers`、`final.chunk_size` | 每次运行独立调度终产物，默认串行，每包上限 16。小批次自动减小任务包，按原顺序汇总。 |
| 07 第二次 E/Z | `final.enumerate_ez`、`max_stereoisomers` | 保留已指定构型，处理新键以及拓展后才可区分的原有双键。上限按完整路径计，默认 16，示例 32。有新赋值时可单独启用 `final.ez_ff` 或 `final.ez_xtb` 再优化，默认都关闭。 |
| 07 构象分组 | `final.max_conformers_per_product`、`dedupe_against_db` | 同批中相同结构最多取前 4 个候选参与评分，只有一条路径就只评一个。库内去重开启时跳过已有合格结构，写入前再查一次。 |
| 08 终产物松弛 | `final.assess.relax`、`relax_radius`、`relax_max_iters` | 可选力场松弛，控制可移动原子范围和迭代次数。未收敛或双键立体翻转时保留原坐标并记录 `RELAX_FAILED`。 |
| 08 基础筛选 | `final.assess.allowed_elements`、`allow_radicals`、`allow_charges`、`max_abs_charge` | 检查元素、自由基、电荷许可和电荷绝对值上限。 |
| 08 碰撞与平面性 | `final.assess` 内的 `vdw_scale_clash`、`vdw_scale_14`、`vdw_scale_severe`、`include_h_contacts`、`max_clashes`、`max_severe_clashes` | 设置普通、1–4 和严重碰撞距离阈值及计数规则。严重碰撞超限会拒绝，普通碰撞超限给提示。 |
| 08 几何与共轭 | `final.assess` 内的 `aromatic_ring_rmsd_max`、`double_planarity_max`、`junction_dihedral_max`、`plane_tolerance`、`min_pi_atoms`、`min_pi_fraction` | 检查芳环、双键、连接扭转及连续 π 子图。`plane_tolerance` 用于平面比例统计。二面角警告阈值与过滤器的硬阈值分开。 |
| 08 合成相关提示 | `final.assess` 内的 `max_sascore`、`reject_sascore`、`max_undefined_stereo`、`max_small_rings`、`use_pains`、`use_brenk` | 设置 SA 警告和拒绝阈值，检查未定义立体、小环、PAINS 和 Brenk 命中。 |
| 08 评级 | `final.assess.weights`、`pass_score`、`warn_score` | 按合法性、位阻、平面性、合成相关指标加权。硬失败为 reject。其余达到通过分且无重要警告为 pass，否则为 warn。`warn_score` 只记录。 |
| 08 最终复查 | `final.core_max_dihedral_deg`、`arm_max_dihedral_deg`、`verify_3d_c2`、`c2_3d_tolerance` | 用最终坐标检查对应连接角。两项硬阈值均默认关闭。对称模式重新验证两臂可交换，可再要求重原子绕轴旋转 180° 后最小拟合 RMSD ≤ 0.5 Å。失败候选在择优前移除。 |
| 08 择优入库 | `final.max_products`、`store_rejected` | 每组选择最佳构象，按每次运行的合格产物上限入库。可保存评分拒绝项，早期已淘汰路径不会补存。 |
| 09 回放 | 自动执行，无开关 | 对本批每条非拒绝终产物记录按来源重建，检查身份一致性。先回放，再合并。 |
| 09 导出 | `output.unique_structures`、`merge_runs`、`csv`、`sdf`、`png`、`summary_json` | 前者按结构身份择优，后者决定多个运行是否共用一组文件。分别写表格、三维坐标、最多 12 个二维预览和运行汇总。导出不改写数据库中的路径。 |

[终产物处理](../controls/parameters.md#p16) · [结构评估](../controls/parameters.md#p12) · [评分权重](../controls/parameters.md#p13) · [输出参数](../controls/parameters.md#p14)

## 每阶段涉及多少项参数

按[参数手册](../controls/parameters.md)的字段组统计，共 16 组、172 个说明条目。相同规则用于多个阶段时只列一次。展开不同父级下的同名字段后，[路径表](../controls/parameters.csv)共有 262 条完整路径。以下为可用项数，包含可选项、对象入口和兼容旧名，无须全部填写。

| 首次涉及的步骤 | 手册分组及项数 | 小计 |
|---|---|---:|
| 01–03 文件、片段与选库 | 顶层 16、导入 19 | 35 |
| 04 自动或手动核心 | 自动核心 22、手动核心 10、显式边 5 | 37 |
| 04、06、07 各自的几何设置 | 拼接 7、力场过滤 4、xTB 过滤 6 | 17 |
| 05–06 双臂运行与搜索 | 组装 18、按臂指定规则 3、单层规则 7 | 28 |
| 07–08 终产物处理 | 终产物 15、结构评估 28、评分权重 4 | 47 |
| 09 导出和通用说明 | 导出 6、说明及注释 2 | 8 |

## 对照运行与结果核查

在仓库根目录运行以下命令。需要可执行的 `xtb`。使用无需 xTB 的示例时，将三条命令里的文件名统一替换为 `double_symmetric_l1_full.json`。

```bash
python scripts/run_assembly_from_control.py controls/double_core_ez_xtb.json --validate-only
python scripts/run_assembly_from_control.py controls/double_core_ez_xtb.json --quiet
python scripts/audit_double_l1.py controls/double_core_ez_xtb.json
```

本次用仓库自带片段在独立输出目录对照。两组均为一层，保留全部不等价位点对且不限制每类数量。表中箭头表示从保留等价路径改为按构型去重。

| 控制文件 | 拓展运行数 | 回放核验记录数 | 独立终产物 | 新版评级 |
|---|---:|---:|---:|---|
| [双片段输入，核心 GFN2-xTB](../controls/double_core_ez_xtb.json) | 8 → 5 | 12 → 6 | 6 → 6 | 6 warn |
| [五片段输入，力场示例](../controls/double_symmetric_l1_full.json) | 18 → 6 | 102 → 49 | 49 → 49 | 12 pass、37 warn |

两组的前后 InChIKey 集合各自完全一致。xTB 示例的 5 次运行包含 2 个 E 核心位点方案、2 个 Z 核心位点方案，以及 1 个核心阶段还没有可指定 E/Z 的方案。后者拓展后产生两个不同构型。独立核验脚本适用于双单元、全双键、对称一层任务。通过回放和核验只说明结构记录一致，不能证明实际可合成。

查看 `summary.json` 可定位数量变化。

- `core_preparation.requested_workers` 记录配置值，`core_preparation.workers` 记录核心阶段的进程数上限。
- `core_preparation.structures → variants → accepted` 依次为进入枚举的核心数、不同构型数、通过核心筛选的构型数。
- `raw_site_pairs` 减去 `equivalent_site_pairs_removed` 得到代表数。`site_pairs` 已经过 `all_sites` 的选择，`selected` 再计入 `max_per_type` 限量。这四项也位于 `core_preparation`。
- `runs[].core.ez` 给出核心的实际构型标签。`skipped_runs` 记录未入选的异常和失败原因。检查 `core_preparation.stereo_truncated`、`runs[].stats.stereo_truncated` 和 `conformer_truncated` 判断枚举或构象是否被截断。
- `verified_records` 是合并前核验通过的记录数，`redundant_records` 是导出去重减少的记录数，`products` 是最终导出数。

实现入口见 [终产物并行调度](../src/molassembly/finalization.py)、[控制文件调度](../src/molassembly/control.py)、[核心预处理](../src/molassembly/core_preparation.py)、[位点与对称拓展](../src/molassembly/symmetric.py)、[终产物筛选](../src/molassembly/selection.py) 和 [组装与入库](../src/molassembly/assembly.py)。
