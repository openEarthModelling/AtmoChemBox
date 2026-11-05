# 架构审视报告 — kpp-cantera-converter_geoschem

日期 2026-10-29 · HEAD `4abcb0f` · 方法：graphify 知识图（graphify-out/GRAPH_REPORT.md，5646 节点 / 8293 边 / 313 社区）+ tgrep 全库引用清点 + 核心文件全文阅读（writer / transformer / rate_solver / rate_detectors / wrf_preprocess / base / config / CLI / chamber_postprocess）+ 两个引用清点子任务（文件级、custom_rates 边界级）。

基线：`pytest tests/` 在 HEAD 收集 469 项全部通过；工作树干净（仅未跟踪 `.tgrep/`）。

---

## 1. 项目现状（一段话总结）

三条机制线已冻结并产出论文资产：**GEOS-Chem fullchem v14.5.0**（965 反应 / 357 物种，第 32 个机制，含 TUV-x 光解映射与 N-ledger 审计）、**WRF-Chem 30 机制**（chemmechsim 方言，Batch8 重冻结，air 解引用到 N2/O2/H2O 载体集）、**MCM isoprene**（第 31 个）。气相速率按 **6 类 gc-\* 合并分类**（gc-troe-branch 95、gc-jpl 13、gc-rational-M 14、gc-arr-mobius 10、gc-ho2ho2 1、gc-tunneling-plus 2）仅由 **Julia（julia_runner/src/GEOS_Chem/GEOS_Chem_Gas.jl → ChemMechSim.jl）** 实现并验证；异相 64 函数 / 6 个 gc-het-\* 家族的转换基础设施齐备。转换器本体 4 段管线（Aggregate → Parse → Transform → Write）+ 32 气相 / ~40 WRF / 64 异相注册表 + WRF 方言预处理层，测试 469 项全绿。

## 2. 优雅的核心（先说好的）

- **4 段管线职责清晰**，graphify 确认无 import 环。
- **注册表插件模式**（base.py 的 REGISTRY + geoschem/wrf/heterogeneous 自动注册）是本项目最好的一块：加函数 = 加一个 extractor + 一行注册，测试模板化。
- **wrf_preprocess.py 是"被隔离的疫区"而非病灶**：40 个正则、11 个方言修复族全部集中在 796 行一个文件里，docstring 即变更日志，且有 test_wrf_preprocess / test_wrf_air_deref / test_wrf_brace_annotated_rows 三重测试钉死。补丁密度高但**没有扩散**——这是方言适配层的正确形态。
- **对数线性化检测器**（ArrheniusDetector 用 ln k 对 1/T、ln T 取系数）在数学上干净。
- **ExactFloat 全精度契约**（base.py:26-38）：双精度制有文档、有理由（repr 往返 vs {:.4e}）。
- **engine 方言 + 对称守卫**：ICNOO 失控氮源的教训被固化成 `abs(reacs-prods) < 1e-12` 守卫和双引擎语义，配 test_writer_catalyst_modes。

## 3. 补丁味排序（Top 5，附最小重构方案）

### P1 · 三语言速率层 + 三模拟器 —— 已死的运行时层（最重）

**现象**：同一套速率逻辑存在三份实现 + 三个模拟器：

| 层 | 位置 | 状态 |
|---|---|---|
| Python 旧 14 类 | `custom_rates/geoschem.py`（689 行） | 被 6 类合并分类取代，registry CLAUDE.md 自述 "frozen legacy, will not be updated" |
| C++ 全套移植 | `cpp/custom_rates_cpp/`（35 文件）+ `cpp/cantera_sim_cpp/`（11 文件，完整 C++ 模拟器） | 2026-05 手写实验，**全库零引用**（无代码/测试/脚本/README/CLAUDE.md/CI 提及；设计文档只在被 gitignore 的 docs/superpowers/ 里） |
| Julia | `julia_runner/src/GEOS_Chem/GEOS_Chem_Gas.jl`（6 类合并分类） | **唯一验证过的运行时**（ChemMechSim.jl，论文盒子来源） |
| Python 模拟器 | `cantera_sim/`（1407 行）+ 根 `cantera_sim.py`（CLI 壳） | 与伴生仓库 cantera-simulator 是**分叉**（5 模块中 3 个已漂移）；3 个测试 + fixcit/small_strato 管线仍在用 |

**为什么是补丁**：graphify 的超边 "C++ sources built into the geoschem_rates static library" 直接暴露了三语言重复。速率物理的正确性以 Julia 为准，但 Python/C++ 副本仍在诱惑未来的维护者去"顺手修一下"——漂移不是风险，是既成事实（伴生仓库 custom_rates 已漂移）。
**方案**：删（见 §4A/§4B）；`cantera_sim/` 与根 CLI 作为一组决策（fixcit 管线依赖）。

### P2 · FalloffDetector 哨兵参数回退 —— 仍上膛的"静默错误科学"

**现象**：`rate_detectors.py:455-463` —— 符号匹配失败但极限存在时，回退路径**猜**一个 Troe：`Fc = F(T=300)`、`T3=T1=T2=1e30` 哨兵；且简化-Troe 分支（:418）硬套 `N = 0.75 − 1.27·log10(Fc)` —— 这正是 registry CLAUDE.md 明令**禁止**代入 GC 家族的公式（Fortran 对多数家族硬编码 N=1）。
**已造成的 bug**：41 行退化 Troe 输出在 Cantera 中 k≈0（gc-troe-branch 合并的直接动因）。目前靠注册表在检测器**之前**拦截 GC/WRF 家族来绕开，但任何**未来**走到该回退的新表达式都会再次静默产出错误速率——枪还在，只是绕着走。
**方案（最小）**：回退分支改为 `return None`（落入 MCMCalculated 的 calculated 原始串，可见、可审计），删除哨兵参数路径；先跑 census 确认现役 32 份冻结 YAML 无一行依赖该回退（预期为零——GC/WRF 全部注册表拦截、MCM 有自己的检测路径），再删。半天工作量，纯减法。

### P3 · 方程字符串手术 —— ≥9 处 `split/partition + 子串检查 + 重拼`

**现象**：transformer.py 内 ≥6 处对方程**字符串**做手术（modifiers :455、needs_m :464、falloff `(+M)` :475、RO2 伪三体 :487，全是 `split('=>')` + `' M ' not in eq and not eq.endswith(' M')` 式判断 + 重拼）；writer.py `parse_side/format_side`（:50-89）把 transformer 刚拆过的方程**再解析一遍**；chamber_postprocess.py 整文件是对已产出 YAML 的逐行文本手术；writer.py:157-165 用正则改写已 dump 的 YAML 锚点名。
**已造成的 bug**（该模式的历史产出）：尾部 `*0.67` 丢失（→ `_hoist_trailing_rate_coef` 补丁）、尾部 `*NUMDEN` 丢失（→ `_promote_numden_rate` 补丁）、分号粘连标签吞行（→ wrf_preprocess 再缓冲补丁）。
**方案（最小）**：在 transformer 出口引入一个 `Equation` 数据类（reactants/products 各一个 `dict[str, float]`），6 处手术全部改为结构化操作，writer 删掉 parse_side/format_side 直接消费结构体；字符串只在最终序列化时出现一次。改动面 transformer.py + writer.py，现有 469 项测试 + 冻结字节 diff 做守门。约 2 天。

### P4 · 隐藏全局 `_wrf_active` + 模块级补丁修"上游丢因子"

**现象**：`wrf_preprocess.py:70` 设模块级全局 `_wrf_active`，transformer.py 两处（:155-159、:345-348）用 try/except ImportError **内联** import 来读它——方言状态靠跨模块隐式全局传递，且"每进程一次转换"是隐含假设。同时 transformer.py:18-56 两个模块级正则（`_hoist_trailing_rate_coef`、`_promote_numden_rate`）在解析**前**修补上游丢掉的尾部因子，与 wrf_preprocess 的 `_TRAILING_COEF`（:267）构成**三个同型 hoister**。
**根因**：方言不是参数而是环境；尾部因子在分词处被丢，却在下游三处分别打补丁。
**方案（最小）**：`wrf_preprocess()` 返回 `(text, WrfDialect)` 或让 CLI 把一个 `ConversionContext` 传给 transformer（`convert_catalysts` 已经这样传了，照抄即可），删全局与两处内联 import；三个 hoister 合并为一个带测试的共享工具（治本——让分词器保留尾部因子——动 Lark 提取层，可缓）。

### P5 · 一致性小补丁群（入口漂移 / 空气常数 / 精度双轨）

- **入口漂移**：CLI（kpp_cantera_converter.py:206-208）有 WRF 预处理 + `--engine` + `--no-species-thermo`；库入口 `__init__.convert_kpp_to_cantera` **三者皆无** —— 同一 WRF 输入从两个门进去产出**不同** YAML。库入口仅 `tests/test_comment_preservation.py` 引用。方案：CLI 改调库函数、库函数补齐三参数（或删库入口并改那一个测试）。
- **空气成分两套约定**：`rate_solver.py:74-75`（N2=0.78M、O2=0.21M）vs `wrf_preprocess.py` 折叠常数集（`_O2_FOLD_VALS={0.21,0.20946,0.2095}`、`_N2_FOLD_VALS={0.78084,0.7809,0.78}`、`_divide_leading_constant(..., 0.20946)`）。方案：单一 `air_fractions.py` 常量模块，两处引用。
- **精度双轨**：ScientificFloat 4 位小数是**默认**、ExactFloat 全精度是**按构建器开启**——YAML 精度取决于哪条路径产出该行。方案（低优先、动冻结字节）：ExactFloat 设为速率参数默认 → 重冻结 + diff 报告。记入 §5 冻结债。

### 小项（顺手清单，不单列方案）

`base.py:218-224` 不可达 fallback（所有注册项都有 extract_params）；`SunPowerPhotolysisDetector` 死分支（rate_detectors.py:220-223）；裸 `except:` ×≥4（rate_solver.py:555、writer.py:363、rate_detectors 多处）；`'PROD': 1.0` 与自动物种 `['O2','N2','H2O','M','PROD']` 隐式注入（transformer.py:293,376）；CLI `sys.path.append('.')`（:20）；`chamber_postprocess.py` 是 FIXCIT 专用工具却住在转换器包里（建议迁 cantera_runner/examples/fixcit）；`cantera_runner/examples/fixcit/src/reaction_flux_graph.py:271` 硬编码旧目录布局 `repos_dir/"cantera-simulator"`；`docs/superpowers/` 被 gitignore 却有 1 个文件被跟踪（不一致）。

## 4. 删除清单（逐项附引用证据）

### 4A · 旧 14 个 gc-\* Python 类（用户已决定：直接删）

`custom_rates/geoschem.py`（689 行）承载全部 14 对 Data+Rate（**实际是 14 对，根 CLAUDE.md:72 写的 "15 classes" 本身已过期**）。边界清点结论：

**引用面 = 一行代码**。全库对 `custom_rates.geoschem` 的唯一 Python 入边是 `custom_rates/__init__.py:4` 的 `from .geoschem import *`（第 3 行 `from .generic import *` 保留）。零测试 import、零参数化引用（`tests/test_geoschem_rate_registry.py:17` 仅 docstring 提及"frozen legacy"，按 registry CLAUDE.md 设计上就不碰它们）。`cantera_sim/config.py:31` 的 `custom_rates_module='custom_rates'` 走包 `__init__` → 删掉那一行 import 后包仍可正常加载（generic + geoschem_heterogeneous 都在）。

**发射面重叠仅 2 类，且 Julia 已实现**：现注册表发射的 6 类新分类中，`gc-ho2ho2`（1 行）与 `gc-tunneling-plus`（2 行）恰有同名 Python 类（schema 键一致），其余 4 类（gc-troe-branch 95 / gc-jpl 13 / gc-rational-M 14 / gc-arr-mobius 10）**从来只有 Julia 实现**（`julia_runner/src/GEOS_Chem/`，含 GcHo2ho2/GcTunnelingPlus 结构体与 YAML 加载分发，gas/laws.jl:177/194 + gas/parse.jl:177-196；2026-11-05 家族化重组前的单文件行号 :690-696）。删除 Python 副本 = 语义完全不变（Julia 是唯一运行时）。14 类中另外 12 类的 type 字符串已无任何现行发射路径。

**YAML 审计**：全库只有 3 个 YAML 含 `type: gc-`。`julia/mechanisms/geoschem_fullchem_tuvx.yaml`（现行，135 行全部为 6 类新分类，无旧类型串；2026-11-01 起该文件位于 `mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml`（同日再迁入家族子目录））；`examples/geoschem_fullchem/output/fullchem.yaml` + `fullchem_gas.yaml`（**过期重冻结前产物**，引用全部 12 个已退役类型串 + 旧 falloff 行，全库无任何东西加载它们——对账测试是在 tmp/ 里现转换的）。→ 这两个过期 YAML 列入 §4B 删除；顺带 `geoschem_sim.yaml`/`geoschem_sim_fixed.yaml` 指向不存在的路径（现在就是坏的）。

**`custom-geoschem` 占位的裁决：建议保留**。它不是旧类映射，而是"未注册 Fortran 函数"的注册表回退通道（`rate_solver.py:353-362`、`:439-455` → `transformer.py:747-759` → `writer.py:433-446` 发 `A=0` + `geoschem-function/args` 元数据）。全部 32 份冻结 YAML 中出现 **0 次**——现行机制零依赖，但它是未来 GEOS-Chem v14.6+ 新函数的可见安全网（宁可 A=0+具名元数据，不可静默漏行）。与旧类删除正交。

**测试零删除**；唯一测试改动是 `test_geoschem_rate_registry.py:17` docstring 里 "frozen legacy classes" 措辞过期（顺手改）。**不得触碰的计数断言**：`EXPECTED_FUNCTIONS==32`、`test_custom_classes_are_exactly_six`、异相 64 项、对账 965 反应。

**文档同步**：根 CLAUDE.md:72（"15 classes" bullet）、:105-108（"Adding a New Rate Function" 第 2-3 步指向本仓库与伴生仓库的 custom_rates/geoschem.py）、:121（companion "mirrors"）；`custom_rates/CLAUDE.md` 的 File Structure 与 "Adding a New GEOS-Chem Rate Class" 节；`parsers/rate_registry/CLAUDE.md` 的 "Never assert against custom_rates/** — frozen legacy" 行（删除后该约定对气相类失效，仅剩 het 家族仍适用）。

**伴生仓库漂移摘要**（按共识不动它，仅记录）：伴生 `custom_rates/geoschem.py` 与本仓库**逐字节相同**（冻结在合并前状态）；`generic.py` 已分叉（缺 `ExternalInputPhotolysis`，本仓库 fixcit 工作新增）；伴生无 geoschem_heterogeneous 包、无任何 6 类新类型串。删本仓库副本后，伴生那份旧副本只能加载上述过期 YAML，永远加载不了新转换产物——预期的分叉结局。伴生 HEAD `0b047dc` 另有 cantera_sim 三文件的未提交修改（不在 custom_rates/，属模拟器侧漂移，仅记录）。

### 4B · 引用清点证实零引用（SAFE-DELETE）

| 目标 | 证据 | 备注 |
|---|---|---|
| `cpp/`（47 个跟踪文件：cantera_sim_cpp 11 + custom_rates_cpp 35 + CMakeLists） | 全库 grep：代码/测试/脚本/README/CLAUDE.md/Julia **零引用**；无 CI、无根 Makefile/Slurm 调它；设计文档只存在于被 gitignore 的 docs/superpowers/plans/ | 2026-05 手写实验，已被 Julia 运行时取代；磁盘上另有 33M 未跟踪 build/ 产物（不入库，删源即弃）。git 历史永远可找回 |
| 根 `test_three_body.py`（135 行） | 零引用；且**模块级 `ct.Solution` 在收集期抛 CanteraError**——裸 `pytest`（不带 tests/ 参数）会**整场中止** | 删除即修 bug：让裸 pytest 恢复可跑 |
| `examples/full_config_template.yaml` | 全库零引用 | — |
| `examples/geoschem_fullchem/output/fullchem.yaml` + `fullchem_gas.yaml` | **过期重冻结前产物**：引用全部 12 个已退役类型串（gc-nit-alk 42、gc-ro2-no-additional-carbon 12、gc-epo 12、gc-jpleq 9 …）+ 旧 falloff 行；全库无任何东西加载它们（对账测试在 tmp/ 现转换）；用现 HEAD 重生成即得纯 6 类新分类 | 可再生数据，需要示例产物时随时重转 |
| `examples/geoschem_fullchem/geoschem_sim.yaml` + `geoschem_sim_fixed.yaml` | 两个模拟配置指向不存在的路径 `examples/geoschem_fullchem/fullchem_gas.yaml`（**现在就是坏的**），且其 `custom_rates_module: "custom_rates"` 配旧 YAML 的组合在旧类删除后同样失效 | 坏配置；删除（或待 geoschem 模拟示例重写时再造） |

### 4C · 需用户裁决（DECIDE，附证据）

| 目标 | 证据 | 权衡 |
|---|---|---|
| `cantera_sim/` + 根 `cantera_sim.py`（作为一组） | 3 个测试（chamber_environment_events、constant_sun_environment、disable_reactions）+ fixcit 与 small_strato 两条示例管线 + README.md:21 依赖；与伴生仓库已漂移（5 模块中 3 个不同） | 若 Python 模拟路径退役 → fixcit 管线断；若保留 → 建议明确它以伴生仓库为准、本仓库只留示例调用 |
| `summary.md`（603 行中文 WRF 台账） | 2 个文件引用它作为依据来源（scripts/census_negative_ea.py:4、tests/test_wrf_negative_ea_anchors.py:1"closes summary.md §7 flag ②"） | 工作台账；要么保留、要么迁 docs/ 并把两处引用改指新位置 |
| `scripts/audit_batch8_shift.py` | 仅 summary.md 引用；一次性审计（89 处偏移已全部归因关闭） | 已完成任务，可删 |
| `scripts/census_negative_ea.py` | 仅 summary.md 引用（§7 flag ② 的配套） | 台账配套工具，随 summary.md 一起裁决 |
| `tools/figure_qa/audit_figure_collisions.py`、`audit_pdf_text.py` | 仅 figure_qa/README.md 引用 | 图件 QA 工具，论文期建议保留 |
| `cantera_runner/examples/mcm/` 生成的 `*_converted*` / `*chamber*` YAML 变体 | 可再生转换产物混在输入目录 | 数据快照，建议随 §5 重冻结策略统一处理 |
| `docs/superpowers/specs/2026-04-23-heterogeneous-conversion-design.md` | gitignore 与跟踪状态不一致（目录被忽略、此文件被跟踪）；内容与现行实现一致 | 保留（异相设计唯一在库文档）或修正 .gitignore 策略 |

**明确保留**（引用清点证实载重）：`scripts/tuv_photolysis.py`（4 脚本 + 2 测试 + Julia 引用）、`figure_qa/audit_panel_alignment.py`（7 个绘图脚本 import）、全部绘图脚本（活跃论文图）、`examples/geoschem_fullchem/`（8 个测试文件的规范输入）、`cantera_runner/examples/fixcit/`（4 测试覆盖）、`julia_runner/`、`plot_wrf_box_all.py`（看似孤儿但与 HEAD 同日提交，是活跃论文图驱动）。

## 5. 冻结债登记（"与时俱进"路线下，何时需要重冻结）

1. **本次纯删除**：不动生成器行为 → **无需重冻结**。执行时以"删除前后重生成一份 GEOS-Chem + 一份 WRF YAML，字节 diff 为空"作为科学中性抽查。
2. **P2（FalloffDetector 回退删除）**：census 预期不变；若 census 意外变化 → 按 1 的抽查流程 + diff 报告。
3. **P5 精度统一（ExactFloat 默认）**：改冻结 YAML 字节 → 需重冻结 32 份 + diff 报告 + 盒子 A/B 抽查 + 受影响图重生成。**低优先，单独立项**。
4. `.gitignore` 增加 `.tgrep/`（全局规则：永不提交索引）。

## 6. 执行计划（获批后，main 分逻辑提交）

1. **§4B 零引用删除**：`git rm -r cpp/ test_three_body.py examples/full_config_template.yaml examples/geoschem_fullchem/output/fullchem.yaml examples/geoschem_fullchem/output/fullchem_gas.yaml examples/geoschem_fullchem/geoschem_sim.yaml examples/geoschem_fullchem/geoschem_sim_fixed.yaml`
2. **§4A 旧 14 类**：删 `custom_rates/geoschem.py` + `custom_rates/__init__.py:4` 那一行 import（Python 波及到此为止）；同步根 CLAUDE.md / custom_rates/CLAUDE.md / parsers/rate_registry/CLAUDE.md / test_geoschem_rate_registry.py:17 docstring
3. `.gitignore` 增 `.tgrep/`
4. §4C 中用户点名的项
5. 每步后 `pytest tests/`（基线 469 全绿）+ GEOS-Chem 与一份 WRF 机制重生成字节 diff（科学中性抽查）；裸 `pytest` 恢复可跑作为 §4B 的验证信号

---

## 7. 执行记录（2026-10-29，全部完成）

用户裁决：§4A/§4B 全部执行；§4C —— cantera_sim 保留并声明以伴生仓库为准；summary.md 迁 docs/ 改引用；audit_batch8_shift.py 与 census_negative_ea.py 删除；figure_qa / mcm 变体 / 异相设计 spec 保留。

| 提交 | 内容 |
|---|---|
| `fb1cb1b` | §4B 零引用删除（cpp/ 47 文件、test_three_body.py、full_config_template.yaml、两个坏 sim 配置；未跟踪的 output/*.yaml 顺手清盘）——裸 pytest 恢复 472 收集 |
| `b7046d1` | §4A 旧 14 类删除 + `__init__.py` 一行 import + 4 处文档同步 |
| `d0b8888` | .gitignore 补 `.tgrep/` |
| `1915cde` | §4C：summary.md→docs/、两个已完成审计脚本删除、cantera_sim 权威声明（CLAUDE.md + 包 docstring） |

验证：每步 `pytest tests/` 469 全绿；GEOS-Chem fullchem 与 WRF cbm4 删除前后重生成**字节一致**（生成器行为零变化，无需重冻结）。`custom-geoschem` 占位保留（32 份冻结 YAML 零依赖，作为未来未注册函数的可见安全网）。

P2–P5 重构（FalloffDetector 哨兵回退、Equation 数据类、dialect 显式传参、入口统一/空气常数/精度默认）**未执行**——按共识仅列方案，留待后续单独立项。

> **2026-11-01 结构重组追记**：本报告为 2026-10-29 时点记录。§4B/§4C 及正文出现的 `examples/geoschem_fullchem/` 路径当日已随上游源整体迁移——12 份源文件现馆藏在 `origin_mechanisms/geoschem_14.5.0/`（逐文件 md5 溯源见该目录 NOTES.md），`examples/geoschem_fullchem/` 目录已不存在；`julia/mechanisms/` 同日整体迁至顶层 `mechanisms/`（字节不变）。同日晚间双运行器重组：`julia/` → `julia_runner/`（内分 src/drivers/test/fixtures/data），正文提及的 `julia/xxx.jl` 按此对照；`custom_rates/geoschem.py`、`cantera_sim/`、根 `cantera_sim.py`、`examples/` 现均位于 `cantera_runner/` 下（`custom_rates/geoschem.py` 本身已按 §4A 删除）；`scripts/plot_*.py` 等运行器侧工具移入 `tools/`。

> **2026-11-05 src 家族化重组追记**：`julia_runner/src` 当日按机制家族重组（规格 `RESTRUCTURE_PLAN.md`）：`GeosRates.jl`→`src/GEOS_Chem/GEOS_Chem_Gas.jl`（模块 `GEOS_Chem_Gas`，shard `gas/{laws,symbolic,parse}.jl`）、`GeosHetRates.jl`→`src/GEOS_Chem/GEOS_Chem_Het.jl`（模块 `GEOS_Chem_Het`，shard `het/*.jl` + 托管 env 模块 `GEOS_Chem_State.jl` 与 `state/*.jl`）、`WrfRates.jl`→`src/WRF_Chem/WRF_Chem.jl`（模块 `WRF_Chem`，平铺 `laws/symbolic/parse.jl`）；正文提及的旧单文件路径/模块名按此对照。
