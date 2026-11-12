# ChemMechSim.jl 演进提案 —— 来自 julia_runner 一线使用的反馈

**日期**：2026-11-06（v3，同日修订）
**作者视角**：julia_runner（本仓库的机制运行时）维护侧
**背景**：2026-11-05 src 家族化重组 + 2026-11-06 photolysis 共享核抽取（main = `c249c2e`）完成后，runner 与 ChemMechSim.jl 库的边界第一次被完整地照亮。这两次重构中，凡是"费了大劲才解决"的问题，追到根上几乎都是**库缺一个原生能力，runner 只好用绕路手段补**。本文把这些绕路手段逐条列出来，对应的库修改共 5 条提案，每条按「修改方案 / 修改原因 / 修改后的模拟器变化」三段展开，附现状代码走读与验证思路。

**修订记录**：
- v4（2026-11-06 下午）：**实施定案**——对本文件完成实施 grilling（2 轮 12 决策点全部落定）：P5 搁置，批次 1（P2→P1 + 参考思路 #1）即刻实施，P3/P4 待专项 grilling。定案全文与勘察事实 F1–F10 见文末「实施定案纪要（v4）」，与前文冲突处以纪要为准（含 P1 节动机修正：MCM 亦焊在覆写上，F9）。
- v3（2026-11-06）：P4 撤回 `limiting_educt` 库字段——经奥卡姆检验（"字段要进 ReactionData 必须改变通用行为"），它纯属性速率侧元数据（不改装配/账本/lowering），自定义速率携带物种名参数即可完整表达（wrf-peroxy 先例）；限制物语义改为家族侧 het-param 直携带物种名（`kii-limiting: H2O2`）。由此确立**速率侧/账本侧边界**：速率怎么算归家族自定义速率，账怎么记（净化学计量、状态归属）归库——`rate_educts` 是 P4 里唯一账本侧、也唯一需要动库的部分。
- v2（2026-11-06）：① 删除原 P3（`AbstractPhotolysis`）——经讨论决定不为光解动 ChemMechSim.jl，2026-11-06 落地的入口预载契约即终态方案；② 原 P4（kinetic-order）由"声明式"改为**覆盖式**语义（缺省一切按计量数，`kinetic-order` 键只做覆盖）；③ 后续提案顺次重编号。

---

## 目录

- [总览表](#总览表)
- [先搞清楚：runner 和库是怎么分工的](#先搞清楚runner-和库是怎么分工的)
- [P1 · 三体反应的 `default-efficiency` 原生支持](#p1--三体反应的-default-efficiency-原生支持)
- [P2 · 物种名允许下划线：删掉 `_parse_terms` 猴补丁](#p2--物种名允许下划线删掉-_parse_terms-猴补丁)
- [P3 · kinetic-order：按计量数缺省、可覆盖的反应阶](#p3--kinetic-order按计量数缺省可覆盖的反应阶)
- [P4 · rate-only educt：规定浓度的质量作用项](#p4--rate-only-educt规定浓度的质量作用项)
- [P5 · `validate_elements` 载入闸](#p5--validate_elements-载入闸)
- [参考思路](#参考思路)
- [实施路线图建议](#实施路线图建议)
- [实施定案纪要（v4）](#实施定案纪要v42026-11-06)

---

## 总览表

| # | 提案 | 动库的哪一块 | 解决的 runner 侧痛点 | 风险 | 优先级 |
|---|------|------------|--------------------|------|--------|
| P1 | `default-efficiency` 原生支持 | `cantera_yaml.jl` 内置三体/falloff parser | 删掉整组三体覆写，消除"加载 WRF 机制必须 include WRF_Chem"的残余耦合 | 低（纯 parser 语义） | ★★★ |
| P2 | 物种名允许 `_` | `cantera_yaml.jl` `_parse_terms` 正则 | 删掉库函数替换（猴补丁），include 任意次都安全 | 极低（放宽是严格超集） | ★★★ |
| P3 | `kinetic-order` 覆盖键 + 折算集中化 | loader + lowering 核心语义 | "忘了乘 6.02e17"整类 bug 灭绝；表观阶 ≠ 计量阶的行获得显式表达 | 中（动 ODE 语义） | ★★ |
| P4 | rate-only educt | `ReactionData` 结构 + lowering | het 冻结不再需要物理删 educt；YAML 携带真实化学计量 | 中高（动 ODE 语义） | ★★ |
| P5 | `validate_elements` 载入闸 | `load_mechanism` 可选校验 | runaway-N 类事故在加载点拦截 | 极低（opt-in） | 搁置（v4） |

---

## 先搞清楚：runner 和库是怎么分工的

```
                    ┌──────────────────────────────────────────┐
                    │  ChemMechSim.jl（库，另一个仓库）          │
                    │  · YAML → 机制对象（load_mechanism）        │
                    │  · 速率定律求解（AbstractKinetics 协议）     │
                    │  · ODE 组装与求解（lowering）               │
                    └───────────────▲──────────────────────────┘
                                    │ 只通过公开 API/协议交互
                    ┌───────────────┴──────────────────────────┐
                    │  julia_runner/src（本仓库）                │
                    │  · BoxCore.jl        机制无关的箱模型内核    │
                    │  · Photolysis.jl     家族中立光解核（新）    │
                    │  · GEOS_Chem/        6 个 gc-* + 5 个 het 族│
                    │  · WRF_Chem/         13 个 wrf-* + 覆写×2 ←├─ 问题都在这附近
                    └──────────────────────────────────────────┘
```

理想状态：runner 只**实现**速率类型、**组装** handler 表，其余全交给库。
现实状态：runner 里有 3 处在"替库做事"或"绕开库的限制"——

1. 三体/falloff parser 整组覆写（P1）
2. 用方法替换改库的字符串解析函数（P2）
3. 每个速率类型自己记住单位换算系数和反应阶数（P3、P4）

下面逐条展开。

---

## P1 · 三体反应的 `default-efficiency` 原生支持

> **一句话**：库的内置三体解析器读不懂 YAML 里的 `default-efficiency` 键，导致 runner 必须整组覆写两个内置 parser——这是跨家族耦合的最后残余。

### 现状：今天这段是怎么跑起来的

三体反应（third-body reaction）长这样：

```
O + O2 + M = O3 + M          ← M 是"第三体"：任何分子都能当，但催化能力不同
```

不同物种当第三体的"增压能力"（效率，α）写在 YAML 行里：

```yaml
- equation: O + O2 + M = O3 + M
  rate-constant: {A: 6.0e-34, b: -2.4, Ea: 0.0}
  efficiencies: {N2: 1.0, O2: 1.0, H2O: 5.0}     ← 价目表：这些物种按表上的价
  default-efficiency: 0.0                          ← 门口小字：没列出的物种一律按 0 计
```

打个比方：`efficiencies` 是店里的会员价目表，`default-efficiency` 是"非会员默认价"。两条合在一起才是一份完整的价格规则。

**ChemMechSim 库的现状**（`src/io/cantera_yaml.jl` 的 `_parse_efficiencies`）：只读了价目表，没列出的物种一律按 α=1.0 处理——**门口那行小字被无声扔掉了**。

这本无所谓，直到 converter 的催化物种 workaround 开始产出 `default-efficiency: 0` 的行（把方程两边都出现的真催化剂转成"只有催化剂有效应"的三体行）。统计一下现状：

- WRF 30 个机制里，29 个带 `default-efficiency`，共 **284 处**；
- MCM 机制带 **633 个** efficiency 键；
- GEOS-Chem 家族恰好相反——10 个三体行全是 plain 的（没有这两个键），这就是为什么 GEOS 侧可以安心回落内置。

于是 runner 只好在 `julia_runner/src/WRF_Chem/parse.jl` 里手写了三个函数：

```julia
# ① 会读 default_α 的解析器（对没列出的物种物化默认值）
_wrf_parse_efficiencies(eff_dict, default_α, name_to_id)

# ②③ 用 ① 的两个完整 parser，顶替库的内置版本
_wrf_three_body_parser(...)   # D["three-body"] = 它
_wrf_falloff_parser(...)      # D["falloff"]    = 它
```

这组覆写工作正常，但带来一个不那么显眼的连锁后果：**任何想加载 WRF 机制的 Julia 会话，都必须先 include WRF_Chem.jl**（否则那 284 行按错误的 α=1.0 解析）。2026-11-06 我们拆掉的跨家族耦合，最后一块残余就在这——`tests/julia/boxcore_fidelity.jl`（cbm4 保真测试）至今必须同时 include 两个家族根才能跑。

### 修改方案

库侧（ChemMechSim `src/io/cantera_yaml.jl`）：

1. `_parse_efficiencies` 增加对 `default-efficiency` 键的读取（缺省仍为 1.0，向后兼容），未列出的物种按默认值物化进效率字典——逻辑直接照抄 runner 的 `_wrf_parse_efficiencies`（它已经过 284 行 × 多机制的实战检验）。
2. 内置 `_parse_three_body_rc` / `_parse_falloff_rc`（现 :266-290 一带）在调 `_parse_efficiencies` 时把该键传进去。

runner 侧（ChemMechSim 发版后）：

3. **整块删除** `WRF_Chem/parse.jl` 里的 `_wrf_parse_efficiencies`、`_wrf_three_body_parser`、`_wrf_falloff_parser` 三个函数和 `D["three-body"]`/`D["falloff"]` 两行覆写注册。

### 修改原因

- 这组覆写存在的**唯一理由**是库缺这个键的支持——不是 runner 有什么特殊需求。
- 它把"加载某个机制家族"和"必须 include 某个 runner 模块"焊死在一起，制造了刚被我们花大力气拆掉的耦合的最后一环。
- 284 + 633 处 YAML 数据说明这不是边角 case，是 converter 产出的常态。

### 修改后的模拟器变化

- `wrf_chem_handlers()` 返回的表少两个键（三体/falloff 回落到库内置），其余 13 个 wrf-* 自定义键不变。
- **数值零变化**：`test_geos_rates.jl` 里 2026-11-06 新增的三体等价 testset（67 检查，10 行 plain 三体两种 parser 对比）已经证明内置与覆写在 plain 行上逐位一致；新内置对 `default-efficiency` 行逐式复刻 `_wrf_parse_efficiencies`，可加对拍用例。
- GEOS-only 会话从此可以独立加载 WRF 三体机制（配合 P2 则完全独立）；`boxcore_fidelity` 可退回单家族形态。

### 怎么验证不退步

等价 testset 思路直接推广：挑 3-5 个带 `default-efficiency: 0` 的真实 WRF 行，新旧两路 parser 各解析一次，断言效率字典逐键相等；再跑全套件（WRF 7 机制金套件 + 全量 pytest）。

---

## P2 · 物种名允许下划线：删掉 `_parse_terms` 猴补丁

> **一句话**：runner 用"运行时替换库函数"（猴补丁）来让库认识带下划线的 WRF 物种名——这是全仓库最危险的一行代码，而修法只是把库的正则放宽一个字符类。

### 现状：今天这段是怎么跑起来的

YAML 里的方程是一段字符串，`"O1D_CB4 + N2 = O + O2 + N2"`。库的 `_parse_terms` 负责把它拆成 `{物种名 → 系数}` 字典，用的是一条正则。**库版正则不允许物种名里有下划线**，而 WRF 机制里到处是 `O1D_CB4` 这种名字。

runner 的解法写在 `WRF_Chem/parse.jl` 开头（:5-21）：

```julia
@warn "WRF_Chem: replacing ChemMechSim._parse_terms ..."

function ChemMechSim._parse_terms(s::AbstractString)   # ← 直接给库的函数定义新方法
    ...  # 宽化版正则：物种名字符类加了 _ 和 () 等
end
```

这就是"猴补丁"（monkey patch）：不改库源码，而是在自己的模块里对库函数重定义方法。打个比方：不改字典，而是在书店把每本字典的某一页偷偷换掉——换的页本身没错，但**下一个来买字典的人不知道页被换过**。

它具体炸过什么：因为这是一次 include 期副作用（include 这个文件才会生效），曾经衍生出一条很绕的契约——"**同一会话不得二次 include WRF_Chem.jl**"（第二份拷贝会以新模块身份再次替换方法、重复警告）。worker.jl 的单超集表设计、2026-11-06 之前 GEOS_Chem_Gas 托管整个 WRF_Chem 的历史格局，追根溯源都到这。2026-11-06 换成入口预载契约后危险降了一档，但替换本身还在。

### 修改方案

库侧：把 runner 的宽化正则（`[A-Za-z][A-Za-z0-9_()\-*,#]*`）合入 `cantera_yaml.jl` 的 `_parse_terms` 本体。

runner 侧：删除 `WRF_Chem/parse.jl` 的 `@warn` + `function ChemMechSim._parse_terms` 整块（:1-21）。

### 修改原因

- 用户代码替换库函数，靠一条 `@warn` 提示，是全仓库唯一一处——也是历史上唯一造成过"结构级禁忌"的一处。
- 宽化是**严格超集**：GEOS-Chem、MCM 的物种名全都能被宽化版匹配（它们的字符集是 WRF 的子集），对现有机制零影响。
- 修完后，WRF_Chem.jl 将不再有任何 include 期副作用——在哪个作用域、include 几次都安全。

### 修改后的模拟器变化

- `WRF_Chem.jl` 变成纯定义文件（struct + handler 函数），无副作用；
- 加载 cbm4 这类带下划线物种的机制不再依赖"恰好有人替换过库函数"；
- 与 P1 合力后，`boxcore_fidelity`、未来任何 WRF-only 工具都不需要 include GEOS 家族。

### 怎么验证不退步

现有 WRF 金套件本身就是回归网（30 机制全部经 `_parse_terms` 解析）；另加一条单测：`_parse_terms("2 O1D_CB4 + N2")` 直接在库上跑，断言字典正确。

---

## P3 · kinetic-order：按计量数缺省、可覆盖的反应阶

> **一句话**：速率定律的反应阶今天从方程计量数推导、散装地用在单位换算上；改为「**缺省一切照旧按计量数，行级 `kinetic-order` 键只做覆盖**」——覆盖值同时供单位折算与质量作用幂次消费，而物料的净化学计量永远不动。

### 现状：今天这段是怎么跑起来的

两件背景事实：

1. **单位制**：KPP/converter 世界的速率常数是 CGS（molec/cm³/s），ChemMechSim 的 ODE 内部浓度是 SI（mol/m³）。浓度换算 1 molec/cm³ = 1/6.02214076e17 mol/m³，所以**N 阶反应的 k 用在 SI 浓度上要乘 X^(N-1)**（X = 6.02214076e17；一阶不乘，二阶乘 X，三阶乘 X²）。
2. **反应阶从哪来**：handler 里手算 `ord = sum(values(reactants))`（方程反应物系数求和），再传给 `convert_afactor(A, ctx, ord)` 做换算。

现状的写法：每个速率类型在自己的 `symbolic_rate` 里**手工**乘折算字面量——GEOS het 族的三个 order≥2 分支各乘一次（K_MT 的 ×X、卤素的 k_K2 ×X、K_CLD 的 ×X/×X²），WRF 侧 15 处 `convert_afactor(..., ord)` 手传阶数。`wrf-peroxy` 甚至因为"第二浓度不在方程里、有效阶恒为 2"而把 order-2 写死、并对双分子 peroxy 行**报错拒绝**（防御性设计，因为库没有地方声明"这行的动力学阶和方程阶不一样"）。

**为什么这是最危险的一条**：2026-11-01 的 P3 审计发现，order≥2 路径的折算因子**自最早提交起就一直漏乘**——所有 het 二阶通道慢了 6.02e17 倍。更糟的是**常规测试抓不住它**：单元测试拿 CGS 参考值对拍 CGS 评估值，两边同错一个因子，依然"一致"；最后是靠 SO2 种子箱的**解轨迹通道预算**（每种产物各贡献多少通量，加起来对不对得上总损耗）才定位的。凡是"靠每个实现者记得做"的机械步骤，迟早有人忘——这是 correctness-by-construction 的标准候选。

打个比方：像免税店购物退税——每张收据自己算退税 vs 出境时海关统一按一张汇率表算。某个店员忘了退税，他的账单内部依然是自洽的（金额加减都对），只有月底**总账对不上**才发现。

### 修改方案（覆盖式语义）

核心就一条规则，**缺省与覆盖**：

**缺省（不带键 = 与今天逐位一致）**
- 行的质量作用幂次 = 各反应物的计量系数；
- 有效总阶 N = Σ 计量系数；
- k 的 CGS→SI 折算乘 X^(N-1)。
- 38 个冻结机制**一个字节都不用改**，不需要任何重冻结。

**覆盖（行可选 `kinetic-order:` 键，两种形态）**

```yaml
# 形态一：标量——只覆盖"有效总阶 N"
- equation: XO2 => NO2 + HO2
  kinetic-order: 2        # 计量阶是 1，但定律内部另含一个浓度（Σ_J a_KJ·[X_J]）
                          # → N=2 供 convert_afactor 与 X^(N-1) 折算消费；
                          # 各物种质量作用幂次仍按计量数

# 形态二：映射——覆盖各物种的质量作用幂次
- equation: 0.67 ICNOO + NO = ...
  kinetic-order: {ICNOO: 1.0, NO: 1.0}   # 表观阶与 0.67 的计量系数脱钩；
                                          # N = Σ 映射值
```

- **标量**适用：方程单分子但定律内部另含浓度（`wrf-peroxy` 的 Σ_J a_KJ·[X_J]——今天它写死 order-2 并拒载双分子行，改后声明 `kinetic-order: 2` 即可）。
- **映射**适用：分数阶、表观阶与计量系数脱钩的行（准一级近似的行、0.67 循环行）。

**边界（本方案的安全声明）**：`kinetic-order` 只影响**速率定律**（幂次 + 单位折算），**永不影响 ODE 的净化学计量**——物料账（各物种增减多少、元素平衡）始终由方程计量数决定。"物料账"和"速率阶"从此是两个显式独立的旋钮。

**配套（折算收归一处）**：X^(N-1) 折算从各定律 `symbolic_rate` 里的手工字面量收归库 lowering 一处施加；N 统一取"覆盖值或缺省计量阶"，同时喂 `convert_afactor` 和折算——**一次声明（或缺省），两处消费**。

校验规则：映射键必须是该行反应物；标量/映射值必须有限；不引入任何必填键（纯覆盖，零声明负担）。

### 修改原因（含"为什么覆盖式比声明式更优雅"）

- **零迁移、零风险缺省**：不带键的行 = 今天的行为，逐位一致；不重冻结、不批量改 YAML、不新增任何"必须声明"的负担。声明式方案（每行显式写阶）做不到这点。
- **单一真相源 + 显式例外**：缺省情况下计量数是阶数的唯一来源；偏离计量学的行全部落在一个**可 grep** 的键上——"这个机制里有几行表观阶 ≠ 计量阶"从考古问题变成一条 grep。出问题时审计范围一目了然。
- **一次声明、两处消费**：有效总阶 N 同时喂 `convert_afactor` 与 X^(N-1) 折算——历史上漏乘的那类 bug 从"每个定律记得乘"变成"库在一处必然乘"。
- **生态先例**：Cantera 的 `orders:` 字段就是同一语义（缺省按计量数、显式覆盖）——ChemMechSim 用户与 Cantera 用户之间的迁移心智为零。
- **概念收益**：把"物料账（计量数 → ODE）"与"速率阶（kinetic-order → 定律）"拆成两个命名旋钮——这正是历史上两类 bug（漏乘折算、option-B 剥离）背后的共同概念混淆点。

### 修改后的模拟器变化

- 不带键的 38 个机制**逐位不变**；
- 带键的行获得显式表达：`wrf-peroxy` 的防御性拒载消失；分数阶/表观阶行无需再"改方程"来迁就阶数语义；
- 速率结构体构造器不再接收折算因子，handler 不再手算 `ord`（15 处消失），定律里的折算字面量（3 处）删除；
- 新增速率类型的单位安全性**默认成立**（库统一折算）。

### 怎么验证不退步

这次事故给的方法论要写进验证设计：**CGS-vs-CGS 单测对均匀单位误差是瞎的**，必须补三类——
1. **零漂移钉子**：加载全部 38 个冻结机制，断言没有任何行带 `kinetic-order` 键（证明缺省路径零改动）；
2. **覆盖语义单测**：标量/映射两形态各取手算样例对拍（含 wrf-peroxy 型"方程单分子 + 阶 2"）；
3. **SI 端到端 + 轨迹通道预算**：种子箱里每种产物的生成通量加和 = 总损耗（het 族的硫账本闭合测试是现成范本）。

---

## P4 · rate-only educt：规定浓度的质量作用项

> **一句话**：非均相化学里"反应物浓度是外部规定的、不参与箱内物料平衡"是一种真实且常见的语义，库现在表达不了，于是 converter 被迫在冻结期把 42 行方程里的反应物物理删掉——库加一个"只进速率、不进化学计量"的字段即可根治。

### 现状：今天这段是怎么跑起来的

GEOS-Chem 的非均相化学有大量这样的反应：

```
HOCl(气) + Br⁻(气溶胶液滴里) → HOBr + Cl⁻
```

气溶胶液滴里的卤化物浓度是**气候/气溶胶模式外部规定的**（GEOS-Chem 的箱语义：气溶胶储库不是气体 ODE 的状态变量——它不会被这一步反应"耗尽"，浓度由气溶胶模块另行给定）。

但 ChemMechSim 的语义是：方程里出现的东西 = ODE 状态变量 + 参与净化学计量。如果把 `Br⁻`（以 `SALABL` 等储库物种名出现）留在方程里，零初始化的它会被反应一步步**排干成负浓度**——这在物理上是对的（储库确实被消耗），在箱语义上是错的（储库应该由外部补给维持）。

于是 converter 侧（`scripts/geoschem_het_freeze.py` 的 option-B 改写，2026-10-31）做了这么一件事：**冻结期把这 42 行的 educt 从方程里物理删掉**（16 行 uptake/K_MT + 26 行卤素气溶胶行），方程阶从 2 变 1；被删浓度改由 `HetScenario.educt_conc` 处方供给，速率定律再把它折进每 tick 刷新的参数里。

连锁的隐式知识还有一条：这些行的 Fortran 原型 `kIIR1Ltd(C(educt), C(SO2), k)` 的**实参顺序编码了"谁是限制物"**——14.8.0 的 SO2 多相行里传参顺序和卤素行相反，曾经因此出过**恰好 8 倍**的偏差，最后靠 `kii-limiting: educt` 旗标在 YAML 里手工纠正。

打个比方：一条生产线（箱内 ODE）从隔壁仓库领原料反应。原料在仓库的库存量由别人按计划补给（规定浓度），生产线只管**按当前原料浓度决定反应快慢**，自己的物料账（净化学计量）不应该记原料的进出。现在的做法相当于为了不让生产线的账记原料，**把领料单上的原料划掉了**——账是不记了，但单据也失真了。

### 修改方案

**边界原则（v3 确立）**：速率怎么算（引用哪个浓度、什么公式、节流阀）归**家族自定义速率**——它已有物种名参数的既有表达（wrf-peroxy 先例）；账怎么记（谁进净化学计量、谁是 ODE 状态）归**库**。本提案动库的只有账本侧一条：

库侧：`ReactionData` 增加可选字段

```julia
rate_educts::Dict{SpeciesID,Nothing}      # 进速率、不进 ODE 净化学计量的物种
```

- `rate_educts` 中的物种：参与质量作用项（浓度每 tick 从 Scenario/参数供给），但净 stoichiometry 置零（不作为被消耗的状态）；
- 它们的质量作用幂次与阶数**消费 P3 的 `kinetic-order`**（缺省仍按计量数，可覆盖）——两个提案在这里衔接。

~~`limiting_educt`~~（v3 撤回）：kIIR1Ltd 的"谁是限制物"纯属于速率侧——`kIIR1Ltd(c₁, c₂, k)` 是显式可计算函数，"限制端"的全部语义就是"哪个浓度喂进第 1 个实参"，自定义速率自己的参数携带物种名即可完整表达，不改变任何通用行为（装配/账本/lowering 都不动），按"如无必要勿增实体"不进 `ReactionData`。

runner/converter 侧（库发版后逐步迁移）：

- 冻结不再需要 `strip_second_order_educts` 物理删 token；YAML 用 `rate-educts: [SALACL, ...]` 携带**真实化学计量**；
- `second-order:` / `state-second-order:` 两个 freeze 旗标语义上移为库字段（`rate_educts`）；`kii-limiting:` 留在家族侧，但取值从"约定 + 翻转旗标"（`mw_species`/`educt`）升级为**直接携带物种名**（照抄 Fortran 调用第 1 实参，如 `kii-limiting: H2O2`）；
- 与另一线程正在做的 fix-④ `--keep-educts` 未剥离变体合流——那个"Julia 才能加载的未剥离方言"现在无法直接跑，P4 落地后它就是可直接加载的常规行。

### 修改原因

- 42 行方程被冻结工序**改写了化学本身**，这是整个转换链里唯一一处"YAML 不等于原始化学"的地方；每个读 YAML 的人都要知道这段隐藏历史才能正确理解机制。
- `kii-limiting` 反转 bug（8×）的根因是调用点实参顺序**无处编码**——现在靠"家族默认约定 + 翻转旗标"两层间接记忆；修复只需旗标取值从约定值改为**物种名**（抄写错误一眼可见、可 pin 测试），不需要库配合（v3 裁决：它不是账本侧语义）。
- "速率用但 ODE 不用（账）"是箱模型化学的一般语义（不光 GEOS-Chem：任何带外部规定储库的机制都用得上），且**无法用自定义速率伪造**——速率侧能让定律乘上处方浓度，但方程里留着物种账本照样排干、删掉物种就退回剥离方言——所以这半条放库里有普适价值。

### 修改后的模拟器变化

- 冻结 YAML 携带真实化学计量；未剥离与剥离两个方言合一；
- het 速率定律简化：质量作用直接包含规定浓度项，`k_{j}_K1/K2` 的折参数量减少；
- 负浓度耗竭问题在库层面**不可能发生**（规定 educt 根本不是状态变量）；
- 限制物语义以物种名形态留在家族速率参数里（直抄 Fortran 第 1 实参），新 het 族不再有"传参顺序"这个暗坑——且不动库。

### 怎么验证不退步

现成的对拍资产很厚：`julia_runner/test/test_geos_het_rates.jl` 的全部 fixture 分解 testset（逐行、逐状态对拍 Fortran 转录）+ 硫/卤素账本闭合 + 零扰动测试，迁移时逐族打开 `rate-educts` 路径对拍旧路径即可。

---

## P5 · `validate_elements` 载入闸（v4：搁置）

> **一句话**：元素守恒是化学机制最硬的不变量，现在只在事后审计脚本里查——应该做成 `load_mechanism` 的可选开关，让坏机制在加载点就爆。

### 现状：今天这段是怎么跑起来的

2026-10-29 的 runaway-N 事故：converter 当年把一条不对称循环行（`ICNOO + NO = 0.67 ICNOO + ...`）的"催化剂"整体删除，改变了净氮计量学——**封闭箱跑 4 天，总氮涨 151 倍**。发现路径是事后跑 `tools/audit_geoschem_n_ledger.py` 审计脚本。

现状是三道分散的防线：converter 侧对称守卫（写时）、audit 脚本（事后）、Lin 2023 式家族账本测试（跑时）。唯独缺**加载时**这道：Julia loader 对 YAML 无条件信任。

### 修改方案

`load_mechanism(path; validate_elements = false)` 可选开启：

- 读物种→元素组成表（GEOS-Chem 的 `species_database.yml` 格式，或行内 `elements:` 声明）；
- 逐行核对反应物侧元素总量 = 生成物侧元素总量；
- 不平则 error（附行号与差额）；对**设计上就不平**的行（VBS SOA 无中生有、诊断 tracker）提供行级豁免键（如 `element-waiver: SOA`）。

### 修改原因

- 元素账破损 = 机制必然物理错误，且错误会在长积分里指数放大——越早爆越好，加载点是除写时外最早的爆点；
- Python 侧守卫只保护 converter 自身的改写步骤，改不了一个**本来就写错的上游 YAML**；
- 实现成本低（一张物种→元素字典 + 逐行加减），opt-in 不影响任何现有调用。

### 修改后的模拟器变化

- 默认行为零变化；开启后，converter 回归、上游机制升级引入的计量学错误在加载点即报（带行号），不必等箱模型跑出诡异结果再倒查。

### 怎么验证不退步

拿历史事故当测试向量：人造一条 151×-N 型不平衡行，断言开启闸门时 error 并给出正确差额；对全部 38 个冻结机制开启闸门跑一遍，应当除豁免清单外全过（本身就是一次全库元素审计）。

---

## 参考思路

1. **库内自清（顺手收益）**：本次等价 testset 顺手证明了 ChemMechSim 内 `_convert_A`（cantera_yaml.jl:133）与 `convert_afactor`（:137）**恒等**——库内两个名字一个函数，合并掉一个，这也是 P3 的自然入口。
2. **官方覆写钩子**：P1/P2 落地后 runner 将不再覆写任何库函数。但"用户扩展库的解析行为"这个需求本身合法（未来机制族还会有），库可以提供正式的 `register_parser!` 协议 + `DEFAULT_RATE_PARSERS` 合并语义文档，让下一个扩展者不必重走猴补丁老路。
3. **测试哲学入库**：这次审计的方法论结论值得写进库的测试文档——*CGS-vs-CGS 对拍对均匀单位误差是结构性盲的；单位/计量学正确性必须由 SI 端到端对拍或轨迹通道预算兜底*。库可以随 P3 附带一个通道预算断言工具（每物种：Σ 各反应通量 = d[X]/dt · V），让任何机制作者都能一键做这类审计。
4. **符号 Jacobian 解锁（搭车收益）**：记忆中的性能痛点——CRI 机制 diurnal 箱 ~29 分钟、分片 Jacobian 路径被 `WrfTroeFc`/`WrfK46`（无符号导数注册）卡住。做 P3 时顺手为这两个类型注册 `Symbolics` 导数即可解锁，是一笔搭车收益。
5. **明确不建议动的**：`needs_T` / paramspec（`afactor(:A, "", 0.0)` → `k_{j}_A`）协议、参数铸名机制、worker 的 JSONL/LRU 协议层，以及光解的入口预载契约（2026-11-06 定案的终态）——这些边界经过 photolysis 抽取和六批落地两轮实战检验，职责划得干净，动的收益远小于风险。

---

## 实施路线图建议

```
第一批（打包成库的小版本，纯 parser 层，金套件全绿即可发）
   P2 物种名放宽  ──►  P1 default-efficiency
   效果：WRF 三体机制可脱离 GEOS 家族独立加载；runner 删光全部库覆写

第二批（v4 裁决：搁置）
   P5 validate_elements —— 搁置（理由与重启条件见文末纪要决策 1；F4 为旁证）

第三批（动 ODE lowering 语义核，建议各走一轮 grilling 定案 + 双 xhigh 审查，
       与 2026-11-06 photolysis 抽取同规格）
   （v4 定案：触发条件＝批次 1 落地 + runner 迁移全绿后择时发起；开场事实见纪要决策 7）
   P3 kinetic-order 覆盖键 + 折算集中化   ──►  P4 rate-only educt
   效果：单位 bug 类灭绝；het 冻结回到真实化学计量
   两者有依赖关系（P4 的规定 educt 幂次/阶数要消费 P3 的键），故排序
```

每批的验收基线：全量 pytest（1377+）+ 全部 7 个 Julia 金套件 srun 绿 + `boxcore_fidelity` 轨迹对拍逐位一致；第三批另加轨迹通道预算审计（方法论见参考思路第 3 条）。

---

## 实施定案纪要（v4，2026-11-06）

对本文件的实施 grilling 定案（2 轮，12 个决策点全部落定；执行规格＝xhigh 审查 + 多代理编排）。本节为决策与勘察事实的权威记录，与前文冲突处以本节为准。

### 决策

1. **范围**：批次 1（P2 → P1，含参考思路 #1）即刻实施；**P5 搁置**（不否决——元素闸实现便宜，但 converter 写时守卫 + audit 脚本 + 家族账本测试三道防线已覆盖主要风险，维护面暂不值；真实事故复发再启，重启时注意 F4：converter 产出的 YAML `composition` 全空，必须走外部组成表/行内声明路径）；P3/P4 另开专项 grilling。
2. **P2**：`cantera_yaml.jl` `_parse_terms` 正则字符类加 `_`（F1：库版与 runner 猴补丁版唯一差异就是这一个字符）；库内单测覆盖 `O1D_CB4` 与 Aramco 式 `#`/`*` 名字（防宽化回归）；runner 侧删 `WRF_Chem/parse.jl` 猴补丁块（随迁移 PR）。
3. **P1**：**物化方案**——`_parse_efficiencies` 增 `default_α` 参数，≠1.0 时对未列出物种物化进效率字典（语义照抄 runner `_wrf_parse_efficiencies` 的实战逻辑，错误前缀统一 `load_mechanism:`）；`_parse_three_body_rc`/`_parse_falloff_rc` 读 `default-efficiency` 键（缺省 1.0，向后兼容）；数据层/lowering 零改动（F2/F10 证明零漂移）。单测：合成稀疏效率表 + `default-efficiency: 0.0` → `[M]_eff=[NO2]` 型断言。
4. **参考思路裁决**：#1 `_convert_A`≡`convert_afactor` 合并（F8 恒等证实；保公开名 `convert_afactor`，删内部名），放 P1 PR；#2 `register_parser!` **不做**——F6 证明 `rate_type_handlers` 的 merge 覆写语义已存在，当年猴补丁绕的是不在 registry 里的 `_parse_terms`，仅需在库 docs 写明覆写语义；#3 通道预算断言工具、#4 `WrfTroeFc`/`WrfK46` 符号导数注册 → 随 P3 批次（共享验证设施）。
5. **PR 与版本**：P2、P1 各一独立 PR，**从 main 开干净分支**（F7：negative-stoich 无在途 PR，v1.3.0 不含它，互不干扰）；每 PR 记 CHANGELOG `[Unreleased]` 条目；全合后 tag **v1.3.0**。合并规则：经维护者批准、preserve commits、不 squash、每 PR 统一跑一次全量测试（任务间不跑）。
6. **runner 迁移**：库 main 合并即迁（F5：`chemjulia_env` 以本地 path develop 钉库，不等 General 注册）。删 `_wrf_parse_efficiencies`/`_wrf_three_body_parser`/`_wrf_falloff_parser` + `D["three-body"]`/`D["falloff"]` 覆写注册 + 猴补丁块；`boxcore_fidelity` 退单家族形态；验证＝7 金套件（**含 MCM**，F9）srun + 全量 pytest + 3–5 行真实 `default-efficiency: 0` 等价钉子（新旧 parser 效率字典逐键断言）。
7. **批次 3 开场事实**（进 P3/P4 grilling 的固定输入）：F3——`ReactionMeta.orders::Dict{SpeciesID,Float64}` 字段已存在（`reaction.jl:37`）但全库无消费者，P3 的映射形态有现成落点；F8 恒等合并届时已完成；P3 文档的三类验证方法论（零漂移钉子/覆盖语义单测/SI 端到端+轨迹通道预算）原样有效。

### 勘察事实（F1–F10，2026-11-06 核实）

| # | 事实 | 影响 |
|---|------|------|
| F1 | 库 `_parse_terms` 正则（`cantera_yaml.jl:36`）已含 `()\-*,#` 与负项语法，与 runner 猴补丁版唯一差异是缺 `_` | P2 缩到一字符改动 |
| F2 | α=1.0 缺省烘焙在 lowering `_meff` 的 `get(efficiencies, sp.id, 1.0)`（`lowering/kinetics.jl:283`）；parser 物化后 resolved α 向量不变 | 物化与 M_eff 向量共享（MCM 3 向量）完全兼容，零 lowering 改动 |
| F3 | `ReactionMeta.orders` 字段已存在、全库无消费者 | P3 映射形态的现成落点 |
| F4 | converter 产出的 GEOS YAML species `composition: {}` 全空 | 光靠 YAML 内 composition 的元素闸对 GEOS 恒平无效（P5 重启前提） |
| F5 | runner `chemjulia_env/Manifest.toml` 以本地 path develop 钉库 | 迁移不等注册 |
| F6 | `merge(DEFAULT_RATE_PARSERS, rate_type_handlers)` 覆写语义已存在（`cantera_yaml.jl:365`） | 参考思路 #2 需求消解 |
| F7 | 库 `feature/negative-stoich` 本地领先 main 14 commits、无在途 PR | v1.3.0 不含它；P1/P2 从 main 开新分支互不干扰 |
| F8 | `_convert_A` ≡ `convert_afactor` 恒等（`cantera_yaml.jl:133/137`）；后者是 runner 在用的公开名 | rider #1 零风险 |
| F9 | MCM 两 YAML 共 **632 处** `default-efficiency: 0.0`，321 条三体行中 **97 条稀疏效率表**（如 `NO3 + M => NO + M` 只写 `{NO2: 1.0}`）；MCM 经 `wrf_box.jl` → `wrf_chem_handlers()` 加载 | **P1 动机修正：MCM 也焊在 WRF 覆写上**（不止 WRF 284 处）；迁移验证集必须含 MCM |
| F10 | 全库 `default-efficiency` 取值均为 0.0；无键行/GEOS plain 行走原路径 | 物化零漂移成立，无行为暗雷 |

---

## 实施定案纪要（v5，2026-11-12）

P3 落地追记：库侧 v1.5.0（kinetic-order 覆盖键，main = `f74bd0b`）已注册；本纪要记录 runner 侧消费（converter 发射 + Julia handler 消费）的定案与验证。

### 定案

1. **形态裁定（库侧已定，runner 继承）**：v1.5.0 只落地映射形态；P3 提案的标量形态被否决——有效总阶 N 恒等于逐物种幂次之和（覆盖处用覆盖值、缺省用计量 ν），**永不直接声明 N**，N 与幂次在构造上不可能不一致。three-body/falloff 行拒绝该键（[M]_eff 非逐物种幂次）。
2. **双通道约定（本次迁移的核心设计）**：
   - **wrf-peroxy 是唯一声明通道**：Σ_J a_KJ·e^(B_KJ/T)·[X_J] 因子恰好多乘一个浓度 → 真实总阶 = Σν+1。converter 在行上发 `kinetic-order: {X_K: 2.0}`（X_K = 行自带自由基；ν(X_K)=1 在任意元数下成立，覆盖值 2.0 = ν+1，故任意元数 N = Σν+1 恒真；退化行如 X_K+X_K 会被 Julia 守卫响亮拒绝，不会静默错）；
   - **其余全部 WRF 自定义律禁止声明**：它们按计量幂次做质量作用（阶 = Σν；troe-fc/ep3/dransfield 的 +1 位点是 bath/[M]，已含在各自 ord+1 换算里）。带声明的行会把 A 因子按一个定律根本不消费的阶重新单位换算——`_wrf_ord` 守卫逐 handler 拒绝（缺声明时的缺省行为逐位不变）。**wrf-photolysis 同守卫**（独立评审发现）：Photolysis 律走库缺省 symbolic_rate（消费 `rate_powers`），stray 声明会改**被求值速率**而不只是单位元数据——WRF 侧用薄包装守卫，共享核（Photolysis.jl）保持族无关；
   - usr9/ho2ho2-h2o 固定 HO2 家族（阶 2/3/2 手写在构造器里）→ 裸守卫调用（同样禁声明）。
3. **A 因子换算改道**：peroxy 的 a-diag/a13 从硬编码 order-2 换算改为 `convert_afactor(A, ctx)`（读 `ctx.effective_order`，即声明值）；symbolic 单位元数据同步 `ctx.order`。**v4 F3 的双分子拒载删除**——任意元数 peroxy 行一致加载（发射侧+消费侧+守卫三方对齐后）。
4. **零漂移验证**（方法论照 v4 参考 #3，全程 julia 1.12.7 + srun）：
   - 字节门：`convert_wrf_chem.sh` 30/30 绿——cbmz_bb/cbmz_mosaic 各恰好 +10 行 `kinetic-order`，其余 28 机制字节不变；
   - 数据层背靠背（parse-dump 全反应全字段 repr，双 worktree）：cbmz_bb/cbmz_mosaic 恰好 10 行 peroxy 差异、**动力学常数逐位一致**、仅 orders/efforder 变化（1.0 → 2.0）；对照机制 cbm4/mozart_mosaic_4bin 转储字节一致；
   - 求解层：双 worktree 背靠背 4 天 diurnal（rodas5p，578 行）**三方逐位一致**（branch↔base、branch↔冻结参考、base↔冻结参考）——声明路径进 ODE 后零漂移；
   - 求解层对照：cbm4 fidelity pytest（73 行前缀 vs 冻结参考，rel 1e-9）PASS；
   - 单测：registry 57（Python）+ pins 52 + rate-types 25（Julia）；pins 围绕 effective-order 契约重建（逐行 ctx，含双分子声明钉子与双向守卫）。
5. **未做（后续批次）**：runner env 切换注册版 1.5.0（CMS_PROJECT 从 dev-checkout 路径切 General 注册并重基线，趁库 main 未越过 1.5.0）；KPP `orders` dict 接通（`transformer.py:688` 已带 orders 资产、写侧丢弃——先勘察语料再设计发射，独立 PR）。

### 勘察事实（v5 增补）

| # | 事实 | 影响 |
|---|------|------|
| F11 | v1.5.0 `_parse_kinetic_order`：仅映射形态；键必须命名该行反应物；值有限且 ≥0（0 = 合法零阶，物种离开速率定律但留在物料账） | converter 只需发 peroxy 映射；物料账与速率阶分家（P3 边界声明兑现） |
| F12 | `convert_afactor(A, ctx)` 2 参形态读 `ctx.effective_order`；`_UnitCtx` 3 参兼容构造器把 effective_order 填 0.0 | 老代码 3 参构造是 latent 破坏点——pins 全部重建为逐行 ctx（mkctx/ctx_for） |
| F13 | 无键行 `rate_powers(rx)` 返回 `rx.reactants` 本身（恒等） | 缺省零漂移由构造保证，不靠测试兜底 |
| F14 | WRF 全语料 20 行 peroxy 全部单分子（cbmz_mosaic 10 + cbmz_bb 10） | 声明 {X_K: 2.0} 在现存语料上与旧硬编码 order-2 换算逐位同值——常数的逐位一致有出处 |

---

*本文档基于 main = `c249c2e`（2026-11-06 photolysis 共享核合并后）的代码现状撰写；引用的行号以该提交为准，`cantera_yaml.jl` 行号指 ChemMechSim.jl 仓库 `src/io/cantera_yaml.jl`。v2 修订记录见文首。*
