> 注：本文档写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）

# State_Het 冻结 vs 推导输入族 — 逐项解释与 ISORROPIA 判定

（2026-11-03，pinned-state 逐行速率对比的后续。上游证据：
`kpp_reference_box/output/het_1480_deplete/{kpp,julia}_hetrow_{rates,inputs}.csv`，
诊断脚本结论见 memory `het-pair-divergence-root-cause` item 8。）

## 一句话

这 6 个量都是**非均相反应的"锅底条件"**——卤化物浓度、酸碱性、H⁺、分配系数。
KPP 每 60 秒"尝一口锅再调味"（`SetStateHet` 从盒子当前状态现算）；Julia 开工那天贴了
张便条（"Br⁻ = 0.01，碱性"），然后 4 天没再看锅。

## KPP 侧怎么算（`fullchem_HetStateFuncs.F90`，每步 `SetStateHet` 重算）

| 量 | 实际公式 | 直觉 |
|---|---|---|
| `SSC_is_Acid` | `f_Alk_SSC = SALCAL / SALC`（截到 [0,1]），`f_Alk < 0.01` ⇒ 酸（:217-231） | "碱性储库占盐质量的几成"。除数是盐**质量**示踪物 SALC，盒子 IC 里 SALC≈0 → f_Alk=0 → **从 t=0 就是酸性** |
| `Br_conc_SSC` | `(C(BrSALC)/AVO) / V_tot`，`V_tot = xArea(12)·xRadi(12)/3 × 1e-3`（`Get_Halide_SsaConc` :1155-1199） | 摩尔 ÷ 海盐水体积 = mol/L。BrSALC 烧掉 → 浓度跟着掉；烧光 → 0（V_tot ≤ 1e-20 也置 0） |
| `Br_conc_SSA` | 同上，BrSALA ÷ 细模态水体积（aClArea/aClRadi） | 同上 |
| `Cl_conc_SSC` | 同上，换成 SALCCL | 同上 |
| `H_conc_SSA` | `= H_conc_Sul = 10^(-pHSSA(1))`（:212/:215），`pHSSA = State_Chm%AteAeropH` | 本盒子 AteAeropH **从未填充 = 0** → H_conc_SSA = 1 mol/L（盒子 artifact，非物理） |
| `HBr_theta` | `4.14e-10 · HBr^0.88`（封顶 1）；`HCl_theta` = Langmuir 竞争吸附 `K₂·HCl/(1+K₁·HNO₃+K₂·HCl)`，K 随 T（`Get_Theta_Ice` :842-884） | 冰/盐表面占位分数——由当前气体 HBr/HCl/HNO₃ 浓度算 |

即 `SetStateHet → Halide_Conc → Get_Halide_SsaConc / Get_Theta_Ice` 这条**宿主推导链**每步
把盒子状态翻译成这些数，`Update_RCONST` 再用它们算速率。K 列的"6.2e-2 → 1.6e-3 → 0"
就是 BrSALC 被烧空的直接算术后果。

Julia 侧的数来自 `het_box.jl` `prescribed_scenario()` 的字面量——P2（2026-10-31）为了让
Schwartz-γ 模板跑起来填的"代表性海盐组成代理值"；Bool 门控是 `common.jl` 的默认值。
一个细节：`H_conc_SSC` 在 Fortran 里**本身就是硬编码 10⁻⁵**（:216），Julia 冻结值却是
1e-3——连硬编码都没对上，说明这些字面量不是从 Fortran 抄的。

## 当时为什么没放进去（三层原因，都成立过）

1. **架构分工**：Julia 侧的验收标准是"给定输入下，内核逐条复算对 Fortran"（219 项
   测试）。给定输入的转录测试里，字面量是**正确**做法。而推导链是 GEOS-Chem 宿主
   Fortran，不是 KPP 生成代码，移植它是独立工作包——Gap-3 只移植了硫那一支（所以
   K_CLD 现在是活的、对到 ≤2.4e-8）。
2. **当时的语义下无害**：pin 模式把储库钉成常数，就算移植了推导链，`Br_conc_SSC`
   每步算出来也是常数——冻结 ≈ 等价。是 **deplete 模式改变语义**（储库会烧空）之后，
   冻结才变成错的。
3. **没有 oracle**：KPP 参照盒是 2026-11-03 当周才建好的。之前只有轨迹对比，而轨迹
   对比把"状态自己分岔"和"喂进去的输入就不一样"混在一起分不开。pinned-state dump
   第一次把两者拆开：状态相同喂两边，内核全部精确，剩下的全是这张输入表。

## ISORROPIA 判定：没有用

问题：KPP 盒子的这条推导链是否依赖 ISORROPIA（气溶胶热力学平衡模式）？

**不依赖。** 证据：

1. **不链接**：盒子链接闭包（gckpp_* + rateLawUtilFuncs + fullchem_RateLawFuncs +
   fullchem_HetStateFuncs + HETOBJ/HOSTOBJ + 1 个链接桩）里没有任何 ISORROPIA 源；
   全树 grep "isorrop" 只命中注释和 `state_chm_mod.F90` 的字段**声明**。
2. **不计算**：ISORROPIA 的输出字段 `AteAeropH / AteBisulfate / AteNitrate /
   AteSulfate / aWater` 在真实 GEOS-Chem 里由宿主在化学前步进计算并写入 State_Chm；
   盒子的 `host_fill_tick`（kpp_box_host_glue.F90:338-365）只从时间线填
   xArea/xRadi/xH2O/aClArea/aClRadi/KHETI_SLA/OMOC——**Ate\* 一族从不填充**，停留在
   `Init_State_Chm` 的零默认（pHCloud 例外：默认 5.6，随后被 SET_SO2 链每步覆写）。
   两个直接后果（都是盒子 artifact，Julia 已按"oracle 即盒子"镜像）：
   - `pHSSA(1) = 0` → `H_conc_SSA = 10⁰ = 1 mol/L`，且 `Gam_ClNO2` 的 H⁺ 参数
     `phSSA(1)/(2)` 收到 0（Cl 通道保持开启，`pH ≥ 2` 截断不触发）；
   - KaqHMS 的 pH_a = 0 → Hplus_a = 1（Gap-3 §6.5 ruling (a) 已按此镜像）。
3. **纯公式**：卤化物链实际消费的每个输入要么是 KPP 物种 C()（活性演化），要么是
   时间线常数（xArea/xRadi/aClArea/aClRadi——两侧同值），公式本身是
   SafeDiv / 摩尔÷体积 / Langmuir 与幂律——**全部可以逐行移植为纯算术**。

唯一真正"宿主里存在但盒子没有"的东西：SALA/SALC 盐质量示踪物（f_Alk 的除数）——
它们是 ruling B 的 12 个 chain-only 数据库物种中的 2 个，注册但从不填充 ⇒ 恒 0 ⇒
**盒子内两个海盐族恒为酸性**。这也是 artifact，但对 Julia 而言镜像它 = 恒酸，公式
照抄（SALA/SALC 走 `chain_conc`，缺键读 0，将来真宿主喂值时公式自动正确）。

## 修复（"gap3 for halides"，2026-11-03 实施，⑤ + ⑤b 两段）

`julia_runner/src/het/statechain.jl` 增加 `statechain_halides(sc, c)` 段
（⑤：f_Alk/门控 + `Get_Halide_SsaConc` + `Br/Cl_over` 比 + `Get_Theta_Ice` +
盒子 artifact 常数 H_conc_SSA=1 / H_conc_SSC=1e-5 / phSSA1=phSSA2=0）与
`statechain_cld(sc, c, pH_cloud)` 段（⑤b：`Cld_Params` 云几何
VLiq/VIce/rLiq=1e-3（海洋分支）/Heymsfield 三段 rIce/aLiq/aIce、
`CALC_KH→CALC_HEFF→L2G` Henry（含 ★pH>0 离解增强门）、
`Get_Halide_CldConc` 云内卤化物浓度 + G/A/C 拆分 + fracs + Br_over_Cl_Cld），
两段都在 `statechain` 的两个分支里应用（Fortran 里 `Cld_Params`/`Get_Theta_Ice`/
`Halide_Conc` 在 SET_SO2 门之外无条件执行，HSF:790/:800/:803）。
⑤b 公式链先用 K dump 的 PIN 行手工验证到 16 位数字（Cl_conc_Cld=4.7628e-5、
Br_conc_Cld=1.1916e-6、frac_CldA=7/17 全部逐位吻合）再落 Julia。

**★phCloud 语义翻转（随 ⑤b）**：Fortran `State_Chm%pHCloud` 成员装的是
**pH 值**（SetStateHet HSF:210-213：`H_conc_LCl = 10^(-pHCloud)`），
Julia `phCloud` 字段原来是 H⁺ 浓度语义。翻转后 `phCloud`/`phSSA1`/`phSSA2`
全程携带 pH 值（common.jl 默认 5.6 / 0 / 0，后者是盒子 AteAeropH 未填的
artifact）；`kcld.jl` 自己换算 `h = 10^(-phCloud)`；`gam_clno2` 的
`ph >= 2.0` 截断接收裸 pH 值 — 与 Fortran 调用点逐字一致（云内 pH≈3.04
杀死云内 Cl 路径；盒子 pHSSA=0 保持表面路径开放）。ph 只做门控，
速率携带 c_cl/c_br → 金标套件对翻转不敏感（原 H⁺ 尺度字面量 <2 的
全部同分支）。frozen 模式 het_box 字面量改为 `phCloud = 4.0`
（保持冻结 K_CLD 链 H⁺ = 1e-4 不变）。

**一处旧认知的证伪**：gate-off 时 phCloud 并非"保持上一步值"
（旧 statechain 文档字符串按 SCF:1081-1085 读出来的）— SCF:1006-1007
**无条件入口清零**（`State_Chm%pHCloud = 0`），K dump 在 gate-off 小时
导出 pHCloud=0 证实。gate-off 语义 = phCloud 0.0、H_conc_lCl = 10⁰ = 1；
MnII/FeIII 是真持续（不在清零清单、仅 gate-on 写入）。三个文档字符串
位点已修正。

**仍未移植**：HSO3/SO3 云内形态读取（SetStateHet :197-201）— HOBr 行
不移植已闭合到 0.89-1.07，留待后续。

### 验收结果（2026-11-03，dump 重跑 + diff + 双套件）

**套件**：`test_statechain.jl` 全绿（89 + ⑤b 新增 56 检查：L2G 镜像 4、
Cld_Params 几何镜像 14、K-dump PIN 行 16 位复刻 18、capstone 双分支 20）；
金标 `test_geos_het_rates.jl` 全绿（分支边缘 53/53 — 基态 pH 4 下云内
Cl⁻ 路径物理关闭，trop_day 断言翻转为 ==0 并新增 trop_lowph(1.5) 开分支；
其余 41 行扫、fixture 分解、census、P4 219 全部复验）。

**PIN 行（578 态重跑，`kpp_reference_box/output/het_1480_deplete/`）**：

- **⑤b 主目标闭合**：O3uptkByBrSALA/BrSALC rel **2.41e-06**（⑤b 前残差
  源 = 冻结 aLiq 1e-6 vs 推导 3.5535e-6 的 3.55×；现已逐态一致）；
  K_CLD 8-13 行 ≤2.4e-8；K_MDL 精确；状态无关行（HO2uptk1stOrd、
  N2O5uptkByCloud、HBrUptkBySAL*、I*/VOC*/GLYX/MGLY 1stOrd 全家族）
  rel 0 到 1e-13。
- **输入表塌平**：Br/Cl_conc_SSA/SSC、H_conc、pHCloud、HBr/HCl_theta、
  Br/Cl_conc_Cld、Br_over_Cl_Cld、H_conc_LCl、frac_Br_CldA/C/G 在
  pin/1h/4h/24h/96h 五个采样点 K↔J 全部一致（显示精度）— 推导链在整条
  轨迹上复现 KPP 推导，不再只是 PIN 点。
- **hour 系列**：ClNO3/ClNO2uptkByBrSAL* 从 h=0.5 起比值恰为 1；
  O3uptkByBrS* 全程 1（含 2h 后燃料耗尽塌缩区）；K_CLD 全程 1。

**PIN 处 K=0/J≠0 大片行的定性（非回归）**：这些行（N2O5uptkBySALACl/
OHuptkBy*/ClNO3uptkBy*/ClNO2uptkBy*/HOCl/HOBrUptkBy*/IONO2/Ibrkdn/IEPOX）
的 Fortran 尾行是 `k = kIIR1Ltd(C(ind_GAS), C(educt), k)` — **RCONST 把
限流气体浓度折进速率常数**。deplete IC 里这些气体（NO3/N2O5/ClNO2/BrNO3/
ClNO3/HOCl/HOBr/IONO2/OH、含 IC 里 SO2=0）全为 0 → K 的 RCONST=0；
Julia 的 `geos_het_k` 是纯 k（气体走质量作用）→ 通量两侧同为 0。纯约定
差异，K_MT[2]/[5]（HCl 折叠）同因。

**剩余残差（全部定性，均非 ⑤b 回归）**：

1. HOBrUptkByBrSALA 0.5-4h 窗口 1.09→1.14×（之后恰 1）；HOBrUptkByBrSALC
   在 2-4h 燃料塌缩区 36-53×（两侧都 ~1e-10，通量可忽略）— 早期暂态里
   kIIR1Ltd 折叠对气体的敏感度差异，待查（tick-vs-存档粒度最可疑）。
2. K_MT PIN-only 455×：PIN 态是合成态（educt_pin_kpp.csv 规定 SALAAL=4e8），
   而盒子轨迹 SALAAL≡0 → 两侧全程结构零，455× 只活在合成 PIN 行的
   comparable 构造里，对实跑通量零影响。
3. K_MDL 24h+ K=0 / J≠0：K 在 SET_SO2 整体门内计算（SO2 燃料耗尽 → 门关
   → pHCloud=0 证实），Julia 保纯闭式（P4 记录在案的偏离，场景域耦合）。
   这是晚期实跑通量差异的已知来源，候选后续对齐项。
4. SO2uptkby* 行：K 宿主预计算成员全程冻结常量（如 H2O2 行 3.24e-19）、
   Julia 随氧化剂演化（7.9e-17→1.2e-13）；TMIO2 行 1051× 常差 —
   P4 so2mp 场景字面量 vs SetHetState 推导的既有差异，非 ⑤b 范围。
