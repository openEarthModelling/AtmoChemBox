> 注：本文档写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）

# GEOS-Chem 非均相系统完整拆解与剩余 53 行转换设计

日期：2026-10-31。状态：**设计稿，待批准后实施**。

上下文：direction A step 2 + option B 已落地（62 行 `gc-het-uptake` 经
`symbolic_rate` 进 RHS，10 行二阶 educt 走 `HetScenario.educt_conc`）；
选项 A（X_INIT 耗竭实验）与选项 C（Gap 3 松弛源）**已弃**（用户决定，
2026-10-31）。本设计的目标：**fullchem.eqn 的全部 1058 行反应都有可运行的
Julia runtime，freeze 不再丢行**。

本文从基本原理出发拆解 GEOS-Chem 的 het 系统，给出剩余三族的完整公式、
归纳结论、参数/环境分类法，以及逐族的具体转换方法。

---

## 0. 范围与账目

fullchem.eqn = **945 gas + 113 het** 行。转换分层账目：

| 层 | 状态 |
|---|---|
| 转换器（Python registry → YAML） | ✅ 100%：945 gas 全部真实类型（**零** `custom-geoschem` 占位）；113 het 行全部输出 custom-rate（115 YAML 行，+2 来自 HOCl+SO2 / HOBr+SO2 双通道拆分） |
| Freeze（YAML → Julia 机制） | ships 965 gas + 62 `gc-het-uptake` = 1027 行；**drop 53 行**（无 runtime 的三族，census 钉死） |
| Julia runtime | `gc-het-uptake` 已交付（GeosHetRates.jl：4 kernels + `symbolic_rate` + layer）；其余三族为零 |

缺口 = **53 行，三个族**：

| 族 | 行数 | 方程数（去重后函数组） | Fortran 来源 |
|---|---|---|---|
| `gc-het-halide-uptake` | 41 | 33 个 FUNCTION | `fullchem_RateLawFuncs.F90`（共 1179 行） |
| `gc-het-sulfate-seasalt`（K_MT 1–6） | 6 | — | `fullchem_SulfurAqChem`（SulfurChemFuncs.F90 120–320） |
| `gc-het-aqueous`（K_CLD 1–6） | 6 | — | `SET_SO2` + `AQCHEM_SO2`（SulfurChemFuncs.F90） |

（registry 单例族 `gc-het-n2o5` / `gc-het-iepox` 在 fullchem.eqn 中 0 行
——其物理已内嵌在 uptake 行内，无需动。）

被 drop 行的 YAML 现状：halide 只有 `het-params: {function: 名字}` 占位；
K_MT/K_CLD 只有 `index`。**"转换"= 补齐 het-params 物理 + Julia kernel +
场景字段 + freeze 解封 + 测试**，五件事。

---

## 1. 基本原理

53 行共享同一条物理链：**气体扩散到表面 → 被表面/液相反应吃掉 → 云的
夹带限制 → 二阶限制折算**。四个模块，每个都是封闭公式。

### 1.1 电阻器模型：`Ars_L1k`（一阶损失频率）

气体分子损失要过两道串联阻力——气相扩散（爬到表面）与表面反应（被吃掉）：

$$
k \;=\; \frac{A}{\dfrac{r}{D_g} \;+\; \dfrac{2.749\times10^{-4}\,\mu}{\gamma\,T}}
\qquad
D_g \;=\; \frac{9.45\times10^{17}}{n}\,T\sqrt{0.0347+\mu^{-2}}
$$

其中 $A$ = 表面积密度 [cm²/cm³]，$r$ = 粒径 [cm]，$\mu=\sqrt{M}$
（分子量平方根，g/mol），$\gamma$ = 反应摄取系数（无量纲），$n$ = 空气数密度
[molec/cm³]，$T$ [K]。守卫：$\gamma<10^{-30}$ 或 $r<10^{-30}$ → $k=0$
（这就是 GeosHetRates.jl 已有的 γ=0 → area/Inf = 0 结构性零扰动语义）。

### 1.2 Schwartz 反应摄取：γ 的来源

对反应性液相摄取，γ 不是常数，由 Henry 溶解 + 液相动力学 + 扩散反应
长度共同决定（Schwartz 模型，串联"表面调节"与"体反应"两个电阻）：

$$
\gamma \;=\; \left(\frac{1}{\alpha}+\frac{1}{g_b}\right)^{-1}
\qquad
g_b \;=\; \frac{4RT\,H_X\,\sqrt{D_l\,k_{\text{tot}}}}{\bar c}\;
C_{\text{corr}}(r,\,l_r)
$$

$$
\bar c = \sqrt{\frac{8RT}{\pi M_X}}\times 10^2,\quad
H_X = H_0\,e^{\Delta H\,(1/T-1/298)},\quad
l_r=\sqrt{\frac{D_l}{k_{\text{tot}}}},\quad
k_{\text{tot}} = \sum_i a_i C_i
$$

$$
C_{\text{corr}}(x) = \coth x - \frac{1}{x},\quad x=\frac{r}{l_r}
\;\;(\to 1\ \text{当}\ x>10^3;\ \to x/3\ \text{当}\ x<0.1)
$$

分支比 $\mathrm{branch}_i = k_i/k_{\text{tot}}$ 决定产物去向。
$\alpha$（质量调节系数）、$D_l$（液相扩散系数）、$H_0,\Delta H$（Henry）、
$a_i$（各液相通道 pseudo-一阶系数）是**每族/每行的常数**；
$C_i$（Cl⁻、Br⁻、HSO₃⁻、SO₃²⁻、H⁺，mol/L）是**环境量**。

### 1.3 云中摄取：`CloudHet`（Holmes et al. 2019 夹带限制）

部分云覆盖网格里，云内损失频率要先算云内（面积除以云量），再经夹带
限制折算成网格平均：

$$
k_I = \sum_{\phi\in\{\text{liq},\text{ice}\}}
\mathrm{Ars\_L1k}\!\left(\frac{A_\phi}{f_{\text{cld}}},\,r_\phi,\,\gamma_\phi,\,\mu\right)\!\cdot\,\mathrm{br}_\phi,
\qquad
\mathrm{br} = \frac{\sum_\phi k_\phi\,\mathrm{br}_\phi}{k_I}
$$

$$
\kappa = k_I\,\tau_c\ (\tau_c=3600\,\mathrm{s}),\quad
\varphi = \frac{f_{\text{cld}}}{f_{\text{clear}}},\quad
\xi = \frac{\varphi-\kappa-1}{2}+\frac{\sqrt{1+\varphi^2+\kappa^2+2\varphi+2\kappa-2\varphi\kappa}}{2}
$$

$$
k_{\text{het}} = \frac{k_I}{1+1/\max(\xi,0)}\cdot \mathrm{br}
$$

守卫：$f_{\text{cld}}<10^{-4}$ 或 $A_{\text{liq}}+A_{\text{ice}}\le 0$ → 0。

### 1.4 二阶限制折算：`kIIR1Ltd`

二阶 het 行（气体 X + 库 Y）假设 Y 充裕、X 限制，把一阶损失率折算成
有效二阶速率（box 语义里 Y 是外置库，与 option B 的 `educt_conc` 精确对应）：

$$
k_{II} = \frac{k_I}{[\,Y\,]}\quad([\,Y\,]>1\ \text{molec/cm}^3\ \text{时};\ \text{否则}\ 0)
$$

寿命下限保护：$\tau_{\min}=10^{-3}$ s，任一反应体寿命短于它则
$k_I \to 10^{3}$ s⁻¹ 重折算。

### 1.5 水相平衡链：K_CLD 的前置（也是 halide SO₂ 通道的环境来源）

给定 $T,P,\mathrm{LWC},[\mathrm{H^+}],\mathrm{Mn},\mathrm{Fe}$ 后，亚硫酸盐
解离与 Henry 增强是**封闭代数**（无迭代）：

$$
K_{s1}=1.30\times10^{-2}e^{6.75(\frac{298.15}{T}-1)},\quad
K_{s2}=6.31\times10^{-8}e^{5.05(\frac{298.15}{T}-1)}
$$

$$
X_{\mathrm{SO_2,aq}}=\frac{1}{1+\frac{K_{s1}}{H}+\frac{K_{s1}K_{s2}}{H^2}},\quad
X_{\mathrm{HSO_3^-}}=\frac{1}{1+\frac{H}{K_{s1}}+\frac{K_{s2}}{H}},\quad
X_{\mathrm{SO_3^{2-}}}=\frac{1}{1+\frac{H}{K_{s2}}+\frac{H^2}{K_{s1}K_{s2}}}
$$

$$
F_{\mathrm{SO_2}}=H_{\mathrm{SO_2}}\Big(1+\frac{K_{s1}}{H}+\frac{K_{s1}K_{s2}}{H^2}\Big),\quad
H_{\mathrm{SO_2}}=1.22\,e^{10.55(\frac{298.15}{T}-1)},\quad
X_{\mathrm{SO_2,g}}=\frac{1}{1+F_{\mathrm{SO_2}}RT\,\mathrm{LWC}}
$$

（$\mathrm{H_2O_2}$、$\mathrm{O_3}$ 各有同型的 $F,\,X_g$ 一套。）派生量

$$
\mathrm{SIV}=F_{\mathrm{SO_2}}X_{\mathrm{SO_2,g}}[\mathrm{SO_2}]P,\qquad
[\mathrm{HSO_3^-}]_{\mathrm{aq}}=\mathrm{SIV}\cdot X_{\mathrm{HSO_3^-}},\quad
[\mathrm{SO_3^{2-}}]_{\mathrm{aq}}=\mathrm{SIV}\cdot X_{\mathrm{SO_3^{2-}}}
$$

正是 halide 族 `HOClUptkByHSO3m/SO3mm` 通道用的
`H%HSO3_aq / H%SO3_aq`——**两族经环境耦合，前置链只算一次**。

**物理图像**（为什么公式长这样）：云滴是微型液相反应器，四道关卡——
① 溶解（Henry，被电离放大 $F_{\mathrm{SO_2}}$）；② 电离配分（pH 选
S(IV) 形态）；③ 液相氧化（H₂O₂ 酸催化主导 / O₃ 偏爱 SO₃²⁻、速率差
数量级 / Mn-Fe 协同催化，产物 SO₄²⁻ 不挥发 = 不可逆）；④ 几何折叠
（LWC 体积比 + FC 云量）。K_CLD 是把这台反应器**折算成气相等效速率**
的打包，不是 Arrhenius 速率常数。公式链是封闭代数，因为它已经假设
解离/Henry 平衡瞬时成立（电离 ~秒 vs 气相化学 ~小时的时间尺度分离）。
Fortran 实现的 ~1500 行里公式链只占 ~40 行，其余全是在线解 pH
（碱度预算的牛顿迭代 + 7 对 k/dk 导数函数）——本设计将其场景化。

> **注**：`fullchem_HetDropChem`（SulfurChemFuncs.F90 414–808）是对
> SO₂+H₂O₂ / SO₂+O₃ / 金属催化 / HOCl+SO₂ 这些刚性对的**解析子步进**
> （对 $\dot R_1=\dot R_2=-kR_1R_2$ 的精确解，v/v/timestep 增量），
> 是 GEOS-Chem 粗步长下的数值替代方案。ODE 路径（ChemMechSim 自适应
> 步长积分）**不需要**它——K_CLD 速率直接作为反应速率即可，与 KPP
> 语义一致。不转换。

---

## 2. 系统拆解：Fortran 侧架构

三层调用结构：

```
层 1  行函数（41 halide + 6 K_MT + 6 K_CLD）
        相组合（晴空气溶胶 / 平流层 / 冰 / 云）
        × branch 系数
        → kIIR1Ltd 折算            ← 层 3
层 2  Gam_* γ 子程序（8 个）       ← 全部是 §1.2 的同一个模板 + 常数变体
        或常数 γ / 查表（平流层、冰）
层 3  共享工具：Ars_L1k、CloudHet、kIIR1Ltd、ReactoDiff_Corr、Br2_Yield
```

**HetState 是环境的单一来源**（`H%xxx` 字段）。GEOS-Chem 每 chemistry
step 在 KPP 积分**之前**预计算全部速率并保持固定——即零阶保持（ZOH）。
GeosHetRates.jl 的 60 s 刷新层与之同构；转换就是把 Fortran 的
"step 前预计算" 映射到 "tick 预解析 + RHS 符号式"。

`Gam_*` 八个子程序的模板变体表（层 2 → 归纳为一张常数表）：

| 子程序 | $\alpha$ | $D_l$ | Henry | 通道 $k_i$ | 备注 |
|---|---|---|---|---|---|
| `Gam_ClNO2` | 0.01 | 1e-5 | 常数 $4.5\times10^{-2}\cdot$bar | $10^7[\mathrm{Cl^-}]$；$\frac{0.101}{H_X^2 D_l}[\mathrm{Br^-}]$ | $[\mathrm{H^+}]\ge2$ 时禁 Cl 通道 |
| `Gam_ClNO3_Aer` | 0.108 | 5e-6 | 无（Henry 已折进 $K_0$） | $K_0=(1.2\times10^5)^2$（水解）；$10^{12}[\mathrm{Br^-}]$ | 无 ReactoDiff_Corr |
| `Gam_HOBr_Aer/Cld` | 0.6 | 1.4e-5 | HENRY 表 (HOBr) | $2.3\times10^{10}[\mathrm{Cl^-}][\mathrm{H^+}]_1$；$1.6\times10^{10}[\mathrm{Br^-}][\mathrm{H^+}]_2$；云版加 $2.6\times10^7[\mathrm{HSO_3^-}]$、$5\times10^9[\mathrm{SO_3^{2-}}]$ | pH clamp（§3.1） |
| `Gam_HOCl_Cld/AER` | 0.8 | 2e-5 | HENRY 表 (HOCl) | 云：$1.5\times10^4[\mathrm{H^+}][\mathrm{Cl^-}]$、$2.8\times10^5[\mathrm{TSO_3}]_{\mathrm{aq}}$；气溶胶：$1.5\times10^4[\mathrm{H^+}][\mathrm{Cl^-}]$ 单通道 | — |

常数/简单式 γ 通道（层 2 的另一半）：

$$
\text{平流层: } \gamma_{\text{SUL}}=0.2,\ \gamma_{\text{SLA}}=\text{KHETI\_SLA 查表},\
\gamma_{\text{IIC}}=0.3\ (\text{NAT}:0.004)
$$

$$
\text{冰: }\ \mathrm{Gam\_HOBr\_Ice}:\ \gamma_{\mathrm{HCl}}=0.25\,\theta_{\mathrm{HCl}},\quad
\gamma_{\mathrm{HBr}}=4.8\times10^{-4}\,\theta_{\mathrm{HBr}}\,e^{1240/T}
$$

$$
\mathrm{Gam\_ClNO3\_Ice}:\ g_1=0.24\,\theta_{\mathrm{HCl}},\ g_2=0.56\,\theta_{\mathrm{HBr}},\
g_3=\Big(20+\frac{\bar c}{k_{ks}\,\theta_{\mathrm{HNO_3}}^{\prime}}\Big)^{-1},\
k_{ks}=4\times5.2\times10^{-17}e^{2032/T}
$$

（$\theta$ = 冰面覆盖份数，环境量；$\theta'$ =
$10^{15}-3\times2.7\times10^{14}\theta_{\mathrm{HNO_3}}$。）

分支特例（行函数层）：HOBr+HCl 的
$\mathrm{branch}=\mathrm{branch}_0\times0.1$，且
$\mathrm{Br/Cl}\le5\times10^{-4}$ 时改为
$\mathrm{branch}_0\,(1-Y_{\mathrm{Br_2}})$，
$Y_{\mathrm{Br_2}}=\mathrm{clip}(0.41\log_{10}(\mathrm{Br/Cl})+2.25,\,0,\,0.9)$；
碘系 `IbrkdnByAcid*` 的 IBr:ICl = 0.15:0.85（行常数）。

---

## 3. 三族公式明细（含每符号归属）

标记：**【行】**= het-params 常数；**【环】**= HetScenario 字段（tick
预计算）；**【态】**= ODE 状态浓度（mass action 自动处理）；
**【温】**= $T$ 光滑依赖（RHS 内联或 tick 解析）。

### 3.1 gc-het-halide-uptake（41 行）

每行的总骨架：

$$
k^{(1)} = \underbrace{\sum_{\phi\,\in\,\text{晴空}}\mathrm{Ars\_L1k}(A_\phi,r_\phi,\gamma_\phi,\mu)\cdot \mathrm{br}_\phi}_{A_\phi,r_\phi\ 【环】;\ \gamma_\phi\ \text{见层 2}}\;+\;\mathrm{CloudHet}(\ldots)\;+\;\underbrace{\text{平流层项}}_{A_{\text{SLA/IIC}}【环】=0\ \text{时为} 0}
$$

$$
k_{\text{final}} = \mathrm{kIIR1Ltd}\big([\,X\,]_{\text{gas}},\ [\,Y\,]_{\text{educt}},\ k^{(1)}\big)
\qquad [\,X\,],[\,Y\,]\ 【态】
$$

41 行按反应组（educt → 产物）：

| 组 | 行数 | 方程样例 | γ 来源 |
|---|---|---|---|
| BrNO₃ | 2 | `BrNO3 + H2O → HOBr + HNO3`；`+ HCl → BrCl + HNO3` | Gam_ClNO3_Aer / 常数 |
| ClNO₃ | 7 | `ClNO3 + H2O → HOCl + HNO3`；`+HCl→Cl2`；`+HBr/BrSALA/BrSALC→BrCl`；`+SALACL/SALCCL→Cl2` | Gam_ClNO3_Aer + Ice |
| ClNO₂ | 6 | `ClNO2 + SALACL/SALCCL/HCl → Cl2 + HNO2`；`+BrSALA/BrSALC/HBr → BrCl + HNO2` | Gam_ClNO2（云+SSA 双相） |
| HOCl | 6 | `HOCl + HCl/HBr/SALACL/SALCCL → Cl2/BrCl + H2O`；`+ SO2 → SO4 + HCl`（HSO3m、SO3mm 两通道，各一行） | Gam_HOCl_Cld / AER |
| HOBr | 8 | `HOBr + HBr/HBr→Br2`；`+HCl/SALACL/SALCCL→BrCl`；`+BrSALA/BrSALC→Br2`；`+SO2→SO4+HBr`（两通道） | Gam_HOBr_Aer/Cld + Ice |
| 碘系 Ibrkdn | 12 | `IONO/IONO2/HOI + BrSALA/BrSALC → IBr(…)`；`+ SALACL/SALCCL → ICl(…)` | 常数 γ（调用点传入）+ 酸性 SSA gate |

**educt 归属关键**：26 行的 educt 是气溶胶示踪物
（SALACL×7、SALCCL×7、BrSALA×6、BrSALC×6）→ 与 option-B 完全同构，
freeze 时 strip + `educt_conc` 处方；其余 15 行纯气体 educt
（HCl、HBr、H₂O、SO₂），保留为状态反应物。HOCl/HOBr+SO₂ 的两通道行
方程相同 → 需要 duplicate 标记（既有 writer 已支持）。

### 3.2 gc-het-sulfate-seasalt（K_MT 1–6，6 行）

$$
k_{\text{ex}} = \mathrm{Ars\_L1k}\big(A_{\text{bin}},\,R_{\text{bin}},\,\gamma_{\text{row}},\,\mu_{\text{gas}}\big),\qquad
\mathrm{K\_MT}(i)=\mathrm{kIIR1Ltd}\big([\,X\,]_{\text{gas}},\,[\mathrm{SALAAL/SALCAL}],\,k_{\text{ex}}\big)\;\big/\;[\mathrm{O_3}]\ (\text{仅 } i=1,4)
$$

$$
\text{gate}:\ [\mathrm{SALAAL}] > 0.1\ \wedge\ [\mathrm{O_3}]>10^{10}\ (i=1,4)
$$

| 量 | 值/说明 | 归属 |
|---|---|---|
| $\gamma_{\text{row}}$ | SO₂+O₃ 行 0.11；HCl 行 0.07；HNO₃ 行 0.5 | **【行】** |
| bin 索引 | 11（细模碱度海盐 SALAAL）/ 12（粗模 SALCAL） | **【行】** |
| $A_{\text{bin}},R_{\text{bin}}$ | 湿气溶胶面积/半径 | **【环】** |
| ÷[O₃] 折算 | tick 解析时用当时 [O₃]，方程保持 order 3（KPP 通量 $=\mathrm{K\_MT}\cdot[\mathrm{SO_2}][\mathrm{SALAAL}][\mathrm{O_3}]$ 中 O₃ 精确相消） | 【态】 |

**SALAAL/SALCAL 完全环境化**（2026-10-31 与用户确认；替代早先"库初值"
提法，更干净）。strip 双侧：rows 2/3/5/6 只有 LHS educt（现有
`strip_second_order_educts` 直接可用）；rows 1/4 需额外删产物侧
`- SALAAL/- SALCAL` token——**唯一新机器**（~10 行）。碱度浓度**复用
`educt_conc` 字段**（与 uptake 的 10 个 educt 同一机制，零新增字段），
gate 每 tick 对场景值判断。依据：(i) **与既有立场自洽**——气溶胶面积/
半径已是外部维持的场景量，同一气溶胶种群的碱度没有理由例外；(ii)
**代数恰好精确**——Fortran 通量
$\frac{k_{\text{ex}}}{[\mathrm{SALAAL}][\mathrm{O_3}]}\cdot[\mathrm{SO_2}][\mathrm{SALAAL}][\mathrm{O_3}]=k_{\text{ex}}[\mathrm{SO_2}]$，
状态 SALAAL 在速率里被 mass action 精确相消（kIIR1Ltd 的"educt 充裕"
假设），strip 后在 tick 时刻逐点相等（O₃ tick 冻结与 Fortran step
冻结同语义）；"净 −2 不能 strip"只适用于**保留状态物种**的前提——
环境化立场下 `- SALAAL` 产物项是气溶胶簿记，气体侧化学计量
（SO₂+O₃→SO₄、HCl→SALACL、HNO₃→NIT）才是 ODE 该管的；(iii) 场景
默认 0 → gate $[\mathrm{SALAAL}]>0.1$ 关 → **结构性零扰动自动保持**。
代价：失去碱度自耗竭动力学——缓解：场景支持时间函数 `t -> scenario`，
想要老化给一条衰减曲线即可（比状态耗竭更可控）。已知接缝：K_MT(2)/(5)
生产**状态** SALACL/SALCCL（惰性诊断量），与 halide 族读的场景
`educt_conc["SALACL"]` 不联动——GEOS-Chem 盒子语义本就如此；日后可让
tick 函数（本就拿到 `(sc, c)`）派生联动，留作精化不承诺。

### 3.3 gc-het-aqueous（K_CLD 1–6，6 行）

共享前置 = §1.5 全链（输入 $T,P,\mathrm{LWC},\mathrm{FC},[\mathrm{H^+}],
\mathrm{Mn},\mathrm{Fe}$ 全【环】，每 tick 一次，6 行公用）。
液相速率常数（族内固定，写死 kernel）：

$$
k_{\mathrm{H_2O_2}}=6.31\times10^{14}e^{-4760/T},\quad
K_{O0}=2.4\times10^{4},\quad K_{O1}=3.49\times10^{12}e^{-4830/T},\quad K_{O2}=7.32\times10^{14}e^{-4030/T}
$$

$$
H_{\mathrm{O_3}}=1.13\times10^{-2}e^{8.51(\frac{298.15}{T}-1)},\quad
K_1=7.9\times10^{2}e^{-16.44(\frac{298.15}{T}-1)},\quad
K_2=2.5\times10^{7}e^{-6.04(\frac{298.15}{T}-1)}
$$

$$
K_{\mathrm{HMS}}=3.6\times10^{3}e^{-15.09(\frac{298.15}{T}-1)},\quad
K_{\mathrm{HMS2}}=2.65\times10^{8}e^{-5.03(\frac{298.15}{T}-1)},\quad
\Delta_{\mathrm{OH}}=10^{-19}\ \mathrm{[M\,cm^3/molec]}
$$

六行速率（$\mathrm{FC}$ = 云量；实际通量再乘方程反应物浓度，全【态】）：

$$
\mathrm{K\_CLD}(1)=k_{\mathrm{H_2O_2}}\,K_{s1}\,F_{\mathrm{H_2O_2}}\,F_{\mathrm{SO_2}}\,X_{\mathrm{H_2O_2,g}}\,X_{\mathrm{SO_2,g}}\,P\,\mathrm{LWC}\,RT\cdot\mathrm{FC}
$$

$$
\mathrm{K\_CLD}(2)=\big(K_{O0}X_{\mathrm{SO_2,aq}}+K_{O1}X_{\mathrm{HSO_3^-}}+K_{O2}X_{\mathrm{SO_3^{2-}}}\big)F_{\mathrm{SO_2}}\,X_{\mathrm{SO_2,g}}\,H_{\mathrm{O_3}}\,X_{\mathrm{O_3,g}}\,P\,\mathrm{LWC}\,RT\cdot\mathrm{FC}
$$

$$
\mathrm{K\_CLD}(3)=F_{\mathrm{SO_2}}\,X_{\mathrm{SO_2,g}}\big(750\,\mathrm{Mn}+2600\,\mathrm{Fe}+10^{10}\,\mathrm{Mn\,Fe}\big)\mathrm{LWC}\,RT\cdot\mathrm{FC}
$$

$$
\mathrm{K\_CLD}(4)=\big(K_1 X_{\mathrm{HSO_3^-}}+K_2 X_{\mathrm{SO_3^{2-}}}\big)F_{\mathrm{SO_2}}\,X_{\mathrm{SO_2,g}}\,P\,\mathrm{LWC}\,RT\cdot\mathrm{FC}
$$

$$
\mathrm{K\_CLD}(5)=K_{\mathrm{HMS}}\,\frac{K_{w1}}{[\mathrm{H^+}]}\times0.7\cdot\mathrm{FC},
\qquad
\mathrm{K\_CLD}(6)=\frac{K_{\mathrm{HMS2}}\,\Delta_{\mathrm{OH}}\,[\mathrm{OH}]_{\text{gas}}\times0.7\cdot\mathrm{FC}}{[\mathrm{SO_2}]}
$$

（K_CLD(6) 的 [OH(aq)] 由 $\Delta_{\mathrm{OH}}\times$ 气相 [OH] 近似；
÷[SO₂] 是"方程加回 SO₂ 反应物"的补偿折算，Fortran 要求
[SO₂] > MINDAT。K_CLD(5) 的 $K_{w1}$ = 水解离相关常数，实施时从
Fortran 原文核对。）

**pH 的来历是唯一的深水区**：SET_SO2/GET_HPLUS 那 ~1500 行（含 7 对
$k$/$dk$ 解离函数和牛顿迭代）只是为在线解 $[\mathrm{H^+}]$。本设计将
pH 场景化（§6.4），整段绕开。

---

## 4. 归纳结论

41 个 Fortran 代码单元收敛成 **4 个 kernel + 1 个 γ 模板 + 2 张常数表**：

| 单元 | 数量 | 归纳为 | 状态 |
|---|---|---|---|
| `Ars_L1k` / `CloudHet` / `kIIR1Ltd` | — | 既有 kernel | ✅ 已在 GeosHetRates.jl |
| `Gam_*_Cld/Aer` 六子程序 | ~30 处调用 | Schwartz-γ 求值器（1 个函数 + 常数行） | 新增（~60 行） |
| 常数 γ 平流层/冰通道 | ~8 | 常数表 + 既有 resistor；对流层盒子面积=0 → 结构性零 | 配置 |
| K_MT 6 行 | — | 常数 γ + 既有 kernel 组合 | 零新物理 |
| K_CLD 6 行 | — | 封闭代数块（共享前置 + 6 条式子） | 新增（~80 行） |

### 4.1 统一 RHS 公式原则（2026-10-31 与用户确认：tick 解析 γ，不解析 k_j）

**uptake 型行（halide、K_MT 及未来族）的 RHS 全部同形**：

$$
k_j \;=\; \sum_{\phi}\mathrm{Ars\_L1k}\big(A_\phi,\,r_\phi,\,\gamma_{j,\phi},\,\mu_j\big)\cdot\mathrm{branch}_{j,\phi}\;+\;\mathrm{CloudHet}\big(\ldots,\gamma_{j,\text{liq}},\gamma_{j,\text{ice}},\ldots\big)
$$

- $\gamma$ 光滑（常数、$e^{a/T}$、$T^2$）→ 内联符号式（既有 smooth 行先例）；
  分支（Schwartz 模板、pH clamp）→ tick 解析成命名参数
  `het_gamma_{j}_{phase}`（默认 0）+ `het_branch_{j}_{phase}`
- **kIIR1Ltd 守卫折进 tick 的 γ 计算**：寿命下限 $k_I\le10^3$ s⁻¹ 等价于
  γ 上限（Ars_L1k 对 γ 单调）
  $\gamma_{\max}=\frac{2.749\times10^{-4}\mu}{T\,(A/10^{3}-r/D_g)}$，
  取 $\gamma_{\text{eff}}=\min(\gamma,\gamma_{\max})$——tick 分辨率下精确
  等价，RHS 零分支零守卫；educt 贫乏守卫由场景 `educt_conc ≥ 1` 保证

相对 $k_j$ 方案的收益：γ 有物理身份（文献可比、可做敏感性旋钮）；只冻结
γ，$T$/NUMDEN 在电阻器里保持实时（tick 内温度漂移仍被 RHS 跟踪）；
recompute 测试升级为逐量钉死（直接对拍 `Gam_*` 输出）；参数量同量级
（每行 1–3 个）。

**K_CLD 行没有 γ**（水相反应器不是表面摄取，不硬造等效 γ）——同一原则
换载体：tick 解析**共享物理中间量**（$X_{\mathrm{SO_2,g}},F_{\mathrm{SO_2}},
X_{\mathrm{HSO_3^-}},X_{\mathrm{SO_3^{2-}}},X_{\mathrm{H_2O_2,g}},
X_{\mathrm{O_3,g}}$ 等）为命名参数（Symbolics 名字同一性：一次 mint、
6 行共享），RHS 保留 §3.3 乘积公式本身（给定参数后全光滑）。

**既有 62 行不 retrofit**（branchy 行已按 $k_j$ 落地、被测试钉死）；新三族
从 γ 式起步，两种形态在 `symbolic_rate` 共存，统一 retrofit 留作后续
机械工作。

---

## 5. 三分类法：【行】/【环】/【态】

判据（三条问题）：

1. **换一行反应，这个数变吗？** 变 →【行】（Fortran `PARAMETER ::`
   与字面量；物种元数据 $\mu$、HENRY 表条目也算）
2. **换一个格子/时刻，这个数变吗？** 变 →【环】（Fortran `H%xxx`
   HetState 字段）
3. **它是气体物种浓度吗？** →【态】（Fortran `C(ind_xxx)`；mass action
   自动乘，**绝不进参数**）

【温】是【环】的特例（$T$）：光滑依赖（$e^{a/T}$ 型）可留 RHS 内联，
带 clamp/分支的随 tick 解析——沿用既有 smooth/branchy 分类。

**HetScenario 新增字段清单**（约 15 个，一次加齐三族共用）：

| 用途 | 字段 | 服务的族 |
|---|---|---|
| 液相离子 | `Cl⁻_SSA/Cld`, `Br⁻_SSA/Cld`, `H⁺_SSA/Cld/lCl`（mol/L） | halide |
| 硫液相 | `HSO3_aq`, `SO3_aq`, `TSO3_aq` | halide（+K_CLD 前置派生） |
| 冰面 | `θ_HCl`, `θ_HBr`, `θ_HNO3` | halide |
| 海盐气溶胶 | `aClArea/aClRadi`（酸性 SSA）、bin11/12 面积半径 | halide、K_MT |
| 云 | LWC、FC、（CldFr/aLiq/aIce/rLiq/rIce 已有） | K_CLD |
| 金属 | `MnII`, `FeIII` | K_CLD |
| 库浓度 | SALAAL/SALCAL（环境化 2026-10-31：strip 双侧 + **复用 `educt_conc`**，非初值非新字段）、26 个 strip educt | K_MT、halide |
| 既有 | NUMDEN、ClearFr、xArea/xRadi（+SLA/IIC 下标） | 全部 |

---

## 6. 转换方法（逐族实施）

### 6.0 通用四件套（照 gc-het-uptake 先例）

1. **Python 表**：`parsers/rate_registry/` 新增手写查找表（`het_uptake.py`
   UPTAKE_TABLE 模式），替换 `_make_vararg_extractor` 占位，物理常数进
   `het-params`
2. **Julia kernel + struct**：GeosHetRates.jl 新族 struct + handler +
   `symbolic_rate`/`_row_plan`（`rx::ReactionData` 必须显式类型——
   歧义教训）
3. **freeze 解封**：`DROPPED_CLASSES` 移除该族，census 钉新值
4. **测试**：Python ref（`tests/test_het_*_params.py`，从 Fortran 体
   重算）+ Julia 镜像 ref（`test_geos_het_rates.jl`）+ 零扰动回归
   （全默认 0 场景 → 结构性零扰动 ≤ 既有噪声底 1.66e-12 mol/m³）

### 6.1 P1：K_MT（6 行）——打通第二族全链路

- 表：每行 4 个数（γ ∈ {0.11, 0.07, 0.5}、bin ∈ {11, 12}、gate 类型、
  ÷O₃ 标志）+ 气体 $\mu$
- kernel：**零新物理**——γ 是行常数 → **全符号式电阻器**（场景 bin
  面积/半径参数，§4.1 统一公式）；tick 仅解析 `kIIR1Ltd` fold
  （§4.1 γ 上限守卫）、÷[O₃] 折算与 gate `[SALAAL]>0.1 ∧ [O₃]>1e10`
- 场景：bin11/12 面积半径 + **SALAAL/SALCAL 环境化**（§3.2：strip 双侧
  ——rows 1/4 需产物侧 strip 新机器，复用 `educt_conc` 字段，非初值）
- 风险最小（复用度 ~100%，唯一新增是产物侧 strip），先交付以验证链路
- 预期：碱度按场景处方维持（默认 0 → gate 关 → 行结构性零）；想要
  老化/耗竭行为，场景给时间函数 SALAAL(t) 衰减曲线即可（§3.2）

**实施记录（2026-10-31 完成，与上述计划一致）**：

- Python 表 `parsers/rate_registry/het_k_mt.py`（6 行：γ/bin/SALAAL·SALCAL
  配对/÷O₃ 标志/气体 μ）；`tests/test_het_k_mt_params.py` 83 例含
  `gas_cap`/`educt_cap`/`o3_gate_off`/`educt_gate_off`/`gas_zero` 五个
  边界态；writer het-params 改为恒 block style（freeze 的
  `second-order:` 行匹配依赖它——flow style 曾把 16 次 strip 漏成 10）
- Julia：`GeosKMT` struct + `symbolic_rate`（γ_eff 电阻器 + ÷O₃ 的
  `k_{j}_o3inv` 参数折叠）+ `_row_plan` + handler；driver
  `het_type = Union{GeosHetUptake,GeosKMT}`（`isa` 接受 Union，BoxCore
  零改动）
- **两处 IEEE 语义修正**（Fortran 直接除法，1/0.0=Inf）：
  `kiir1_ltd` 的 `_safe_div(1/kIEduct, 0.0)`=0 会**误触 educt 寿命
  下限**（零气态 → Fortran lifeB=Inf → 两下限皆假 → kII=kI/cE）；
  K_MT 的 `gas_zero` 态暴露了它。改为直接除法后 Julia 1/0.0=Inf 与
  Fortran 一致（Python ref 同款 `math.inf` 模拟）
- rows 1/4 产物侧 strip 落地：`drop_minus_educt` 符号化 token 重排，
  `- SALAAL/- SALCAL` 碱度返还 token 与 educt 一起离开方程
- 测试位置：`julia/test_geos_het_rates.jl` K_MT 块（转写对拍 42、
  γ 路径对拍 42、cap/gate 钉值 19、默认零扰动 12、fixture 分解不变式、
  全 freeze census 68 行）；fixture `julia/het_k_mt_fixture.yaml`
  （10 物种 stage，注意 `load_mechanism` 需要顶层 `species:` 段）

### 6.2 P2：halide（41 行）

- 表：41 行 × {γ 模板 ID, $\alpha$, $D_l$, Henry(H₀,ΔH 或常数),
  通道系数 $a_i$ 列表, pH-clamp 标志, branch 系数(0.1、Br₂_Yield、
  0.85/0.15), 相组合标志, $\mu$, educt 名}
- kernel：Schwartz-γ 求值器（§1.2 一个公式）+ 既有三个 kernel 的组合；
  **tick 解析 `het_gamma_{j}_{phase}` + `het_branch_{j}_{phase}` 参数
  （含 §4.1 γ 上限守卫），RHS 保持统一电阻器公式**（§4.1）
- 26 行 educt-strip：复用 `strip_second_order_educts`（freeze 脚本
  泛化：educt 集合从 uptake 表扩到 halide 表）；HOCl/HOBr+SO₂ 双通道行
  加 duplicate 标记
- **平流层分支不实现**：stratBox gate 默认关（对流层盒子），
  SLA/IIC 面积缺省 0 → 结构性零；行保留，后续需要时打开
- HSO3/SO3 环境字段由 §3.3 前置链派生（与 P3 共享，可先给常数场景值）

**实施记录（2026-10-31 完成，与计划的偏差两处，见 ★）**：

- Python 表 `parsers/rate_registry/het_halide.py`（HALIDE_TABLE：33 函数 →
  41 行；8 个 Schwartz-γ 模板 + branch/gate 文法 + Ibrkdn 调用点 γ 经
  `wants_raw` 合并；15 行 `state-second-order` 气相 educt 留在方程、
  26 行 `second-order` 气溶胶 educt strip）；`tests/test_het_halide_params.py`
  248 例（γ 模板内核独立转写 + 求值器对拍 + 边界态）
- freeze：1074 = 965 gas + 62 uptake + 6 K_MT + 41 halide；42 处 strip
  （P1 的 16 + P2 的 26）；HOCl/HOBr+SO₂ 双通道行 duplicate 标记
- Julia：`GeosHetUptake` 复用（struct 加 `state_second_order`/`tail` 两
  字段 + 8 个 γ 模板 + branch 文法 + term 级 gate）；handler
  `gc-het-halide-uptake`；driver `het_type` 不变。**行分类三条路**：
  prescribed → `k_{j}_K1·mass_action`，state → `k_{j}_K2[·k_{j}_tail]·
  mass_action`，order-1 uptake → 项和 + 电阻子（唯一读 `ctx.T` 的路径）。
  **纯 halide fixture 的降低系统不含 T 参数**（二阶路径把整个电阻子折进
  tick 参数，RHS 零 T 引用；`symbolic_rate` 的 T 守卫因此只在 order-1
  分支）——被 fixture 分解不变式钉住
- handler 修一处真 bug：`reactants` 键是 `SpeciesID`（Int），
  `state-second-order` 的 String 名必须经 `name_to_id` 翻译再查
- driver `julia/het_box.jl`：KHETI_SLA 6→11（halide 读 3-5、7-11；旧
  6 元数组会在首个刷新 tick BoundsError）+ P2 卤化物组成场景字面量
  （`ph*` 字段是 [H⁺] mol/L **不是 pH**）；零扰动脚本 109 行 + Br/Cl 探针
- ★**两处审计修正**（Julia 严格 rel 对拍暴露，Python 端漏检）：
  1. `ClNO3uptkByH2O` 的 cloud term 漏 `gate: trop`（Fortran 的
     CloudHet 包在 `IF (.not. stratBox)` 里；对照 `BrNO3uptkByH2O` 的
     CloudHet **不**包裹——无 gate 才是对的，两行恰好相反）。
     Python 端漏检根因：`pytest.approx` 默认 abs=1e-12，把 state 行
     折算后的 ~1e-21 kII 全部变成恒真比较；halide + uptake 的
     recompute 均改 `abs=0.0`
  2. `ClNO3uptkBySALCCL` 的 Julia ref 转录漏了 ClearFr（Fortran :1408
     `area = ClearFr·xArea(SSC)`；Python ref 本来就对——"coarse bin 无
     frac 因子"指的是 branch，不是 ClearFr）
- ★**第三处（Julia 端，fixture 分解不变式抓住）**：tail 行的 θ 双重
  折叠——`_row_plan` 原用 `geos_het_k` 刷新 `k_{j}_K2`，而 state 行的
  `geos_het_k` 返回**已乘 tail** 的全 k（Fortran ref 语义），RHS 又乘
  `k_{j}_tail`，θ² 进 RHS。指纹干净利落：rel = 1−θ（θ=0.7→0.3，
  θ=0.2→0.8），恰 2 个 tail 行 × 7 态 − 4 个 gate 零态 = 10 败。此前
  T 守卫错误先行中断该 testset，故 run5 之前从未跑到比较。修复：拆出
  `_state_kii`（gate+项和+kIIR1Ltd，不乘 tail）供 plan 刷新裸 kII，
  `geos_het_k` 在其上乘回 tail（语义不变，recompute 328 不动）
- ★计划偏差：**平流层分支实现了**（SUL/SLA/IIC 项的 strat gate +
  ice-nat γ 双值，`strat_nat` 态全行对拍），而非计划的"gate 关掉不实现"
- 测试：`julia/test_geos_het_rates.jl` halide 块——recompute 328
  （41 行 × 7 态）、行分类 (15,26)+educt census、branch 边界 52、
  fixture 分解不变式（5 行 × 7 态，无 T 系统）、全 freeze census 1074；
  fixture `julia/het_halide_fixture.yaml`
- 验证（4 天 diurnal box）：零扰动 OVERALL 2.178e-04（≤1e-3 门槛，与
  P1 的 2.2e-4 持平；20 个关键物种、577 个共享保存点，卤素物种全为
  结构性 0——γ 模板默认组成下 γ=0）；het 模式**卤素循环从零起振**：
  Br 支 BrNO3 峰 ~15 ppt、HOBr ~25、Br2 ~11、HBr ~34（prescribed
  BrSALA/BrSALC 库持续注入），Cl 支较小（ClNO3 ~1 ppt、HCl ~2）+
  域间卤 BrCl，gas-only 运行中全部恒为 0；HOCl+SO₂ tail 行休眠
  （X_INIT 无 SO₂ 源，两运行 SO₂ 均 0）。主图故事较 P1 加深：OH
  100×、HO2 43× 压制，N2O5 ~1e6× 下降，O3 −29 %，HNO3 仍 ~5 个量级
  耗竭（K_MT 主导）。图：`figure_geoschem_het_vs_gas`（12 物种）重测
  契约 + 新图 `figure_geoschem_halide_cycle`（8 物种），各带 `--linear`
  伴图（`scripts/plot_geoschem_het_vs_gas.py`）
  **更正（2026-11-01）**：本条盒子数值在 ODE 单位折叠修复（§6.3 ★）
  **之前**测得——15 条 state-second-order 行与 K_MT div-o3 行当时以
  原始 CGS k 进 ODE（order-2 通道慢 ~X=6.02e17 倍）。零扰动数字不受
  影响（参数 0），order-1/prescribed 主导的定性故事（radical 压制、
  HNO3 耗竭、卤素循环起振的物种集）保持；幅度以 §6.3 修复后重测为准

### 6.3 P3：K_CLD（6 行）

**公式摆位（2026-10-31 与用户确认的设计决策）：RHS 零公式，整条链在
tick 层解析。**

| 层 | 放什么 |
|---|---|
| Scenario | 只放原始量：$T,P,\mathrm{LWC},\mathrm{FC},[\mathrm{H^+}],\mathrm{Mn},\mathrm{Fe}$（不含任何机制） |
| Tick 层（每 60 s） | §1.5 前置链算一次 → 解析**共享物理中间量**（$X_{\mathrm{SO_2,g}},F_{\mathrm{SO_2}},X_{\mathrm{HSO_3^-}},\ldots$）为命名参数（§4.1：一次 mint、6 行共享）；被 6 行 + halide SO₂ 通道共享 |
| RHS | §3.3 六条乘积公式**本身**（对共享参数光滑）× mass action——无 γ（水相反应器不是表面摄取，不硬造） |

依据：(i) 与既有 branchy/reactive-γ 模式同性质（guard/clamp + pH 分支
+ 共享前置）；(ii) GEOS-Chem 本身是 ZOH，其 chemistry step（20–30 min）
比我们的 60 s tick 粗一个量级——tick 预计算**比源模型更准**，无精度
代价。链中两处状态依赖（SIV→$[\mathrm{HSO_3^-}]_{\mathrm{aq}}$ 线性于
$[\mathrm{SO_2}]$、K_CLD(6) 的 $\div[\mathrm{SO_2}]$）按 K_MT 的
`kIIR1Ltd` 先例用 tick 时刻浓度折算。

- **pH 场景化**（推荐，待批）：$[\mathrm{H^+}]$、LWC、FC、Mn、Fe 是
  HetScenario 输入；备选 (a) 在线 pH（转 SET_SO2 迭代）暂不做——公式链
  封闭后，在线解出的也只是 pH 一个数，场景化与 option-B 哲学一致
- 表：het-params 只留 `index`（系数全是族内字面量，kernel 内嵌）
- 派生量 HSO3_aq/SO3_aq 同时喂 halide 的 SO₂ 通道（§1.5 耦合）
- 交付后 freeze 达到 **1080 行全量，零 drop**

**实施记录（2026-10-31/11-01 完成，与计划的偏差见 ★）**：

- 转换器侧**零改动**：`_extract_k_cld` 的扁平 schema（`type:
  gc-het-aqueous` + 顶层 `index`，无 het-params 块）本来就是全族形状
  ——P3 全部工作在运行时与验证
- freeze 解封：`DROPPED_CLASSES = ()`（P1/P2 期 K_CLD 是被 drop 的唯一
  类）；1080 = 965 gas + 62 uptake + 6 K_MT + 41 halide + 6 K_CLD；
  **零 strip**（6 行方程全原生的 2/2/1/2/1/3——SO₂/H₂O₂/O₃/CH₂O/HMS/OH
  都是气相 tracer，没有可剥的气溶胶 educt）；duplicate 92→94：K_MT(1)
  与 K_CLD(2) 共享 `SO2 + O3 => SO4`（S(IV) 氧化的海盐碱性与云内两条
  平行物理通道，writer 正确双标）；物种 357 不变；md5
  46df628e822d75c995bfd5ba7a6b5dba 字节可复现
  （2026-11-01 origin_mechanisms 重构后重冻结为
  989fcfdb12398463395c69c776ea486a，唯一差异是内嵌 `Source KPP:`
  provenance 头的路径行——见 `origin_mechanisms/README.md` output pins）
- Julia 运行时 `GeosKCld`：无 γ、无电阻子——**RHS 保留 §3.3 六条乘积
  公式本身**，对 ~29 个共享 tick 解析参数（KH2O2/Ks1/FHCH2O2/HCSO2/
  XH2O2g/XSO2g/XSO2aq/XHSO3/XSO3/FHCSO2/KO0/KO1/KO2/HCO3/XO3g/metcat/
  KHCHO1/KHCHO2/KHMS/KHMS2/Kw1/Hinv/HCHCHO/XCH2Og/P/LWC/RT/FC/CNVFAC）；
  `needs_T = false`（整条链含 T 的因子全部随中间量下 tick——halide
  state-second-order 先例；纯 K_CLD 系统无 T 参数，被 fixture 钉住）；
  Symbolics 名字恒等 → 一次 mint 6 行共享（29 个旋钮 + row-6 行内
  `k_{j}_so2inv` = 30 mint 名）；gate 关 → `_kcl_chain` 返回 `nothing`
  → 全参数 0 → 乘积 RHS 折叠结构性零（gate 只能零解析中间量，不能零
  原始输入：RHS 除法里 H=0 参数是 Inf → NaN——这是链整体下 tick 的
  根本理由，也是 RHS/环境分界线的判据：不连续或场景锁定的量必须
  跟中间量走 tick 层）
- 入口 gate（SET_SO2 :1069 + H⁺>0 除法守卫）：CldFr > 1e-4 ∧
  SO2·CNVFAC⁻¹ > 1e-20（v/v）∧ T > 258 ∧ LWC > 1e-20，LWC 是
  **云内**水含量（网格 LWC/FC）；CNVFAC = 1/NUMDEN
- row-6 ÷[SO₂] 补偿（SDE 2023-10-21）：方程除以 [SO₂] 使通量与 SO₂
  浓度无关；`k_{j}_so2inv` = 1/[SO₂] 每 tick 刷新，gate 关时刷新为 0
  （避免 0·Inf），fixture 分解不变式覆盖
- ★两处 doc-vs-Fortran 差异（转录以 Fortran 为准，双语测试同值）：
  KaqH2O2 用**纯 HCSO2**（不是 FHCSO2）；KaqHCHO 携带 HCHO 的 Henry
  因子 P·HCHCHO·XHCHOg。另 R = 0.08205 是 AQCHEM_SO2 自己的 :3272
  参数（≠ 模块 RGASLATM = 8.206e-2——第 5 位不同，破坏位对位）
- 测试：Julia `test_geos_het_rates.jl` K_CLD 块——独立转录重算 66
  （6 行 × 11 态，含 5 个 gate 态）、gate 边界 + pH 方向钉 47（H×10 →
  row 5 k×1/10；pH 4→6 时 O₃ 通道 HSO₃⁻→SO₃²⁻ 翻转 >100×，Hoffmann
  pH 开关；S(IV) 三电离配分和恒 1）、fixture 分解不变式 102（6 行 ×
  11 态，worst rel 3.7e-16，无 T 系统、30 参数全默认 0）、全 freeze
  census 1080（GeosKCld 计数 6）；全套 2218/2218 绿。Python
  `tests/test_het_aqueous_params.py` 79 例（跨语言同态对拍，
  `rel=1e-12, abs=0.0`——pytest.approx abs 空洞教训）；全套 1036 绿
- driver `julia/het_box.jl`：`het_type = Union{GeosHetUptake,GeosKMT,
  GeosKCld}`；场景加 LWC（3e-7 m³/m³ 云内，FC 0.05 → 网格 ~0.015
  g/m³）/P_atm/MnII/FeIII（云 H⁺ 复用 phCloud、云量复用 CldFr）；
  **SO₂ 播种**：het 模式 X_INIT 注入 0.4 ppb（气相冻结的 X_INIT 无
  SO₂，入口 gate 的 v/v 下限使 S(IV) 链在无源时永不激活；zero 模式
  不播——零扰动比较精确）
- ★**ODE 单位折叠缺失（P3 的 SO₂ 播种暴露，P1 起就存在）**：ChemMechSim
  以 mol/m³ 降低 ODE 且 `_mass_action` 是纯乘积 ∏c^ν，所以任何乘
  order-N mass action 的 CGS 行常数必须带因子 **ODE_X^(N-1)**，
  ODE_X = 6.02214076e17（气相 GeosRates 律在 load 时经 convert_afactor
  做的同一折叠；BoxCore `solve_run` 文档明确把折叠划给律——但 P1/P2
  从未实现）。order-1 行豁免（k_CGS 数值上 ≡ k_SI）——这就是为什么
  62 uptake 行、prescribed 行、K_CLD(3)/(5) 一直正确。受影响行：K_MT
  div-o3 rows 1/4、15 条 halide state-second-order 行（k_K2 路径，
  ×X）、K_CLD 1/2/4（×X）与 6（order 3，×X²）。**为什么所有测试都
  漏掉**：转录/重算测试两侧都是纯 CGS（`geos_het_k` 是 Fortran 参考，
  本就不该动）；分解不变式比较 表达式×plan vs `geos_het_k`——两侧
  同错则相消。**实证诊断链**（三探针）：probe3 证 symbolic_rate×init
  与 `geos_het_k` 比值 1.000（表达式/参数自洽——问题不在 mint 也不
  在 plan）；解出的轨迹早期 SO₂ 损失频率 3.878e-6 s⁻¹ 恰 = K_CLD(3)
  金属通道（3.77e-6，order-1，无需折叠，活的）+ OH 气相小项，而全
  通道开通应为 ~4.2e-5 s⁻¹——order-2 通道在盒子里 X-dead。**修复**
  （2026-11-01）：折叠以字面量进 `symbolic_rate` 的三处 mint（K_MT
  div-o3、uptake state_second_order 的 k_K2、GeosKCld 按 want 阶
  ×X/×X²）；plan 侧不可能折——共享链参数跨不同阶的行服务（同一
  `het_NUMDEN` 同时喂 order-1 与 order-2 行）；`geos_het_k` 保持纯
  CGS；三个 fixture 分解不变式的 ref 侧乘同一因子（K_MT rows 1/4、
  halide 4 state 行、K_CLD 1/2/4/6）。**影响面**：P2 记录的盒子数值
  （halide 循环幅度、K_MT O₃ 通道）在修复前整体偏低 ~X 倍——§6.2 的
  数字以修复后重测为准（见下条验证记录）
- 验证（折叠修复后重跑 4 天盒子，2026-11-01）：全套 Julia 测试
  2218/2218 绿（分解不变式 worst rel 仍 ~1e-16——折叠精确）；**零扰动
  2.178e-04 / 23 物种**，与 P2 基线逐位一致（参数 0 → 0×X 仍 0，折叠
  对零模式结构性不可见）；早期 SO₂ 损失频率 **1.89e-4 s⁻¹**（τ ~1.5 h，
  全通道开通：H₂O₂ 酸通道 ~2.1e-5 + 金属 3.8e-6 + row-6 OH 水相通道
  （k₆·O₃·OH 乘积）+ K_MT 海盐 O₃ 通道；修复前 3.88e-6 = 仅 order-1
  金属 + OH 气相）；**硫账本精确闭合**：SO₄ 5.56e9 + SO4s 4.29e9
  （K_MT 分支的海盐硫酸盐）+ HMS 1.50e5 + PSO4AQ 7.1e4 = 9.851e9 =
  0.4 ppb 播种量，SO₂ ~2 h 耗尽（H₂O₂ 初始 2.5× 过量，端点 4.7e10
  未耗尽——酸通道不缺氧化剂）；**卤素循环 regime 修正**：气相家族
  每物种 1e-3–5e-2 ppt 快速循环（BrNO₃ 水解与 HOBr+HBr→Br₂ 腿全速，
  BrNO₃ 峰 6e-3 ppt @30 h 后库平衡），积累转移到气溶胶库产物
  BrSALA/BrSALC/SALACL（端点各 0.02–0.08 ppt）；主图 O₃ 端点
  **−38.8 %**（前折叠 −29 %——快通道喂进了汇），OH ~100×、HO2 43×、
  N2O5 ~3e9×、HNO3 ~5e5×（5 个量级耗竭保持）；三图全部重渲染（各带
  `--linear` 伴图，契约文字同步更新）

### 6.4 P4：14.8.0 SO₂ 多相（8 行，2026-11-01）

**上游增量**（14.5.0 → 14.8.0，评估见
`origin_mechanisms/geoschem_14.8.0/NOTES.md`）：5 行
`SO2uptkby{H2O2,O3,TMIO2,NO2,CH2O}(State_Het)` + 2 行
`HMSDecomp`/`HMSOxidation(State_Het)` + 1 行裸名 `CH2O = MDL : K_MDL`
（云中甲醛→二醇缩合，Nguyen et al. 2023 S21/S24/S25）。freeze 账目
1080 → **1089**（966 gas + 123 het）。三支完全复用既有机器：

| 支 | 类型 | 降阶形态 |
|---|---|---|
| SO2uptkby*×5 | `gc-het-uptake`（既有 struct + 新 `kii-limiting` 字段） | γ 引用（`gamma_SO2_*` 场景场，SUL+ORC 面积）+ 新 gate `rh>=50`（`RH_50_PERCENT=50`，RateLawFuncs :64）；TMIO2 order 1（裸电阻器）；其余 4 行 order 2——**educt 留在方程**（`state-second-order`，同 P2 气相-educt 分支），`k_{j}_K2` 每 tick 折算 kIIR1Ltd |
| HMSDecomp / HMSOxidation | `gc-het-so2-mp`（新，FLAT：`function`+`kparam`） | **纯场景参数直通**（Fortran 体就是 `k = H%KaqHMS[2]`，:1174-1193）：RHS = `k_{j}_khms` × ODE 折算（order 3 → ×X²；order 1 免）× mass action；推导在场景侧（SetHetState AEROSOL 通道 :717-731——**无 ×0.7、用 AEROSOL H⁺**，与 K_CLD(5) 云孪生不可互换，1/0.7 比值测试钉死） |
| K_MDL | `gc-het-cloud-mdl`（新，FLAT：`type`） | `Cloud_CH2O_MDL` 闭式（SulfurChemFuncs :3793-3857）：LWC 门控产率 Y、SafeDiv MDL/(CH2O+MDL) 比值、S24 `max(0,·)` 截断、FC/TAUC 折算（FC 双重进入，非线性 ∝）；一个默认 0 的 `k_{j}_kmdl` × mass action |

**★kii-limiting 反转**（本批唯一的新语义，Fortran :1237/:1262/:1287/:1312）：
SO2 行调用 `kIIR1Ltd(C(ind_EDUCT), C(ind_SO2), k)` —— **educt 是限制
（gas 侧）参量、SO2 充裕**，与 halide 行的 `(mw_species, educt)` 次序相反。
`GeosHetUptake` 增第 9 字段 `kii_limiting::Symbol`（默认 `:mw_species`，
6/8 参构造器向后兼容），`_state_kii` 按其选 (cg, ce)。测试在
educt_limiting 态（H2O2=1e9、SO2=8e9）钉**恰好 8×**：正确序 k1/8e9，
halide 序 k1/1e9。

**实施记录（2026-11-01 完成）**：

- 新 shard `julia_runner/src/het/so2mp.jl`（GeosSo2MP + GeosCloudMDL，
  均 `needs_T = false`——T 只进 tick 层；唯一 T 进 RHS 的行是 TMIO2 的
  内联电阻器 √T）；`parse.jl` 三个入口（uptake 增键 `state-second-order`
  /`kii-limiting`/gate `rh>=50` + 两个 FLAT handler，漂移即报错）；
  `layer.jl` c-物种（GeosCloudMDL 读 MDL+CH2O；GeosSo2MP 不读态）；
  `common.jl` 7 个场景场（γ_SO2_*×5 默认 0 → γ 守卫结构性零、层失盒
  保 ZP；KaqHMS/KaqHMS2 默认 0）+ `RH_50`；`het_box.jl` het_type 联合类型
- **顺带修复的潜伏 bug**：`kernels.jl:63` 曾重定义 `_safe_div`（b==0
  简化版）悄悄覆盖 `common.jl` 的 Fortran 指数守卫版（stage-b 拆分前
  即如此，Julia 后定义胜出）——两版仅在无采样态触及的 |ediff| 极端
  处不同，全量测试值等价；删除重定义，保 Fortran SafeDiv
- 记录性偏差：Fortran 在单体 SET_SO2 入口门内算 K_MDL（:1078 门到
  :1579 闭，调用点 :1404）——Julia 保纯闭式（与冻结 Python 契约
  `eval_k_mdl` 一致），SO₂/阈值耦合归场景（LWC=0 → Y=0 → 结构零）
- 测试（`test_geos_het_rates.jl` P4 块，219 检查全绿）：SetHetState 推导
  契约（aerosol = cloud/0.7 @ rtol 1e-12）；K_MDL 11 态重算 + 门边/截断；
  SO2uptkby 5 行 × 7 态 + 8× 反转钉；fixture
  `het_so2mp_fixture.yaml`（8 行逐字取自 1480 freeze）分解不变式
  8 行 × 8 态 **rel err 0.0**、16 参数普查（het 旋钮全默认 0，T 是盒
  T 默认 300 K——GREEN 首跑的两个测试侧笔误：状态 C 覆盖须 merge 过
  `_SO2UPTK_C`（外层 merge 会整个替换），iszero 循环须跳过 T）；1480
  普查 1089 = 966 + 67 uptake + 6 K_MT + 41 halide + 6 K_CLD + 2 so2-mp
  + 1 cloud-mdl（state-second-order 15→19，kii-limiting:educt ×4）
- Python 契约镜像：`tests/test_het_so2_mp_params.py`（35 通过，先冻结）

### 6.5 测试与回归（每批）

- Python：新表逐行 ref 重算（Fortran 体 → 期望 het-params → 求值器
  对拍）；registry 计数测试更新
- Julia：镜像 ref（对拍 Fortran 函数值，覆盖 6 γ 变体 + branch 特例 +
  kIIR1Ltd 寿命保护）；分解不变式（表达式 vs `geos_het_k`）；零扰动
  回归（`cmp_zero_perturbation.py` 扩键）
- 4-day 盒子重跑：K_MT 后看 SO₄/SALAAL 账目；halide 后看 Br/Cl 循环
  （BrCl/Cl₂/IBr 激活）；K_CLD 后看 HMS/SO₄；图 + `--linear` 伴图

---

## 7. 待决问题

1. ~~K_CLD pH 场景化~~ → **已决（2026-10-31 用户批准）：场景化**（§6.3
   推荐方案），P3 实施
2. ~~SALAAL/SALCAL 库初值~~ → **已决（2026-10-31 用户拍板）：环境化**，
   非 X_INIT——strip 双侧（rows 1/4 产物侧 strip 是唯一新机器）+ 复用
   `educt_conc` 字段；代数恰好精确（mass action 相消）、零扰动自动保持、
   老化用时间函数场景，详见 §3.2
3. 平流层分支延后（gate 关、行保留）——默认如此，可异议
4. Python `custom_rates` stub 不补（runtime 权威在 Julia）——沿既定决策
