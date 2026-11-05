> 注：本文档写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）

# KPP 盒子 Phase-2:het 速率的"状态推导链"完整参考

日期:2026-11-03 · 分支:`kpp-box-phase2`(54f249c..9c4b7c0) · 
适用:GEOS-Chem 14.8.0 fullchem,KPP 参考盒(真 Fortran 链)vs ChemMechSim/Julia 盒(het 对照)

本文回答一个问题:**"真 Fortran 链推导"到底是什么意思?** 答案:云化学速率
`K_CLD(1..6)`、云 pH、金属浓度、LWC 这些量在真链里**不是独立输入,而是从盒子
自身的物种浓度 + 气象状态一层层推导出来的,且首尾相接成反馈环**。Julia 侧把同
一张推导图在中间剪断、把剪断点的量钉成场景常数。两边下游公式完全相同,分岔全
部来自剪断点。本文按依赖层级给出每一条公式,全部为代码原文并标注文件:行号。

主要源文件(下文简称 SCF):
`origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_SulfurChemFuncs.F90`
Julia 对照:`julia_runner/src/het/kcld.jl`、`julia_runner/drivers/het_box.jl`

---

## 1. 背景:两种语义

| | Julia / ChemMechSim 盒 | KPP 参考盒(Phase-2 后) |
|---|---|---|
| het 速率来源 | `HetScenario` 场景常数 → `_kcl_chain` 闭式(kcld.jl:71) | 真 Fortran 入口 `SET_SO2` → `AQCHEM_SO2` → `GET_HPLUS`,每 tick 从状态现算 |
| LWC / H⁺ / 金属 | **钉死常数**(het_box.jl:112,140-142) | **推导量**(本文 §3.2-3.4) |
| K_MT / K_CLD / K_MDL / KaqHMS | 时间线列(处方场景算出) | 链自己算 |
| KHETI_SLA | 时间线喂给 | **同为时间线喂给**(ucx_mod 在闭包外,SetStateHet 只拷贝 —— 已披露例外) |

两个盒子的下游公式(§3.6 的六个 Kaq、§3.7 的装配)**逐系数相同** —— 这由
t=0 奇偶校验钉死:`K_CLD(6)` 与 `KHETI_SLA_1` 回程均为 rel = 0.0(16 位精确)。

---

## 2. 依赖图总览

```
独立状态(每 tick 读 Species%Conc):            独立气象(State_Met):
  [SALACL] [SALCCL] [HCl] [SO2] [SO4] [SO4s]     QL[g/kg]  AIRDEN[kg/m³]
  [NH3] [NH4] [HNO3] [NIT] [NITs]                FC(云量)  T  P PMID_DRY
  [HCOOH] [ACTA] [DSTbin1-7] [pFe]               SUNCOS(日夜)
  [H2O2] [O3] [CH2O] [HMS] [MDL]
        │                                              │
        ├──────────────┬───────────────┐               │
        ▼              ▼               ▼               ▼
   ① LWC §3.2   ② 离子平衡输入 §3.3   ③ 金属 §3.4   (QL·AIRDEN→LWC)
        │      SO4nss HMSc TNH3 TNO3   FeIII MnII
        │      CL TNA TDCA TFA TAA         │
        └──────────►┬─────────────────────┘
                    ▼
        ④ GET_HPLUS §3.5:Newton 解电中性方程 → h = [H⁺](pHCloud)
                    │
                    ▼
        ⑤ AQCHEM_SO2 §3.6:六个 Kaq(h, LWC, 金属, T, P, 各物种)
                    │
                    ▼
        ⑥ K_CLD(1..6) = Kaq·FC(·CNVFAC) §3.7 ──► 进 KPP ODE
                    │
                    └──► 演化 [HMS] [SO2] [HCl] … ──► 回到 ①②(闭环!)
```

**闭环**是关键:K(4) 产出的 HMS 回流到 ② 的 HMSc、进入 ④ 影响 pH,pH 又控制
K(4)/K(5) 的产率(`KaqHMS ∝ 1/h`);HCl 释放后进 CL,也改 pH。所以速率不是
"参数",是状态的函数 —— 两条轨迹一旦在剪断点不同,之后是指数放大(§6)。

---

## 3. 逐层公式(代码原文)

### 3.0 记号与单位约定

- 盒子物种浓度 `Spc(id)%Conc` 为 **molec/cm³**(T3 裁决:恒等映射
  `Species%Conc = C(k)`,classic 化学块单位)。
- **CNVFAC**(SCF:1024):`CNVFAC = 1e3 · AIRMW / (AIRDEN · AVO)` —— molec/cm³ → v/v。
- 气象三件套(SCF:1040-1042):`PATM = PMID_DRY/100`(atm,干空气)、`TK = T`、
  `FC = CLDF`(云量)。
- `R = 0.08205`(AQCHEM_SO2 自带局部常数,L·atm/(mol·K))、`AVO` = Avogadro。
- 气/液分配的通用形状:`x_g = 1/(1 + FH·R·T·LWC)`(气相留存分数),
  `FH = H·(1 + K_a/h + …)`(有效 Henry,酸解离增强)。

### 3.1 SET_SO2 入口门(SCF:1081-1085,默认 wetdep 分支)

```
FC > 1e-4  ∧  SO2·CNVFAC > MINDAT  ∧  T > 258 K  ∧  LWC > 1e-20
```

门外:全部 K_CLD/K_MDL 置零、`isCloud = 0`、HSO3_aq/SO3_aq 置 1e-32
(SCF:1006-1034)—— 即"结构零",Julia 侧同一道门(kcld.jl:75)。

### 3.2 ① LWC:云内液态水(SCF:1053-1072)

$$\mathrm{LWC} = \frac{\max\!\big(0,\; Q_L \cdot \rho_{\mathrm{air}}\big)\times 10^{-3}}{F_C}\quad [\mathrm{m^3\ H_2O}/\mathrm{m^3\ air}]$$

单位链:`QL[kg H₂O/kg air] × AIRDEN[kg/m³] = kg/m³` → `×1e-3` 化为
L/m³(数值 = 1e-3 m³/m³)→ **再除以云量 FC 取"云内"值**(SCF:1066-1072 注释:
盒子平均量除以云量,硫酸盐化学按云内条件算,SO₂/SO₄ 之后乘回 FC)。
`LUO_WETDEP` 分支会额外加对流卷出的 QQ3D·DTCHEM,我们的闭包不定义它。

### 3.3 ② 离子平衡的输入(SCF:1169-1250)—— 全部是物种浓度的函数

| 量 | 公式(代码原文) | 说明 |
|---|---|---|
| SO4nss | `1e3·(0.7·[SO4] + [SO4s]) / (LWC·AVO)` [mol/L] | 非海盐硫酸盐;0.7 = 云清除比 |
| HMSc | `1e3·0.7·[HMS] / (LWC·AVO)` [mol/L] | 按不可挥发处理(同 SO4) |
| TNH3 | `(0.7·[NH4] + [NH3])·CNVFAC` [v/v] | 总铵 |
| **CL** | `(0.7·[SALACL] + [SALCCL] + [HCl])·CNVFAC` [v/v] | **总氯(海盐 Cl⁻ + 气态 HCl)** |
| TNA | `1e3·(0.7·[SALA]+[SALC])·(31.6·0.359/23)/(LWC·AVO)` [mol/L] | 海盐 Na⁺ 当量(上游折算系数) |
| DUST | `Σ[DSTbin1..7] · 1e15 · MW_DST / AVO` [ng/m³] | 七个尘仓求和 |
| TDCA | `DUST · 2.22e-15 / LWC` [mol/L] | 尘源二价阳离子;`2.22e-3 = 0.071/40.08 + 0.011/24.31`(3% 可溶 Ca + 0.6% 可溶 Mg,Engelbrecht et al. 2016),1e-12 折 m³→L 与 ng→g |
| TNO3 | `([HNO3] + 0.7·[NIT] + [NITs])·CNVFAC` | 总硝酸盐 |
| TFA / TAA | `[HCOOH]·CNVFAC` / `[ACTA]·CNVFAC` | 甲酸/乙酸(气态,不清除) |

### 3.4 ③ 过渡金属(SCF:1281-1344)—— 全部从 DUST 推,系数各有文献

```
Fe_nat = 0.035 · DUST                    ! Taylor & McLennan [1985]: Fe 占尘 3.5%
Mn_nat = Fe_nat / 50                     ! Desbouefs et al.[2005]: Mn = Fe/50
Fe_ant = [pFe]·CNVFAC·1e12·AD/MW_pFe/AIRVOL   ! 人为 pFe
Mn_ant = Fe_ant / 10                     ! 人为 Mn = 人为 Fe/10

MnII = 0.5 · (Mn_nat+Mn_ant)·1e-9 / (54.94 · LWC · 1e3)     ! 50% 溶解(Spokes 1994)
Fe_d = 0.1·Fe_d_ant + 0.01·Fe_d_nat     ! 人为 10% / 自然 1% 溶解
FeIII = Fe_d × ( SUNCOS>0 ? 0.1 : 0.9 )  ! 白天光化学还原 → 只有 10% 是 Fe(III)!
```

注意 `FeIII` 的日夜开关:白天 SUNCOS>0 时 Fe(III) 仅占溶解铁的 10%,夜间 90%
—— **即使种对了尘,FeIII 仍以日夜为周期摆动近一个量级**(§7 的固有差)。

### 3.5 ④ H⁺:GET_HPLUS 的 Newton 电中性解(SCF:1658-1876)

对 `h = [H⁺]` 解电中性方程(SCF:1813-1837,两个 CaCO₃ 分支):

$$f(h) = D - h + \frac{K_w}{h} + f_{\mathrm{HCO_3}} + 2f_{\mathrm{CO_3}} + f_{\mathrm{HSO_3}} + 2f_{\mathrm{SO_3}} + f_{\mathrm{HNO_3}} - f_{\mathrm{NH_4}} + f_{\mathrm{HCl}} + f_{\mathrm{FA}} + f_{\mathrm{AA}} - 2f_{\mathrm{Ca}} = 0$$

$$D = 2\,SO4nss - (TNA + 2\,TDCA)\quad(\text{CaCO₃ 未沉淀支;沉淀支把 } TDCA \text{ 换进 } 2f_{Ca})$$

- 电荷系数:二价阴/阳离子(SO₃²⁻、CO₃²⁻、Ca²⁺)带 2;`−h + Kw/h` 是 H⁺/OH⁻ 自身。
- 每个 `f_j` 是酸解离+Henry 的 h 函数(全部同构,kCO21/kCO22/kSO21/kSO22/kHNO3/
  kNH3/kHCl/kFA/kAA + 导数 dk*,SCF:1890-3114)。示例 `kSO21`(SCF:2211-2220):
  
  $$H_{SO2}(T) = 1.23\,e^{3140(1/T - 1/298)},\quad K_{s1}(T) = 1.3\times10^{-2}e^{1960(1/T-1/298)},\quad K_{s2}(T)=6.6\times10^{-8}e^{1500(1/T-1/298)}$$
  $$f_{\mathrm{HSO_3}} = H_{SO2}(T)\,K_{s1}(T)\,\frac{p_{SO2}}{h},\qquad p_{SO2} = [\mathrm{SO2}]\cdot P\cdot x_{SO2},\qquad x_{SO2} = \frac{1}{1+H^{eff}_{SO2}\cdot 0.08205\,T\cdot \mathrm{LWC}}$$

  其中 `Hso2eff = Hso2_T·(1 + Ks1_T/h + Ks1_T·Ks2_T/h²)`。
- 迭代格式(SCF:1756-1874):初值 `HPLUS_45 = 3.1623e-5`(pH 4.5,SCF:931),
  `h_new = h − f/f'`,收敛判据 `|ΔpH| ≤ 0.01`,上下界 pH∈[1,14],50 次不收敛
  则取末两次平均。
- 结果存回 `HPlusCloud / pHCloud / QLxpHCloud`(SCF:1256-1261)。

### 3.6 ⑤ AQCHEM_SO2:六个速率的全式(SCF:3314-3570)

常数表(全部 van't Hoff 形式 `A·exp(B·(298.15/T − 1))`,SCF 原文):

| 常数 | 值 | 出处(SCF 注释) |
|---|---|---|
| KH2O2 | `6.31e14·exp(−4760/T)` | Jacob [1986] |
| Ks1 / Ks2 | `1.30e-2·e^{6.75t̄}` / `6.31e-8·e^{5.05t̄}` | Jacob [1986] |
| HCSO2 | `1.22·e^{10.55t̄}` | — |
| Kh1 / HCH2O2 | `2.20e-12·e^{−12.52t̄}` / `7.45e4·e^{22.21t̄}` | Jacobson [1999] |
| KO0 / KO1 / KO2 | `2.40e4` / `3.49e12·e^{−4830/T}` / `7.32e14·e^{−4030/T}` | — |
| HCO3 | `1.13e-2·e^{8.51t̄}` | — |
| KHCHO1 / KHCHO2 | `7.9e2·e^{−16.44t̄}` / `2.5e7·e^{−6.04t̄}` [L/mol/s] | — |
| Khc1 / HCHCHO | `2.53e3·e^{13.48t̄}` / `2.5·e^{21.6t̄}` | Seinfeld & Pandis [2016] |
| KHMS | `3.6e3·e^{−15.09t̄}` | — |
| Kw1 | `1e-14·e^{−22.51t̄}` | — |
| KHMS2 | `2.65e8·e^{−5.03t̄}` [L/mol/s] | — |
| dOH | `1.0e-19` [M·cm³/molec] | SCF:3302 |

(t̄ ≡ 298.15/T − 1)

**S(IV) 形态分数**(SCF:3348-3350;Julia kcld.jl:82-84 同式):

$$X_{SO_2^{aq}}=\frac{1}{1+K_{s1}/h+K_{s1}K_{s2}/h^2},\qquad X_{HSO_3}=\frac{1}{1+h/K_{s1}+K_{s2}/h},\qquad X_{SO_3}=\frac{1}{1+h/K_{s2}+h^2/(K_{s1}K_{s2})}$$

**有效 Henry 与气相分数**(SCF:3352-3361, 3374-3380):

$$FH_{SO2} = H_{CSO2}\Big(1+\frac{K_{s1}}{h}+\frac{K_{s1}K_{s2}}{h^2}\Big),\qquad X_{SO2}^{g}=\frac{1}{1+FH_{SO2}\cdot RT\cdot \mathrm{LWC}},\qquad SIV = FH_{SO2}\,X_{SO2}^{g}\,[\mathrm{SO2}]\,P$$

$$FH_{H2O2} = H_{CH2O2}\Big(1+\frac{K_{h1}}{h}\Big),\qquad X_{H2O2}^{g}=\frac{1}{1+FH_{H2O2}\cdot RT\cdot \mathrm{LWC}}$$

**六个速率**(SCF:3395, 3436-3437, 3444-3447 区, 3561-3562, 3566, 3570):

$$K_{aq}^{H2O2} = K_{H2O2}\cdot K_{s1}\cdot FH_{H2O2}\cdot H_{CSO2}\cdot X_{H2O2}^{g}\cdot X_{SO2}^{g}\cdot P\cdot \mathrm{LWC}\cdot RT$$

$$K_{aq}^{O3} = (K_{O0}\,X_{SO_2^{aq}} + K_{O1}\,X_{HSO_3} + K_{O2}\,X_{SO_3})\cdot FH_{SO2}\cdot X_{SO2}^{g}\cdot P\cdot H_{CO3}\cdot X_{O3}^{g}\cdot \mathrm{LWC}\cdot RT$$

$$K_{aq}^{O2} = FH_{SO2}\cdot X_{SO2}^{g}\cdot\big(750\,[MnII] + 2600\,[FeIII] + 10^{10}\,[MnII][FeIII]\big)\cdot P\cdot \mathrm{LWC}\cdot RT$$

$$K_{aq}^{HCHO} = (K_{HCHO1}\,X_{HSO_3} + K_{HCHO2}\,X_{SO_3})\cdot FH_{SO2}\cdot X_{SO2}^{g}\cdot P\cdot H_{CHCHO}\cdot X_{HCHO}^{g}\cdot \mathrm{LWC}\cdot RT$$

$$K_{aq}^{HMS} = K_{HMS}\cdot\frac{K_{w1}}{h}\cdot 0.7,\qquad K_{aq}^{HMS2} = K_{HMS2}\cdot d_{OH}\cdot 0.7$$

(K(3) 的金属项即 Martin & Good 型:`750·Mn + 2600·Fe + 1e10·Mn·Fe` 协同项;
两处 0.7 = 云清除比。)

**H₂O₂ 通道的 pH 抵消(值得知道)**:水相反应率 ∝ [H⁺][HSO₃⁻][H₂O₂(aq)],
而 `[HSO₃⁻] = Ks1[SO2·H₂O]/h` —— h 恰好消掉。代码里 `KaqH2O2` 不含 h 正是
这个解析抵消(H₂O₂ 氧化在云 pH 范围内近似 pH 无关),所以 K(1) 的差几乎纯
来自 LWC(12.7×)与 Henry 因子。

### 3.7 ⑥ K_CLD 装配(SCF:1372-1394)与每行的化学含义

| 行 | 装配 | 反应 | order |
|---|---|---|---|
| K_CLD(1) | `KaqH2O2·FC·CNVFAC` | SO2 + H2O2(云)→ SO4 | 2 |
| K_CLD(2) | `KaqO3·FC·CNVFAC` | SO2 + O3(云)→ SO4 | 2 |
| K_CLD(3) | `KaqO2·FC` | 金属催化 SO2 + O2(云)→ SO4 | 1(伪) |
| K_CLD(4) | `KaqHCHO·FC·CNVFAC` | SO2 + HCHO(云)→ HMS | 2 |
| K_CLD(5) | `KaqHMS·FC` | HMS + OH⁻ → SO2(碱性水解) | 1 |
| K_CLD(6) | `KaqHMS2·FC / [SO2]` | HMS + OH(云)→ 2SO4 + CH2O;**除以 [SO2] 是 SDE 2023-10-21 的化学计量补偿**(把 SO2 写回反应物、速率除回) | 2(补偿后) |

K_MDL(SCF:1404+)= `Cloud_CH2O_MDL(...)` 闭式;KaqHMS 场景值由
SetHetState 的 AEROSOL 通道闭式推导(上游 :717-731,NO×0.7、AEROSOL H⁺)。
这两处的 Julia 已知偏离(纯闭式 vs SET_SO2 门内耦合、场景钉值 vs 链推导)是
Phase-2 delta 表的前两项,**发现,不是 bug**。

---

## 4. Julia 侧对照(哪里剪断)

`julia_runner/src/het/kcld.jl:71-96` 的 `_kcl_chain` 与 §3.6 **同式**
(同一组常数、同一形态分数),差别只在输入来源:

```julia
h   = sc.phCloud          # 处方 1.0e-4 mol/L   (het_box.jl:112)   ← 剪断点④
T, P, LWC, FC = sc.T, sc.P_atm, sc.LWC, sc.CldFr
# sc.LWC = 3.0e-7         # 处方 "in-cloud"     (het_box.jl:140)   ← 剪断点①
# sc.MnII = 1e-6, sc.FeIII = 5e-6  # 处方 mol/L (het_box.jl:142)   ← 剪断点③
```

即:Julia 把 ①③④ 换成常数,⑤⑥ 原样;真 Fortran 链每 tick 从状态现算 ①→⑥。

---

## 5. 本盒子 t=0 的数值实例(全部实测,`kpp_reference_box/output/host_t0_rates.csv`)

### 三个剪断点的值

| 推导量 | 真链从状态推出 | Julia 处方 | 比 |
|---|---|---|---|
| h = [H⁺] | GET_HPLUS 电中性解:**1e-3**(pH 3.0406)。主导项:CL ≈ (0.7·4e8[SALACL] + 4e8[SALCCL])·CNVFAC(pin-6 钉值的阴离子电荷压倒阳离子;HCl 是释放示踪物、IC=0,t=0 不贡献,随化学演化进入) | 1e-4 | 10× |
| MnII / FeIII | DUST = 0(盒子无尘 IC)→ **恰好 0** | 1e-6 / 5e-6 | ∞ |
| LWC | QL=1e-6 → **2.3698e-8** | 3.0e-7 | 12.66× |

### 六行 K_CLD(行=KPP/Julia 相对差)

| 行 | fortran | julia | rel | 差异归因 |
|---|---|---|---|---|
| 1 | 9.9067e-17 | 8.4229e-16 | 0.882 | ≈纯 LWC(pH 已解析抵消,§3.6) |
| 2 | 9.1134e-23 | 2.5367e-20 | 0.996 | LWC ×(h→XSO3/HCO3 强非线性) |
| 3 | **0.0** | 3.7673e-06 | 1.000 | 金属=0 → 整行归零 |
| 4 | 1.3080e-22 | 9.5054e-20 | 0.999 | LWC × h(XHSO3/XSO3) |
| 5 | 1.3575e-09 | 1.2364e-08 | 0.890 | ∝1/h → 10× + 微扰 |
| **6** | **9.3915e-23** | **9.3915e-23** | **0.0** | **输入无关 → wiring 钉** |

**为什么 K_CLD(6) 逐位一致**:`K(6) = KHMS2(T)·dOH·0.7·FC/[SO2]` 只含 T、
FC、[SO2] —— 不含 h、LWC、金属。它是唯一穿透全部上游(钉6次序、glue 填充、
单位恒等、CNVFAC、SO2 种子)又不吃三输入差的行,所以被选为 t=0 硬门
(rel ≤ 1e-12,实测 0.0);另一硬门 KHETI_SLA_1 回程同为精确。
K_MT 侧:(9.52e-23, **0**, 3.71e-10, 3.81e-23, **0**, 1.48e-10)—— 两个零
是 HCl 气相 IC=0 的行(`kIIR1Ltd(0, educt, k)→0`,合法)。
K_MDL 比值 0.5606;KaqHMS = 3.53e-11(Julia 时间线 t=0 场景值为 0,无可比)。

---

## 6. 闭环动力学:为什么轨迹分岔(数字全部 4 天实测)

- **Day-1 内两盒几乎重合**:O3 6 h 比 1.0084、24 h 比 0.9947 —— 气相核心 +
  接线/单位正确(t=0 双硬门 rel=0.0 的轨迹级体现)。
- **Day-2 起分岔,放大器是自催化溴循环**:释放的 HCl/HBr 库(修复①)在真链
  自己算出的含硫/含卤速率下走另一条支路:
  - BrO 峰 **2.3848e9 @ 53.3 h** vs Julia 0.86e9;
  - O3 被溴催化损耗到 **min 5.8554e8 @ 55.5 h**,末态比 **0.210**;
  - 末态比:HMS **2.35e-4**、Br2 **0.101**、HCl **2.64e3**、HBr 0.303、
    SO4 1.769、PSO4AQ 3.29e-2、**PSO4MP 9.79e9 vs Julia 0**(真链推导出活
    KaqHMS → 活的 HMS 通道,Julia 场景下该通道钉死为零产出)。
- 结构性结论(与 [[het-pair-divergence-root-cause]] 记忆一致):非线性自催
  化循环里,任何剪断点输入差都会指数放大 —— **字节级轨迹一致不可达;速率级
  一致是正确验收目标,且已达标**(t=0 双硬门 + K_MT 6 行转录复算 42+42)。

---

## 7. 若要曲线收敛:seeded run 路线(反推三输入)

让盒子状态推导出与 Julia 处方相同的 ①③④:

1. **LWC → 3e-7**:需要 `QL·AIRDEN·1e-3/FC = 3e-7`。FC=0.05 时
   `QL·AIRDEN = 1.5e-5 g/m³`,即 timeline 的 aLiq 列从当前 1e-6 提到
   ≈**1.27e-5 kg/kg**(12.7×)。
2. **金属 → 1e-6 / 5e-6 mol/L**:由 §3.4 反解,`MnII = 0.5·Mn_tot·1e-9/(54.94·LWC·1e3)`
   → `Mn_tot ≈ 33 ng/m³` → `DUST = Mn_tot/7e-4 ≈ 4.7e4 ng/m³`(≈47 µg/m³,
   重沙尘事件量级)种进 DSTbin1-7 的 IC。FeIII 用 pFe/DUST 同法反解(MW 查
   species db)。**注意固有差**:FeIII 的日夜开关(白天 0.1×/夜间 0.9×)意味着
   它无法成为常数 —— Julia 处方 5e-6 只能匹配其中一个相;这是 seeded run 也
   消不掉的振荡源,须进 delta 表。
3. **h → 1e-4(pH 4)**:h 是 Newton 解出来的,不能直接钉。手段是改 ② 的离子
   平衡:提高阳离子盈余(加 TNA/NH3 的 IC)或降低 CL(减 HCl/海盐 IC),使
   电中性解落在 1e-4。主导项近似:`h ~ (CL·可解离分数 − TNA − 2SO4nss)/…`,
   需迭代试 IC 使 GET_HPLUS 输出 pH 4。
4. **消不掉的残留**(与 seeded run 无关,进 delta 表):K_MDL 门耦合差、
   KaqHMS 链推导 vs 场景钉值、KHETI_SLA timeline 喂给、FeIII 日夜振荡。
   ③ 求解器地板(~1e-4 相对)按用户裁决不在范围内。

---

## 8. 引用索引

| 主题 | 文件:行 |
|---|---|
| CNVFAC / 气象 / LWC / 入口门 | SCF:1024, 1040-1042, 1053-1072, 1081-1085 |
| 离子平衡输入 | SCF:1169-1254 |
| 金属推导 | SCF:1281-1344 |
| GET_HPLUS(Newton 电中性) | SCF:1658-1876(初值 :931,收敛 :1723,1756-1874) |
| kSO21 等平衡函数族 | SCF:1890-3114(kSO21 :2175-2222,kHCl :2582-2626;as-built 范围,见 §9.1) |
| AQCHEM_SO2 常数与六速率 | SCF:3302-3570(Ks/X/FH :3340-3380,KaqH2O2 :3395,KO :3418-3437,KaqO2 金属 :3444-3447,HCHO/HMS :3507-3570) |
| K_CLD 装配 | SCF:1372-1394 |
| Julia 剪断点 | kcld.jl:71-96;het_box.jl:94, 112, 130-142 |
| t=0 实测存档 | `kpp_reference_box/output/host_t0_rates.csv` + `tests/test_host_t0_parity.py` |
| Phase-2 delta 表(六项偏离) | `kpp_reference_box/README.md`(:123-152) |

---

## 9. Gap-3 as-built:Julia 侧的状态推导链(`statechain`,2026-11-03)

§1-§8 描述的"剪断"在 Gap-3 被接回一半:分支 `gap3-statechain`
(cb082a5..5c7f291),新 shard `julia_runner/src/het/statechain.jl` 把
SCF 的推导段 ①-④ 逐行转录成纯函数,经驱动 `state` 模式每 60 s tick
从盒子状态现算 —— §4 表中 ①③④ 三行的 Julia 侧从此有了"真链"版本
(② 随 ④ 一并新转录;⑤⑥ 一直在 kcld.jl,不动)。

### 9.1 落地物

| 函数 | 转录范围 | 说明 |
|---|---|---|
| `statechain_met(sc)` | SCF:1024/1040-1072 | LWC = max(0, QL·AIRDEN)·1e-3 / FC(§3.2);AIRDEN 由 NUMDEN 经 AVO = 6.022140857e23、AIRMW_GEOS = 28.9644 推出(glue 同构,kpp_box_host_glue.F90:303-310,使 CNVFAC 塌缩为 C/NUMDEN);P_atm 同一 AIRDEN 上的理想气体 |
| `statechain_ions(sc, c, LWC)` | SCF:1169-1254 | §3.3 表十项逐条;浓度读 `_conc = merge(sc.chain_conc, c)` —— **状态胜,缺键 → 0**(仅链专用物种 DSTbin1-7/NH3/NH4/SALA/SALC/pFe 走 chain_conc);SALACL/SALCCL 改读 `sc.educt_conc`(option-B 处方库,对应真链读 Spc 状态的已披露差异);HCl 保持状态读;DUST = ΣDSTbin1-7 |
| `statechain_metals(sc, DUST)` | SCF:1281-1344 | §3.4 表逐项:Fe 3.5 %、Mn = Fe/50、溶解率、FeIII 日夜 10 %/90 % 开关 |
| `get_hplus(P, T, LWC, ions; SO2, iHPLUS)` | SCF:1658-1876 | §3.5 的 Newton 电中性解,k/dk 族 SCF:1890-3114(`END FUNCTION dkAA` :3114)+ CaCO3_PRECIP :3129-3179 —— 18 个 k/dk 函数,全部逐行(比计划草图的 :1890-2630 宽;as-built 裁决) |
| `statechain(sc, c)::HetScenario` | — | 组装帽(唯一导出):入口门 + ②③④,覆写 LWC/phCloud/MnII/FeIII;KaqHMS/KaqHMS2 **两支都推**(AEROSOL 通道在门外) |

接缝(Task 1):刷新层 scenario 元数 1 参 → 2 参
(`layer.jl` 的 `scenario_applier` 归一化常数 / `t->sc` / `(t,c)->sc`
三种),`HetScenario` 新增 `QL`(kg H₂O/kg air,默认 1e-6)与
`chain_conc`(molec/cm³,缺键 0)。驱动 `het_box.jl` 的 `state` 模式:
base = 处方场景 + so2mp 的 gamma_SO2_* 字面量 + QL = 1e-6,
`scenario = (t, c) -> statechain(base_at(t), c)`(SUNCOS/RELHUM 保持
各模式原有插值行为),输出 `box_states_diurnal_state.csv`。

### 9.2 t=0 奇偶校验(皇冠门,`test_statechain.jl` 的 L2 oracle)

六行 K_CLD 用**状态推导**的输入(非处方)经 `geos_het_k` 重算,对真
Fortran 存档 `kpp_reference_box/output/host_t0_rates.csv`:行 1-5
rel ≤ 2.4e-8(门 1e-5,余量 ~400×,残差全来自 Newton 根的跨 libm
ulp);行 6 rel = 0.0 逐位一致(h 自由,同 §5);KaqHMS = 3.5325e-11 /
KaqHMS2 = 1.0733e-25 对存档 kaqhms/kaqhms2 列 rel = 0.0。§4 的三个
剪断点 ①③④ 至此在 t=0 完全闭合 —— §5 表的"Julia 处方"列从此只是
`het` 模式的语义,`state` 模式给出的是推导列。

### 9.3 两组常数,永不合流(规则保持)

GET_HPLUS 自带一套平衡常数(SO₂:Ks1 = 1.3e-2/ΔHr 1960、
Ks2 = 6.6e-8/1500、Hso2 = 1.23/3.14e3,SCF:2194-2199;
exp(D·(1/T − 1/298))、Tref 298 形式),与 kcld.jl `_kcl_chain` 的
AQCHEM_SO2 套(Ks2 = 6.31e-8、HCSO2 = 1.22、298.15 形式)在 Fortran
里本就是两套,Julia 侧镜像这一分裂(statechain.jl 的 ★ 常数块注明
禁止共享/别名/去重)—— 统一会移动 pH 根、经 K_CLD(5) ∝ 1/h 破坏
9.2 的门。该规则 as-built 全程保持。

### 9.4 ★ KaqHMS 灵敏度发现(两边都对,各自坐标系)

so2mp 模式的字面量 KaqHMS = 3.6e-7 / KaqHMS2 = 1.08e-21 假设
AteAeropH = pH 4(Hplus_a = 1e-4);而 KPP 盒闭包**从不填
AteAeropH**(fullchem_HetStateFuncs.F90 的 pH_a 入口无人写)→
pH_a = 0 → h_a = 1 mol/L、hydroxide = 1e-14,statechain 按真链语义
推出 3.5325e-11 / 1.0733e-25 —— 相差 **10191× / 10062×**。两个值在
各自框架内都正确(存档-真 vs 假设-pH4,已裁决不调谐):`state` 模式
每 tick 用推导值,`so2mp` 保持冻结,真气溶胶 pH 是 Gap 4。

### 9.5 门的澄清(已披露差异,非 bug)

statechain 的 SET_SO2 入口门是 SCF:1078-1085 **逐字** —— 四个合取项
(CldFr > 1e-4 ∧ T > 258 ∧ LWC(①推导) > 1e-20 ∧ SO2·(1/NUMDEN) >
MINDAT_VV = 1e-20),**无 h > 0 项**(Fortran 在 pH 尚不存在时就用
SO₂ v/v 地板 gating);kcld.jl `_kcl_chain` 自己的本地门(kcld.jl:75)
额外要求 h > 0 —— 它消费的是已覆写的 phCloud,须防 0/负根进 §3.6 的
形态分数。两处各自忠实于自己的 Fortran 家(§3.1 的门 = 真链门;
kcld.jl 的门 = 消费侧防护)。

门关支路(2026-11-03 复审修正):phCloud/MnII/FeIII 保持基值(上一
tick 语义),但 **LWC 带 ① 推导值** —— 干场景 QL≈0 时 ≤1e-20,顺手
关上 `_kcl_chain` 的消费门 → 六行 K_CLD 结构性置零,忠实于 Fortran
入口处的无条件置零(SCF:1006-1034,`K_CLD = 0.0_fp` :1032;修正前
LWC 留基值 ~3e-7,干场景下消费门会保持打开、六行按处方值跑)。

### 9.6 4 天对比(state vs het vs KPP;发现,不是门)

state 4 天盒
`julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_state.csv`;
图 `python tools/plot_kpp_vs_chemmechsim.py --gap3`(+ `--linear`)→
`julia_runner/output/figs/{png,artifacts}/figure_kpp_vs_chemmechsim_het_gap3*`;
全指标 delta 表
`julia_runner/output/figs/artifacts/figure_kpp_vs_chemmechsim_het_gap3_delta.csv`
(每指标对两条 Julia 轨各给一列比,phase2-vs-state 的收窄直接相邻可读):

| 指标 | KPP/het(Phase-2) | KPP/state(Gap-3) | 读法 |
|---|---|---|---|
| O3 比 @6 h | 1.008 | 1.010 | day-1 回归:两轨都 ~1 |
| O3 比 @24 h | 0.995 | 0.995 | 同上 |
| O3 比 @48 h | 1.440652e-01 | 1.441290e-01 | **day-2+ 分岔未缩** |
| O3 比 @96 h | 0.2103 | 0.2104 | 同上;两条 Julia O3 序列互差仅 ~0.04% |
| BrO 峰 | 0.856e9 @77.3 h | 0.856e9 @77.3 h | 未动(KPP 2.38e9 @53.3 h) |
| 末态 PSO4MP | inf(het 侧恒 0) | 3.11 | **结构性闭合**:state 推活 KaqHMS → 3.15e9 |
| 末态 SO4 | 1.77 | 1.50 | 向 KPP 靠 |
| 末态 HMS | 2.35e-4 | 1.34e-6 | **远离**:state 比 het 多产 175× HMS(2.06e7 vs 1.17e5),两边都远高于 KPP 的 27.6 |

读法:状态推导的 K_CLD 输入修的是**硫结构**缺口(PSO4MP 从结构性
死通道变活、SO4 改善),而**卤素分岔原样未动** —— 与
[[het-pair-divergence-root-cause]] 记忆的根因一致(处方-educt 语义 +
自催化放大;速率级一致才是可达目标,且 t=0 已达标 §9.2)。HMS 远离
是发现不是失败:KPP 自己的盒子把 HMS 留在近零,Julia 两侧都高。

### 9.7 已知限制与对 spec 的偏离

- `--export-scenario` + `state` 不支持:驱动启动校验直接报 usage 错
  (2026-11-03 复审修正;此前是表头断言之后的 MethodError 响亮崩溃
  加未关闭的 timeline 句柄)。
- zero/gas 模式不变:ZP 回归保持,golden 套件 `test_geos_het_rates.jl`
  2437/2437 过;`het`/`so2mp` 模式字节不动(Phase-2/P4 对比冻结)。
- 对 spec 的偏离:**无**(除已记录裁决:h_a 取 (a) 复刻
  AteAeropH-未初始化伪影;SCF 转录范围比计划草图宽 —— k/dk 族到
  :3114、加 CaCO3_PRECIP :3129-3179,见 9.1)。

### 9.8 引用索引(Gap-3 增量)

| 主题 | 文件 |
|---|---|
| 推导链 Julia 实现 | `julia_runner/src/het/statechain.jl` |
| 接缝(2 参 scenario / QL / chain_conc) | `julia_runner/src/het/layer.jl`、`julia_runner/src/het/common.jl` |
| 驱动 state 模式 | `julia_runner/drivers/het_box.jl` |
| 测试(seam/met+ions/metals/k-dk/Newton/L2 oracle/c-dict 钉) | `julia_runner/test/test_statechain.jl`(89 checks;含 2026-11-03 复审的 gate-off LWC/结构性零钉) |
| 4 天 state 盒 | `julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_state.csv` |
| gap3 图 + delta 表 | `tools/plot_kpp_vs_chemmechsim.py --gap3`;`julia_runner/output/figs/{png,artifacts}/figure_kpp_vs_chemmechsim_het_gap3*` |
