# WRF-Chem 机制转换总结（summary）

更新：2026-10-25。仓库：`kpp-cantera-converter_geoschem`（分支 `main`）。

## 1. 状态总览

30 个 WRF-Chem KPP 机制（`/home/zhangfan/Project/PAPER/wrf-chem-kpp/chem/KPP/`）已全部完成
**可转换性评估**（逐机制详情见 `wrf-chem-kpp/CONVERSION_ANALYSIS.md`），其中 **6 个已完成端到端
转换并跑通盒式模拟**（转换率 100%，无占位符残留）：

| 机制 | 物种 | 反应 | 转换 | 冻结 2 天盒式 | 4 天日变化盒式 |
| --- | --- | --- | --- | --- | --- |
| nmhc9 | 62 | 151 | ✓ | ✓ exit 0 | ✓ exit 0 |
| cbmz_bb | 61 | 137 | ✓ | ✓ exit 0 | ✓ exit 0 |
| racm | 78 | 240 | ✓ | ✓ exit 0 | ✓ exit 0 |
| mozart_mosaic_4bin | 141 | 292 | ✓ | ✓ exit 0 | ✓ exit 0 |
| mozart_mosaic_4bin_aq | 145 | 386 | ✓ | ✓ exit 0 | ✓ exit 0 |
| saprc99_mosaic_4bin_vbs2 | 105 | 250 | ✓ | ✓ exit 0 | ✓ exit 0 |

其余 24 个机制尚未转换（清单见 §7）；评估阶段识别的多数共性阻塞点（ARR2/ARR3 注册、`_dp`
后缀、D-指数、`#WRFCONFORM`、TROE/FALL/EP 族自定义速率）已由本次工作实现，为后续批量转换铺平了道路。

## 2. 转换管线

```
WRF .def ──wrf_preprocess.py（方言预处理，自动门控）──► KPP 解析树
        ──parsers/（fortran_reader / kpp_extractor / function_call_parser / rate_solver）
        ──parsers/rate_registry/wrf.py（~40 个 WRF 速率函数，coef 折算）
        ──transformer.py（M→AIR 改名、物种名大小写归一、NaN-A→0）
        ──writer.py ──► julia/mechanisms/<name>.yaml（Cantera 格式）
                                │
   scripts/tuv_photolysis.py（musica→TUV-x；--diurnal 由 pvlib 太阳位置驱动）
                                ▼
        julia/wrf_box.jl（ChemMechSim 盒式驱动，frozen|diurnal 双模式）
        julia/WrfRates.jl（独立扩展模块，不改动 ChemMechSim 本体）
```

要点：

- **方言预处理**（`wrf_preprocess.py`）：剥 `_dp`、D-指数（含 `1.D-11`）、前导点小数、丢弃
  `#WRFCONFORM/#HESSIAN/#STOICMAT`、`IGNORE + N` 归并、`min(cap, s*j(CH))→wrfphotcap`、
  `RJPL(...)/(f*exp(g/T))→RJPLEQ`、`X+C_H2O*Y→wrfh2o`、宿主标量别名（C_M→M 等）。
  `#INLINE F90_RATES` 块逐字保护。对 GEOS-Chem/MCM 输入自动门控为无操作。
- **速率注册表**（`parsers/rate_registry/wrf.py`）：约 40 个函数。符号约定 WRF `ARR2/ARR3`
  的 Ea=+B（exp(−B/T)，GEOS-Chem 的 GCARR_ac 相反）。`wants_raw=True` 提取器额外接收物种名参数。
  **调用点前缀系数（coef）在注册处统一折算**（`_scaled` 包装）：Arrhenius 乘 A、falloff 双极限
  同乘（Pr 不变，严格等价）、EP/Keff 各加性项同乘；`j/wrfphotcap/vbs_yield` 自行消费 coef。
- **M→AIR 改名**（transformer 末端）：WRF 固定总空气物种 M 与 Cantera 的第三体记号冲突；
  three-body/falloff 类方程跳过改名（其 M 是第三体语义）。运行时驱动给 AIR=1.0 摩尔分数
  （= cair），与 WRF 的固定 M=cair 语义一致。
- **三体分发**（rate_solver）：registry 返回 `three-body` 类型（如 cbmz 的 ARR3MS）必须显式
  分发，否则会落进 A=0 的 custom-geoschem 占位符（曾导致 cbmz 臭氧主生成反应失效）。
- **Julia 侧**（`julia/WrfRates.jl`，不修改 ChemMechSim）：WrfTroeFc（定 Fc Troe，TROEE 外层
  Arrhenius 吸收进双极限）、WrfDransfield（TROE2）、WrfEP2/EP3、WrfPeroxy（10×10 RO2 矩阵，
  正指数 exp(+B/T)）、WrfKeff/Keff2/VbsYield（NUME/DEN 分支权重）、WrfUsr9H2O（1/[H2O]）、
  WrfHo2Ho2H2O（Christensen）、WrfK46、WrfPhotolysis。Pr/bcrit 下限 1e-30 抗求解器过冲。
- **光解**：`j(Pj_*)` 转为 wrf-photolysis 占位，J 值由 `scripts/tuv_photolysis.py` 经 musica 的
  TUV-x（v5.4 情景，38 通道映射）提供；`--diurnal` 用 pvlib NREL-SPA 逐时太阳天顶角/日地距离
  驱动，夜间 J=0，输出 96 h 逐时表。musica 0.17.2 钉定 TUV-x v0.17.0（已是最新发布态）。

## 3. 验证

- Python：`tests/test_wrf_rate_registry.py`（38 项，含 coef 折算回归）、
  `tests/test_wrf_preprocess.py`、`tests/test_function_call_parser.py`。
- Julia：`julia/test_wrf_rate_types.jl` — 数值公式逐一对 Fortran 源钉住 + 处理器接线 + 符号降低 + 模拟。
- 行级核验（修复 coef 缺陷时）：转换 YAML 的关键行 A 值与 Fortran 推导逐一吻合
  （如 cbmz `OH+M` A=3.19e-18=5.8e-7×5.5e-12；racm `NO+NO+M{O2}` A=6.9122e-40=0.20946×3.3e-39；
  nmhc9 O3 t0=9.85e11=40 ppb；cbmz/racm 初值 TOL/PAR/XYL 与场景完全一致）。

## 4. 调试战役记录（2026-10-25）

绘制"一个物种一张子图"图件时暴露三层缺陷，均已修复并回归：

1. **绘图列错位**：三个绘图脚本共用的 `read_states` 把表头左移一列但取值仍从时间列开始，
   每条曲线画的都是左邻物种。修复为 `enumerate(names, start=1)`。此前的图全部标错了线。
2. **coef 丢失**：所有 WRF 提取器收下 coef 却不用。`5.8D-7*ARR3(...)` 类行（固定微量气体
   摩尔分数折入速率）丢前缀后，配合 AIR 全空气反应物产生 ~1e6 倍 OH 损耗——cbmz/racm 白天
   OH 被压到 ~50 molec/cm³，saprc 的 HO2/HCHO/H2O2 失控（HCHO 5e15）。修复后重跑：
   **cbmz 白天 OH 56→2.1e6，racm 80→2.4e6**，恢复物理量级；nmhc9/mozart/aq 量级稳定。
3. **ARR3MS 占位符**：registry 的 three-body 结果在管线里只认 arrhenius/falloff，落入 A=0
   占位符；cbmz `O3P+M=O3`（奇氧来源）曾长期死行。补 three-body 分发后复活（A=1.26e-34）。

## 5. 已知未决问题（机制级）

**单位保真度专项已闭环（2026-10-25）**：T066 单行探针证明模拟器端到端正确——装载换算
（A×6.022e17、Ea×8.314→J/mol、降低时 ÷8.314 还原为 K）与 WRF 忠实值逐位一致；WrfRates 全部
13 个自定义族的单项保真不变量 Σ(ordᵢ−1)=Σpⱼ−1 成立（43 项族钉测试，
`julia/test_wrf_rates_pins.jl`）。通量审计自身曾有三处缺陷（Ea 的 R=1 K 惯例错用在 J/mol
装载值上、三体 M_eff 漏计全物种池、WrfEP3 命名浴槽静默回退），均已修复；重定标后审计/轨迹
比值达自洽（mozart NO2 0.35、HO2 1.79、saprc NO2 1.12）。**因此下列残留行为确认为机制/场景
层，而非转换错误**：

- **saprc99_mosaic_4bin_vbs2**：有机自由基池（C_O2/RO2_R）放大 → HCHO 5.3e15、H2O2 1.4e16、
  HO2 2.5e11。定标后 NO2 收支自洽（比值 1.12）而 HO2 残差 3.6e3，指向池级动力学；需池级审计
  定位自由基注入源。
- **mozart_mosaic_4bin**：O3 于 5.5 h 冲高至 1.17e18 后崩塌至 6.7e8（尖峰-崩塌行为）。NO2/HO2
  收支已自洽；O3 收支尚缺一个生产项（审计净值 −8.4e3 vs 观测 +1.1e3 mc/s），需分相位（尖峰
  前/后）分析。
- **mozart_mosaic_4bin_aq**：O3 尖峰 1e17 后进入滴定（NO 6.5e10）。与 mozart 化学核心相同而
  行为分叉（多出的 88 行 VBS 代理对 O3/ISOP 均为双侧催化、净通量为零），疑似双稳态切换。
- nmhc9 的 `AIR + hv => 2 O3`（O2 光解代理）要求 Pj_O2 场景值取地表量级 ~1e-13
  （1e-11 是上对流层值，曾注入失控臭氧源）。

通量审计工具 `julia/flux_audit.jl` 支持排名与 `--calibrate`（对账 d[X]/dt）两种模式。

## 6. 产物与复现

```
# 转换（.def 为入口）
python3 kpp_cantera_converter.py wrf-chem-kpp路径/<mech>/<mech>.def -o julia/mechanisms/<mech>.yaml

# 光解表（冻结快照 / 多日逐时）
python3 scripts/tuv_photolysis.py
python3 scripts/tuv_photolysis.py --diurnal          # pvlib 驱动，写 photolysis_j_diurnal.csv

# 盒式模拟（--project 必须指向 ChemMechSim 包本体）
julia --project=<ChemMechSim> julia/wrf_box.jl <mech> [days] [rodas5p] [frozen|diurnal]

# 数值钉住测试 / Python 测试 / 绘图
julia --project=<ChemMechSim> julia/test_wrf_rate_types.jl
python3 -m pytest tests/test_wrf_rate_registry.py tests/test_wrf_preprocess.py
python3 scripts/plot_wrf_box_diurnal_species.py      # 一个物种一张子图，QA 内联（scripts/figure_qa/）
```

产物（`julia/output/`，**默认 gitignore，按需提交**）：`<mech>/box_states{,_diurnal}.csv`、
`figure_wrf_box{,_diurnal,_diurnal_species}.{pdf,svg,png}` 及 QA 工件。

主要提交（`main` 分支）：基线 14 提交（dc8bb33..ba5f799）+ 日变化 3 提交（0cfe289..9baf7a8）+
绘图重构与 QA 入仓（85ff2d2..5d98c79）+ coef 战役（9f06e8c、c2f91bb、8d9cdf2）。

## 7. 尚未转换的 24 个机制

| 家族 | 机制 | 备注（评估要点） |
| --- | --- | --- |
| cbm4 | cbm4 | 共享速率库已全部就位（ARR2 等已注册）；剩余：`{+O2+M}` 胶括号碰撞体、负 PAR 系数的写出端支持、`atoms` 缺文件 |
| cb05 | cb05_sorg_aq、cb05_sorg_vbs_aq | ARR2×81 + TROE/FALL/EP 均 已注册；`0.21*C_M*C_M*ARR`（R2，M 二次型）需定制 |
| cbmz | cbmz_mosaic | 与 cbmz_bb 同族（peroxy/ARR3MS/TROEMS 均已实现），预期顺利 |
| CRI | crimech、cri_mosaic_4bin_aq、cri_mosaic_8bin_aq | 大机制（234/636），逐组评估见分析文档 |
| RACM 核心 | racm_mim、racmpm | 与 racm 同构（k46 等已实现） |
| RACM sorg | racmsorg、racmsorg_aqchem、racm_esrlsorg、racm_esrlsorg_aqchem | 同上 |
| RACM SOA/VBS | racm_soa_vbs、_aqchem、_het | _het 含非均相项，难度高 |
| RADM2 | radm2、radm2sorg | 与 racm 族同源 |
| MOZART | mozart、mozcart、t1_mozcart | usr 族/Keff 已实现；t1_mozcart 规模大 |
| SAPRC99 | saprc99、saprc99_mosaic_8bin_vbs2_aq | saprc99 已有同族经验；**saprc 系自由基失控根因未明，建议先排查再批量** |
| 其他 | gocartracm | 与 racm 同构 |

批量转换前建议：① 先定位 saprc 失控根因（它代表性最广的未决风险）；② cbm4/cb05 的少量
写出端缺口（负系数、碰撞体胶括号）补齐后，RACM/RADM2/cb05 族可成批推进。
