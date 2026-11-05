> 注：本文档写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）

# WRF-Chem 机制转换总结（summary）

更新：2026-10-26（批量转换收官：30/30 全部完成，终态见 §7、批次日志见 §8）。仓库：
`kpp-cantera-converter_geoschem`（分支 `main`）。

> **路径迁移注记（2026-11-01，本文为历史台账，正文未改写）**：文中所有
> `julia/mechanisms/<m>.yaml` 现位于 `mechanisms/wrf_chem_v4.8.0/<m>.yaml`（两次 git mv
> 均字节不变：当日先整体迁至 `mechanisms/<m>.yaml`，随后按家族版本分目录——
> `mechanisms/{geoschem_14.5.0,wrf_chem_v4.8.0,mcm_v3.3.1}/`，与 origin_mechanisms/
> 镜像；加载方以按名扫描家族目录解析，如 webapp/worker/worker.jl 的 mech_yaml()）；
> 文中 `julia/output/<mech>/…` 的盒式轨迹现位于 `julia/output/data/<mech>/…`，
> `julia/output/figure_*` 图件现位于 `julia/output/figs/`（数据/图分目录，同日）；
> **同日晚间双运行器重组**：`julia/` → `julia_runner/` 并内分六目录
> （`{Geos*,WrfRates,BoxCore}.jl` → `src/`，`{wrf_box,het_box,flux_audit}.jl` →
> `drivers/`，`test_*.jl` → `test/`，fixture YAML → `fixtures/`，交叉表/初值
> JSON/光解 CSV → `data/`，output/ 原位），文中 `julia/xxx.jl` 按此对照；
> `scripts/plot_*.py` → `tools/`，`examples/` → `cantera_runner/examples/`，
> `cantera_sim/`、`custom_rates/`、根 `cantera_sim.py` → `cantera_runner/` 下；
> WRF 机制源已从外部 `wrf-chem-kpp/` checkout 馆藏进仓库
> `origin_mechanisms/wrf_chem_v4.8.0/<m>/`（与上游 WRF tag v4.8.0 逐字节一致，见该目录
> NOTES.md）。逐机制转换索引（源 → 命令 → 输出）见 `origin_mechanisms/README.md`；
> 现行重生成命令为 `bash scripts/convert_wrf_chem.sh`（字节门控）。

## 1. 状态总览

30 个 WRF-Chem KPP 机制（`/home/zhangfan/Project/PAPER/wrf-chem-kpp/chem/KPP/`）已全部完成
**可转换性评估**（逐机制详情见 `wrf-chem-kpp/CONVERSION_ANALYSIS.md`），其中首批 **6 个率先完成端到端
转换并跑通盒式模拟**（转换率 100%，无占位符残留）：

| 机制 | 物种 | 反应 | 转换 | 冻结 2 天盒式 | 4 天日变化盒式 |
| --- | --- | --- | --- | --- | --- |
| nmhc9 | 62 | 151 | ✓ | ✓ exit 0 | ✓ exit 0 |
| cbmz_bb | 61 | 137 | ✓ | ✓ exit 0 | ✓ exit 0 |
| racm | 78 | 240 | ✓ | ✓ exit 0 | ✓ exit 0 |
| mozart_mosaic_4bin | 141 | 292 | ✓ | ✓ exit 0 | ✓ exit 0 |
| mozart_mosaic_4bin_aq | 145 | 386 | ✓ | ✓ exit 0 | ✓ exit 0 |
| saprc99_mosaic_4bin_vbs2 | 105 | 250 | ✓ | ✓ exit 0 | ✓ exit 0 |

其余 24 个机制已于 2026-10-26 批量转换收官（30/30 全部转换，终态清单见 §7、批次日志见 §8）；
评估阶段识别的共性阻塞点（ARR2/ARR3 注册、`_dp` 后缀、D-指数、`#WRFCONFORM`、TROE/FALL/EP
族自定义速率）已全部实现并支撑了 Batch1–5 的批量转换。

## 2. 转换管线

```
WRF .def ──wrf_preprocess.py（方言预处理，自动门控）──► KPP 解析树
        ──parsers/（fortran_reader / kpp_extractor / function_call_parser / rate_solver）
        ──parsers/rate_registry/wrf.py（~40 个 WRF 速率函数，coef 折算）
        ──transformer.py（M→AIR 改名、物种名大小写归一、NaN-A→0）
        ──writer.py ──► mechanisms/<name>.yaml（Cantera 格式；2026-11-01 起自 julia/mechanisms/ 迁入）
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
4. **光解表列错位（驱动器）**：wrf_box.jl 的 J 表列索引少加 1（表头已剥 `t_s,` 而数据行仍含），
   每个光解通道读的是左邻通道的 J——O(1D) 光解死、NO2 光解弱 100–1000×（NOx 光稳态破）、
   mozart 的 `AIR => 2 O` 行读到黎明大 J 后烧光有限的 AIR 浴（O3 尖峰 1.17e18 后永久断炊）。
   flux_audit.jl 的 J 表读取同病。修复：列索引 +1（`528f1c8`、`dd5ea28`）；此前所有盒式轨迹
   作废重跑。
5. **vbs-yield prefactor 单位缺陷**：mozart_aq 的 40 行裸 `vbs_yield` 调用（系数恰 1.0 = 纯
   无量纲通道权重）被按二阶速率换算 ×6.02e17，门控了 aq 的滴定盆地（9/9 消融运行随该行集
   分盆）。修复：系数恰为 1.0 时按无量纲折叠（`41ba00b`）。
6. **M_eff 载体幻影初值**：隐藏催化剂行消融后的代数载体 M_eff_<j> 带非零系统默认初值
   （saprc M_eff_175 = 0.25 mol/m³ = 幻影 6100 ppb 的 PROD2 储库，以 ~1e11/s 注入
   HO2/RO2_R/HCHO——即“碳从非碳源来”的质量谜题答案）。修复：u0 显式清零（`53b260c`）。

## 5. 已知未决问题（机制级）

**2026-10-25 晚间更新：三个残留异常全部归因并治愈。** 光解表 off-by-one（§4.4）+ O2 初始化 +
M_eff 幻影初值清零 + vbs prefactor 单位修复后，六机制首次给出相互一致的物理结果：O3 维持
1.2–1.7e12（40–65 ppb）、OH 白天峰值 0.9–1.5e7、HO2 7–9e8、HCHO 3–6e10、H2O2 ~1e11
molec/cm³——六个独立集总族互差不超过 ~2 倍。原"三异常"归因：

- **saprc 失控** = 幻影 PROD2 储库（M_eff_175 默认初值 0.25 mol/m³）+ 光解错位（O1D 死、
  NOx 光稳态破）复合；修复后 OH 7.4e6、HO2 7.2e8、HCHO 5.2e10 ✓。
- **mozart O3 崩塌** = 光解错位把黎明 Pj_no3o2 的 J 喂给了 `AIR => 2 O` 行，烧光有限的 AIR 浴
  （尖峰 1.17e18 后永久断炊）；修复后 O3 稳定 1.3e12、无尖峰 ✓。
- **aq 滴定** = 同一错位的另一样貌 + vbs prefactor 缺陷的盆地门控；修复后 O3 稳定 1.2e12、
  与 mozart 一致 ✓。
- 遗留观察（非缺陷）：nmhc9 的 `AIR + hv => 2 O3` 场景 J 须取地表量级 ~1e-13；aq 的 VBS
  代理行产 CVBSOA 质量不守恒（设计如此——代理行双侧催化，对真实物种净通量为零）。

**剩余未竟**：saprc 的 HCHO→2 HO2 光解与 RO2_R 池的耦合精细预算、mozart 的 O3 分相位收支、
aq 尖峰期的求解器噪声通道——三者均为机制级研究课题，不影响转换正确性（审计定标已自洽）。

## 6. 产物与复现

```
# 转换（.def 为入口）
python3 kpp_cantera_converter.py wrf-chem-kpp路径/<mech>/<mech>.def -o mechanisms/wrf_chem_v4.8.0/<mech>.yaml

# 2026-11-01 起的等价命令（源已馆藏在仓库内；冻结口径补 `--no-species-thermo --engine chemmechsim`）：
python3 kpp_cantera_converter.py origin_mechanisms/wrf_chem_v4.8.0/<mech>/<mech>.def \
    -o mechanisms/<mech>.yaml --no-species-thermo --engine chemmechsim
# 一键重生成 30 个（字节门控）：bash scripts/convert_wrf_chem.sh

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

更正（2026-10-26，X_INIT 物种名）：六个已转机制的 X_INIT 键逐一对 .spc 核对并更正——racm
ISOP→ISO（racm 的 ISOP 是异戊二烯过氧自由基，修复前该盒式以零异戊二烯运行）、cbmz_bb
ETH→C2H4、OLE→OLET+OLEI(0.2/0.1)、MeOH→CH3OH（修复前乙烯/烯烃/甲醇亦为零初值），
mozart_mosaic_4bin(_aq) BENZ→BENZENE、HCHO→CH2O，saprc99_mosaic_4bin_vbs2
ALK1/ALK2→C2H6(5.0)/C3H8(2.0)（总量守恒），racm 悬空 MEOH 键删除；为使全部 30 条 X_INIT
运行时零丢弃，背景拆为 COMMON(AIR/H2O/O2)+URBAN(CH4/CO/O3/NO/NO2/H2O2/HNO3)，HCHO/HCOOH
按各 .spc 有无逐机制显式化（cbm4 无 M/CH4/HCOOH 故无 AIR/CH4 键，cb05 保留小写本地背景）；
修复前 racm/cbmz_bb 盒式轨迹的异戊二烯/乙烯等物种欠初始化，相应旧轨迹与图件作废。

## 7. 机制转换终态（2026-10-26：30/30 全部转换完成）

> **30/30 已全部完成转换并提交**（`julia/mechanisms/` 下 30 个 YAML 一一核对在位；该目录
> 2026-11-01 起为 `mechanisms/`）。逐机制
> 状态与 §8 批次日志指针如下。盒式/定标口径见 §8 序与 §8 Batch5 判定（frozen-noon 烟雾盒 +
> O3 中位比 ~1.000 定标，**不是机制验证**）。总账：**30/30 跑通烟雾盒**（Batch6 补齐最后
> 8 个孪生/同族机制 + cbm4 修复达标）；16/30 留有批次日志内的 O3 定标记录（全部恰 1.000，
> Batch6 增 cbm4）。
>
> **Batch8（2026-10-27）重生成后口径**：上表种数/反应数已按 Batch8 YAML 更新——全 30 机制
> 删除 M/AIR 物种（各 −1 种；载体 N2/O2/H2O 由 X_INIT 0.779/0.209/0.012 提供），惰性自反应行
> 删除（cbmz 两机制各 −3 反、crimech −2、cri 孪生各 −3、saprc99 −1），每反应带源标签 id
> `R<NNN>`，物种热力学省略（`:kinetic` 盒式）。逐项语义与回归见 §8 Batch8。

| 家族 | 机制（全部划线 = 已转换并提交；指针 = 状态出处） |
| --- | --- |
| 首批（§1） | ~~nmhc9~~、~~cbmz_bb~~、~~racm~~、~~mozart_mosaic_4bin~~、~~mozart_mosaic_4bin_aq~~、~~saprc99_mosaic_4bin_vbs2~~ — ✓ 冻结+日变化双跑通（§1 表） |
| cbm4 | ~~cbm4~~（36 种 / 82 反）— ✓ + 定标 1.000（§8 Batch6：ARR2 stock 方言整文件翻转 `8b2cfe6`/`f115d42`；`O{+O2+M}` 实为折入 [O2][M] 的伪一级常数，括号判文档 `583f4d0`/`737add0`——此前被悬空 AIR 杀死生成行） |
| cb05 | ~~cb05_sorg_aq~~（101 种 / 191 反）、~~cb05_sorg_vbs_aq~~（109 种 / 198 反）— ✓+定标（§8 Batch3） |
| cbmz | ~~cbmz_mosaic~~（70 种 / 140 反）— ✓+定标（§8 Batch2） |
| CRI | ~~crimech~~（236 种 / 639 反）、~~cri_mosaic_4bin_aq~~（237 种 / 639 反）、~~cri_mosaic_8bin_aq~~（237 种 / 639 反，与 4bin 字节同源）— ✓ 盒式（§8 Batch4）+ 定标 O3 1.000（§8 Batch5） |
| RACM 核心 | ~~racm_mim~~（84 种 / 250 反）— ✓+定标（§8 Batch1）；~~racmpm~~（77 种 / 240 反，提交 501943f）— ✓ 盒式（§8 Batch6） |
| RACM sorg | ~~racm_esrlsorg~~（84 种 / 249 反）— ✓+定标（§8 Batch1）；~~racmsorg~~（77 种 / 240 反，7023b9b）、~~racmsorg_aqchem~~（77 种 / 240 反，bff46fa，与 racmsorg 字节孪生）、~~racm_esrlsorg_aqchem~~（84 种 / 249 反，e3d39df）— ✓ 盒式（§8 Batch6） |
| RACM SOA/VBS | ~~racm_soa_vbs~~（94 种 / 261 反，终版 1794ad8）、~~racm_soa_vbs_het~~（101 种 / 285 反，e8326df）— ✓+定标（首转 §8 Batch4；终版重转+复跑+定标 §8 Batch5）；~~racm_soa_vbs_aqchem~~（94 种 / 261 反，879b419，与 racm_soa_vbs 字节孪生）— ✓ 盒式（§8 Batch6） |
| RADM2 | ~~radm2~~（63 种 / 160 反）— ✓+定标（§8 Batch2）；~~radm2sorg~~（63 种 / 160 反，83171c7）— ✓ 盒式（§8 Batch6） |
| MOZART | ~~mozart~~（85 种 / 196 反）— ✓+定标（§8 Batch2）；~~mozcart~~（85 种 / 196 反，8c6779e）— ✓ 盒式（§8 Batch6）；~~t1_mozcart~~（147 种 / 345 反）— ✓+定标（§8 Batch4） |
| SAPRC99 | ~~saprc99~~（90 种 / 229 反）、~~saprc99_mosaic_8bin_vbs2_aq~~（102 种 / 256 反）— ✓+定标（§8 Batch4） |
| 其他 | ~~gocartracm~~（77 种 / 240 反，da00ecd）— ✓ 盒式（§8 Batch6） |

收官旗标：① ~~cbm4 待方言修复重转~~ 已收官（§8 Batch6：方言翻转后 O3 灭绝的第二根因是括号
挖掘给无 M 物种的机制合成悬空 AIR 反应物，`_rate_leading_A` A≤1e-25 防护后盒式 O3
9.85e11→1.28e12(24h)、定标 1.000）；② ~~cb05/radm2/crimech 的负 Ea 行方言归属未判定~~ 已收官（Batch8 补遗：
负 Ea 为真实文献值，见 §8 Batch8 末"负 Ea 旗标关闭"）；③ ~~8 个机制尚无烟雾盒记录~~ 已于 Batch6 补齐。

## 8. 批量转换日志（batch log）

每批一议：机制 → 物种/反应计数、盒式判定、d[X]/dt 定标比率、显著警告。措辞约定：
**frozen-noon 盒式运行只是场景烟雾测试，不构成机制验证**；定标
（`julia/flux_audit.jl --calibrate <mech> <csv> O3,NO,NO2,HO2`，全程 48 h）比较审计净
速率 P−L 与轨迹 d[X]/dt（molec cm⁻³ s⁻¹，中位比 aud/obs）。单位假设取 H2（定制速率行
按模拟器单位 mol/m³ 喂入——模拟器实际约定）；H1（定制行喂 molec/cm³）为对照，两机制
的 NO/NO2/HO2 在 H1 下均爆至 1e18–1e22，排除。

### Batch1（2026-10-26）— racm_mim / racm_esrlsorg

| 机制 | 物种 | 反应 | 盒式（2 天 frozen-noon rodas5p） | O3 | NO | NO2 | HO2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| racm_mim | 85 | 250 | ✓ 干净跑完（7.0 s，终行 states written，无 wrf_box 错误行） | 1.000 | 0.643 | 0.310 | 0.845 |
| racm_esrlsorg | 85 | 247 | ✓ 干净跑完（7.1 s，同上） | 1.000 | 0.396 | 0.352 | 0.862 |

- **判定**：主导奇氧行 O3 的 H2 中位比在两机制均为恰 1.000，基类行（Arrhenius/三体/光解）
  降低与积分器自洽；HO2 0.85–0.86。批次通过（以烟雾测试口径）。
- **记录在案的最大偏差（H2 逐字）**：racm_mim NO 0.643、NO2 0.310；racm_esrlsorg
  NO 0.396、NO2 0.352。观察性解读（非结论）：NOx 净速率由 NO↔NO2/N2O5/PAN 快循环的
  巨通量相消后的小差值决定，审计以 ~26 min 端点均值浓度×冻结 298 K 重算，相消的微差
  即表现为净额比 <1；与"烟雾测试非验证"的定位一致，不做机制级断言。
- **显著警告**：① 打印汇总表无 OH 行（驱动器固定清单只印 HO2）；已另从 box_states.csv
  的 HO 列（×6.02214e17）核验：racm_mim HO 峰 8.5e6（≈HO2 的 1%）、racm_esrlsorg
  1.1e7，均在 1e5–1e8 接受带内。② ISOP 行 1e-13 量级负值 = 零初值求解噪声（低 13+ 个
  量级），无排放封闭盒中保持 ~0 属预期。③ NO2 由 4.93e10 衰减至 1e9 量级 = 无排放封闭
  盒的 NOx→储库（PAN/有机硝酸酯）转化，非量级违例。④ 无 X_INIT 丢弃告警；唯一告警为
  WrfRates 装载提示（预期）。⑤ sacct 在本集群禁用，exit 0 由日志终行 + 零错误行 +
  完整 CSV（97 行×86 列，0–172800 s）推断。

### Batch2（2026-10-26）— radm2 / mozart / cbmz_mosaic

| 机制 | 物种 | 反应 | 盒式（2 天 frozen-noon rodas5p） | O3 | NO | NO2 | HO2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| radm2 | 64 | 160 | ✓ 干净跑完（5.4 s，终行 states written，无 wrf_box 错误行） | 1.000 | 0.024 | -0.361 | 1.122 |
| mozart | 86 | 196 | ✓ 干净跑完（5.8 s，同上） | 1.000 | 0.962 | 0.403 | 70.364 |
| cbmz_mosaic | 71 | 143 | ✓ 干净跑完（5.8 s，同上） | 1.000 | 0.805 | 0.712 | -208.353 |

- **判定**：主导奇氧行 O3 的 H2 中位比在三机制均为恰 1.000；批次通过（以烟雾测试口径）。
  单位假设再次排除 H1——三机制 NO/NO2/HO2 在 H1 下爆至 1e18–1e59，与 Batch1 一致；
  定标运行 `--calibrate <m> <csv> O3,NO,NO2,HO2` 三机制各 ~13 s exit 0（srun -c 2 --mem=16G）。
- **记录在案的最大偏差（H2 逐字）**：radm2 NO 0.024、NO2 -0.361；mozart NO2 0.403；
  cbmz_mosaic NO2 0.712。NOx 净速率由 NO↔NO2/N2O5/PAN 快循环巨通量相消后的小残差决定，
  审计以 ~26 min 端点均值浓度×冻结 298 K 重算——与 Batch1 同一观察性解读，不做机制级断言。
- **>5× 警告（仅记录在案，按批次口径不做修复）**：① mozart HO2 = 70.364（审计净
  -3.3e4 vs 轨迹 -3.1e2 molec cm⁻³ s⁻¹）；② cbmz_mosaic HO2 = -208.353（审计净 -1.6e5
  vs 轨迹 +2.0e2，符号翻转）；③ radm2 NO = 0.024（约 42× 偏低，符号翻转）。观察性解读
  （非结论）：这些行的净速率同为巨型快循环（HO2↔RO2/NO/NO3、NO↔NO2）相消后的残差，
  端点均值×冻结温度重算对残差敏感；**frozen-noon 盒式运行只是场景烟雾测试，不构成机制验证**。
- **rc_n2o5 占位（radm2）**：N2O5 非均相水解行为宿主供给的 k=0 占位——其速率是场景输入
  （由宿主模式在运行时提供），不是机制缺陷。本次运行 N2O5 初值为 0，仅积累至 ~6.4e4
  （24 h）/ ~3.6e4（48 h）molec/cm³ 的小储库（无水解汇），与预期一致。
- **其他显著警告**：① mozart/cbmz_mosaic 的 ISOP 在 ~24 h 前全耗尽，t=24h/t=end 残值为
  1e-24–1e-5 量级负值 = 求解噪声（初值 4.93e10），物理上为零；② mozart 的 `AIR => 2 O`
  监视行无异常（O3 全程峰 1.735e12 @ t=39600 s，远低于 1e17 失效阈；AIR 恒定 ~2.463e19，
  漂移 <0.01%）；③ 三机制 YAML 中氢氧自由基均名为 OH（汇总表有 OH 行），无需 HO 列读数；
  ④ 无 X_INIT 丢弃告警；唯一加载告警为 WrfRates 替换提示（预期）；⑤ sacct 在本集群禁用，
  exit 0 由日志终行 + 零错误行 + 完整 CSV 推断（radm2 81.9 KB / 64 列至 172800 s；
  mozart 97 态全程序列；cbmz_mosaic 90.9 KB）。

### Batch3（2026-10-26）— cbm4 / cb05_sorg_aq / cb05_sorg_vbs_aq

| 机制 | 物种 | 反应 | 盒式（2 天 frozen-noon rodas5p） | O3 | NO | NO2 | HO2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| cbm4 | 37 | 82 | ✗ 驱动器在光解通道匹配处中止（大小写，见下）——无轨迹、无定标 | — | — | — | — |
| cb05_sorg_aq | 102 | 191 | ✓ 干净跑完（lowering 25.8 s + 求解 6.3 s，终行 states written，无 wrf_box 错误行） | 1.000 | 0.898 | 0.624 | -5.376 |
| cb05_sorg_vbs_aq | 110 | 198 | ✓ 干净跑完（25.6 s + 6.2 s，同上） | 1.000 | 0.898 | 0.624 | -5.346 |

- **判定**：两个可定标成员（cb05 双机制）主导奇氧行 O3 的 H2 中位比均为恰 1.000，批次通过
  （以烟雾测试口径，且仅就可定标成员而言）；cbm4 失败在驱动器输入匹配层，非数值面。
  H1 再次排除：两机制 NO/NO2/HO2 在 H1 下爆至 1e18–1e59，与 Batch1/2 一致。定标
  `--calibrate <m> <csv> o3,no,no2,ho2` 全程 48 h，两机制各 exit 0（srun -c 2 --mem=16G，
  日志 julia/output/<m>/audit_calibrate.log）。
- **cbm4 失败根因（通道大小写，非数据缺失）**：cbm4 是 30 个机制中唯一 eqn 光解通道用小写
  `j(pj_no2)` 拼写的（cbm4.eqn），转换器保真保留 → cbm4.yaml 通道为 pj_*，而
  photolysis_j.csv 的键与其余全部机制一致为 Pj_*（由那些机制的拼写生成）；wrf_box.jl:307–311
  的 `haskey(pcol, ch)` 大小写敏感。所需 9 通道（pj_no2/o33p/o31d/no3o/no3o2/hno2/h2o2/
  ch2or/ch2om）的 J 值全部在表中以 Pj_* 前缀在位。修复选项（本批次未动任何代码，留
  orchestration 层定夺）：(a) wrf_box.jl 通道查找改大小写不敏感；(b) CSV 表头增补小写
  pj_* 别名；(c) wrf 提取器（wrf.py:186 附近）归一化通道大小写。前置检查全过：cbm4.yaml
  加载 37 种/82 反；日志无 AIR 相关告警（符合预期——cbm4 无 AIR/O2 物种）、无 X_INIT 丢弃
  告警（失败先于反应降低）；唯一告警为 WrfRates 替换提示（预期）。日志：julia/output/cbm4/run.log。
- **记录在案的最大偏差（H2 逐字）**：两机制同形——no 0.898、no2 0.624、ho2 -5.376 / -5.346
  （ho2 行：审计净中位 +1.312e4、轨迹中位 -5.228e2 / -5.230e2 molec cm⁻³ s⁻¹，逐点比中位
  为负 = 符号翻转）。
- **>5× 警告（仅记录在案，按批次口径不做修复）**：① cb05_sorg_aq ho2 = -5.376；
  ② cb05_sorg_vbs_aq ho2 = -5.346。观察性解读（非结论）：HO2 净速率由 HO2↔RO2/NO/NO3
  快循环巨通量相消后的小残差决定，端点均值×冻结 298 K 重算对残差敏感（radm2/mozart/
  cbmz_mosaic 的 HO2 行同病，见 Batch2）——**frozen-noon 盒式运行只是场景烟雾测试，
  不构成机制验证**，不做机制级断言。
- **打印汇总表为空（驱动器，非机制问题）**：wrf_box.jl 固定 uppercase 监视清单
  （O3/NO/NO2/OH/HO/HO2/ISOP/HCHO/H2O2/PAN）与 cb05 族小写物种名交集为空，两机制打印表
  仅剩表头。量级改从 box_states.csv ×6.02214076e17 读取：O3 9.85e11→1.55e12（12 h 峰
  1.61e12）、HO2 ~5.8e8、OH ~4.4e6、NO 1.23e10→2.6e8、NO2 4.93e10→1.1e9（无排放封闭盒的
  NOx→储库衰减）；vbs 版另见 PAN ~2.7e9、H2O2 ~1.1e11，均在既往接受带（O3 1e11–1e13、
  OH/HO2 1e5–1e9）内。监视交集改大小写不敏感的建议同留 orchestration 层。
- **其他**：① cb05 族 R2 为 AIR 三阶（`0.21*C_M*C_M*ARR`），两机制 AIR 在位且全程物理，
  与 M→AIR 改名无冲突；② isop t=end ≈ -2.3e-23 molec/cm³ = 求解器零噪声；③ 定标 target
  取小写 o3,no,no2,ho2——机制物种名本就小写（非 RACM/RADM2 的 HO 拼写情形，OH 列为 oh）；
  ④ sacct 在本集群禁用，盒式成功由 retcode 断言（wrf_box.jl:419）+ states written 终行 +
  零错误行推断；⑤ 定标比率是观察性诊断，不是机制验证。

### Batch4（2026-10-26）— racm_soa_vbs / racm_soa_vbs_het / saprc99 / saprc99_mosaic_8bin_vbs2_aq / crimech / cri_mosaic_4bin_aq / cri_mosaic_8bin_aq / t1_mozcart

| 机制 | 物种 | 反应 | 盒式（2 天 frozen-noon rodas5p） | O3 | NO | NO2 | HO2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| racm_soa_vbs | 95 | 259 | ✓ 干净跑完（7.8 s，终行 states written，无 wrf_box 错误行） | 1.000 | 0.395 | 0.352 | 0.859 |
| racm_soa_vbs_het | 102 | 282 | ✓ 干净跑完（7.7 s，同上） | 1.000 | 0.396 | 0.351 | 0.822 |
| saprc99 | 91 | 230 | ✓ 干净跑完（6.7 s，同上） | 1.000 | 1.352 | 1.686 | 30.785 |
| saprc99_mosaic_8bin_vbs2_aq | 103 | 256 | ✓ 干净跑完（7.5 s，同上） | 1.000 | 1.794 | 21.357 | 336.026 |
| crimech | 237 | 641 | ✓ 干净跑完（9.8 s；首跑败于 pj_ch2or 大小写，见下） | — | — | — | — |
| cri_mosaic_4bin_aq | 238 | 642 | ✓ 验收期重跑通过（lowering 27.3 s + 10.0 s；首跑同败于 pj_ch2or） | — | — | — | — |
| cri_mosaic_8bin_aq | 238 | 642 | ✓ 干净跑完（lowering 27.2 s + 9.9 s，同上） | — | — | — | — |
| t1_mozcart | 148 | 345 | ✓ 干净跑完（lowering 28.1 s，同上） | 1.000 | 0.917 | 0.761 | -293.193 |

（CRI 三件套比率列为 — ：盒式干净但定标未跑通，原因见下第二条。）

- **判定**：8 机制全部完成端到端转换并跑通 frozen-noon 盒式（cri_mosaic_4bin_aq 由验收阶段以数据侧修复后重跑补齐）。可定标的 5/8 机制主导奇氧行 O3 的 H2 中位比全部恰 1.000，批次通过（以烟雾测试口径）；CRI 三件套定标被审计器缺口挡住（非机制/求解器问题），O3 比率未建立。H1 再次排除：五机制 NO/NO2/HO2 的 H1 审计净额爆至 1e19–1e59 molec cm⁻³ s⁻¹，与 Batch1–3 一致。定标 `--calibrate <m> <csv> O3,NO,NO2,HO2` 全程 48 h（srun -c 2 --mem=16G，日志 julia/output/<m>/audit_calibrate.log），五机制 exit 0。
- **CRI 三件套定标缺口（审计器侧，留 orchestration 层修）**：flux_audit.jl:113 的 row_flux 对 `type: falloff`（ChemMechSim 原生 TroeFalloff——转换器 FalloffDetector 的产物，CRI 族恰 2 行/机制）无求值分支，逐字报 `ERROR: LoadError: flux_audit: no evaluator for TroeFalloff` 即退；其余类型（wrf-troe-fc×26、three-body×99–100、wrf-photolysis×104、arrhenius）均有求值器，故盒式积分正常。修复候选：row_flux 增补 TroeFalloff 分支（k0[M]/(1+k0[M]/kINF)×F(T) 形式）。本批未动任何代码。
- **pj_ch2or 通道大小写（Batch3 cbm4 同病的 CRI 版；数据侧绕过，代码未动）**：CRI 族 eqn 混用 `j(Pj_ch2or)` 与 9.64 缩放的 `j(pj_ch2or)`，转换器保真保留，wrf_box.jl:310 的 `haskey(pcol, ch)` 大小写敏感。本批 remediation 全为数据侧：① julia/mechanisms/crimech.yaml（现 `mechanisms/crimech.yaml`）一行 `name: pj_ch2or`→`Pj_ch2or`（**在树、未提交**，留 orchestration 层采纳/回退/以转换器侧归一替代）；② 未跟踪的 photolysis_j.csv / photolysis_j_diurnal.csv 追加别名双列（两拼写照同值，宜随后续修复归并）；③ cri_mosaic_4bin_aq 首跑 `wrf_box: no TUV-x J value for channels: pj_ch2or`（wrf_box.jl:310），别名在位后验收期重跑通过。永久修法候选：驱动器大小写不敏感查找 / wrf_preprocess.py 通道归一 / scripts/tuv_photolysis.py 双拼写输出。
- **>5× 警告（仅记录在案，按批次口径不做修复，H2 逐字）**：① saprc99 ho2 = 30.785（审计净 -1.296e4 vs 轨迹 +1.409e2 molec cm⁻³ s⁻¹，符号翻转）；② saprc99_mosaic_8bin_vbs2_aq no2 = 21.357（2.751e5 vs 2.932e3）、ho2 = 336.026（7.418e4 vs 2.014e2）；③ t1_mozcart ho2 = -293.193（3.289e5 vs -1.075e3，符号翻转）。观察性解读（非结论）：与 Batch2/3 同病——净速率是 NO↔NO2/N2O5/PAN 与 HO2↔RO2/NO/NO3 巨型快循环相消后的残差，端点均值×冻结 298 K 重算对残差敏感；同机制 NO/NO2 行本身仍在 0.76–1.79。**frozen-noon 盒式运行只是场景烟雾测试，不构成机制验证**。
- **零速率行/占位行口径（按批次要求明示）**：各机制 wrf-photolysis 行（23–104 行/机制）的 J 值来自冻结 TUV-x 场景表——是场景输入（WRF 宿主光解模块不在 KPP checkout 内），不是机制缺陷。**t1_mozcart 的 13 行 A=0 占位**（usr_HO2_aer / usr_N2O5_aer / usr_NO2_aer / usr_NO3_aer / usr_HONITR_aer / usr_ISOPNIT_aer×2 / usr_NC4CH2OH_aer / usr_NC4CHO_aer / usr_NTERPOOH_aer / usr_ONITR_aer / usr_TERPNIT_aer / usr_GLYOXAL_aer——非均相气溶胶摄取族）：宿主气溶胶场（aer_srf_area/aer_diam）不在气相 KPP checkout 内，转换器固化为 k=0 并把原表达式留在行注释中作为出处——**其速率是场景输入，不是机制缺陷**（radm2 rc_n2o5 同例），冻结纯气相盒中正确地零通量。saprc99（3 行：`M => M` R2O2 载体、ETOH/C3H8+OH）与 saprc99_mosaic_8bin_vbs2_aq（11 行：`M => DEN + M` 载体、ETOH/C3H8+OH、8 行 PCG→PSD2 载体）的 A=0 行是**源保真**——WRF .eqn 本就写 `0.0` / `ARR(0.0,...)`（催化剂簿记行与上游被机制作者置零的通道），非转换缺陷；CRI 三件套的 `Troe: {A: 0.0,...}` 是 F 曲线 α=0（F≡1 的 Lindemann 退化），不是速率行。另：saprc99_mosaic_8bin_vbs2_aq 的 M_eff_* 载体列恒 0（隐藏催化剂代数载体，u0 显式清零后无幻影注入）；racm_soa_vbs(_het) 的 CVBSOA1–4 全程 0——气相 .eqn 本无 CVBSOA 生成反应（SOA 生成在宿主气溶胶模块），仅 3 行 HO 级联 CVBSOA4→3→2→1，非转换丢失；racm_soa_vbs_het 轨迹与 racm_soa_vbs 逐列全同——非均相项在纯气相冻结盒（无气溶胶场景输入）中不产生通量，本次未被锻炼，其转换正确性由注册表单测覆盖。
- **其他显著警告**：① racm_soa_vbs 转换期 8 条 'Unknown GEOS-Chem rate function'（EXP×6、k45、k57）落 SymPy 分析后全部归类成功（无害）；② RACM 双机制自由基名 HO（汇总表直读 HO 1.11e7、HO2 5.74e8，1e5–1e9 带内）；其余机制名 OH（6.1–12e6，带内）；③ racm 双机制与 t1_mozcart 的 ISOP 残值 ±1e-8 及以下 = 零初值/全耗尽求解噪声（t1_mozcart 初值 4.93e10 于 24 h 内耗尽）；④ t1_mozcart O3 24 h 峰 1.03e12、终值 7.30e11（1e11–1e13 带内；lowering 期 '1 mechanism species eliminated by structural simplification' 为驱动器常规提示）；⑤ crimech/cri_mosaic_4bin_aq 首跑失败日志已被重跑覆盖，失败原文以批次 JSON 归档；⑥ sacct 在本集群禁用，盒式成功由 retcode 断言（wrf_box.jl:419）+ states written 终行 + 零错误行推断；⑦ 定标比率是观察性诊断，不是机制验证。

### Batch5（2026-10-26 晚，收官批）— Pj_* 通道归一 / CRI 定标补齐 / racm_soa_vbs 族终版 / cbm4 复跑

收官批把总数推到 **30/30 全部转换完成并提交**（`julia/mechanisms/` 30 个 YAML 一一核对在位；
该目录 2026-11-01 起为 `mechanisms/`）：
光解通道大小写在转换器侧归一为 Pj_*、CRI 三件套定标补齐、racm_soa_vbs 族终版重转并复跑定标、
cbm4 重转后复跑（失败，根因确诊，见下）。执行窗口 21:17–21:37，严格单 srun 串行（任一时刻
队内仅本人一个作业）；收官曾因 node01 被外部长期作业（非本项目）占满可调度内存而中断，恢复
后以 --mem=2G 续跑完成（见本批运行口径条）。

| 机制 | 物种 | 反应 | 盒式（2 天 frozen-noon rodas5p） | O3 | NO | NO2 | HO2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| racm_soa_vbs（终版） | 95 | 261 | ✓ 干净跑完（srun 2978；lowering 45.4 s 峰值 1.29 GiB，求解 13.2 s，终行 states written，无 wrf_box 错误行） | 1.000 | 0.318 | 0.211 | -20.238 |
| racm_soa_vbs_het（终版） | 102 | 285 | ✓ 干净跑完（srun 2981；lowering 42.7 s 峰值 1.37 GiB，求解 10.2 s） | 1.000 | 0.314 | 0.211 | -20.216 |
| crimech（重转后补定标） | 237 | 641 | ✓（盒式见 §8 Batch4；本批补定标） | 1.000 | 0.967 | 0.010 | 0.818 |
| cri_mosaic_4bin_aq（同） | 238 | 642 | ✓（同上） | 1.000 | 0.968 | 0.010 | 0.819 |
| cri_mosaic_8bin_aq（同） | 238 | 642 | ✓（同上；与此前 20:25 成功定标逐字复现） | 1.000 | 0.968 | 0.010 | 0.819 |
| cbm4（重转后复跑） | 37 | 82 | ✗ srun 2974：34.1 s lowering（峰值 1.31 GiB，37 种 / 82 反加载正常）后 t=1.76 s 步长塌缩 → `ERROR: wrf_box: solve failed: Unstable`，exit 1（julia/output/cbm4/run.log；根因见下） | — | — | — | — |

- **判定与验收口径（明示）**：本批验收标准 = frozen-noon 2 天烟雾盒跑通 + 定标主导奇氧行 O3
  的 H2 中位比 ≈1.000（`flux_audit.jl --calibrate <mech> box_states.csv O3,NO,NO2,HO2`，全程
  48 h；定制速率行按模拟器单位 mol/m³ 喂入——H2 假设，模拟器实际约定）。五个可定标机制的
  O3 中位比全部恰 1.000，批次通过。**明示：该验收只是场景烟雾测试 + 审计/轨迹一致性定标，
  不是机制验证。** H1（错单位对照：定制行喂 molec/cm³）在全部五份审计中比率爆至 1e16–1e21，
  如常排除。
- **H2 比率（逐字：中位 d[X]/dt / 中位审计净 / 中位比 aud:obs，molec cm⁻³ s⁻¹）**：
  racm_soa_vbs——O3 -6.762e+05 / -7.947e+05 / **1.000**；NO -5.398e+03 / -1.410e+03 / 0.318；
  NO2 -2.926e+04 / -5.554e+03 / 0.211；HO2 +8.832e+01 / -4.139e+05 / -20.238
  （julia/output/racm_soa_vbs/audit_calibrate.log）。racm_soa_vbs_het——O3 -6.762e+05 /
  -7.946e+05 / **1.000**；NO -5.398e+03 / -1.437e+03 / 0.314；NO2 -2.926e+04 / -5.559e+03 /
  0.211；HO2 +8.832e+01 / -4.140e+05 / -20.216（julia/output/racm_soa_vbs_het/
  audit_calibrate.log）。CRI 三件套见表——crimech O3 -3.079e+06 / -3.109e+06 / 1.000；
  NO 0.967–0.968、NO2 0.010、HO2 0.818–0.819；NO2 0.010 与此前已接受的 8bin 定标一致
  （既存行为，非新异常）；三份 CRI 审计无非 O3 行超 |比率|>5（最大 0.968）。
- **>5× 警告（仅记录在案，按批次口径不做修复）**：racm_soa_vbs HO2 = -20.238、
  racm_soa_vbs_het HO2 = -20.216（两行审计净 -4.14e5 量级 vs 轨迹 +88，符号翻转）。既定
  解读：快循环巨通量相消后、在端点平均浓度×冻结 298 K 重算下的残差——与 Batch2/3/4 的
  HO2/NOx 行同病，不做机制级断言。
- **cbm4 复跑失败根因（ARR2 双方言，确诊）**：WRF KPP 存在两个 ARR2 方言——stock
  `chem/KPP/kpp/kpp-2.1/util/UserRateLaws.f90:17` 为 `ARR2 = A0*EXP(B0/TEMP)`，而
  `WRF_conform/WRFUserRateLaws.f90:21` 为 `ARR2 = A0*EXP(-B0/TEMP)`。`wrf.py` 的
  `_extract_arr2`（`kpp_cantera_converter/parsers/rate_registry/wrf.py:69-71`）只实现了
  WRF_conform 约定（Ea=+B），但 `wrf-chem-kpp/.../mechanisms/cbm4/cbm4.eqn`（现馆藏
  `origin_mechanisms/wrf_chem_v4.8.0/cbm4/cbm4.eqn`）是 stock 方言
  撰写的：18 行 ARR2 带负 B（最重为 PAN 热解 `ARR2(9.4e16,-14000)`（cbm4.eqn:52）、N2O5
  -10897、PNA -10121、ROR -8000、NO+O3 -1370 等），全部以负 Ea 落进
  `julia/mechanisms/cbm4.yaml`（现 `mechanisms/cbm4.yaml`；已核对恰 18 行负 Ea、最深 -14000），运行时算成
  exp(+|Ea|/T)（k 高达 ~4e26 s⁻¹），rodas5p 在 t=1.76 s 步长塌缩中止。`/tmp/cbm4_diag/`
  诊断（仅 /tmp，未触碰任何跟踪文件）：只翻转这 18 行 Ea 符号（翻前逐一核对 Ea==B）后，
  同一盒式脚本稳定积分到 48 h（求解 5.6 s）并写 states；但符号修正后的化学仍把 O3 消灭
  （9.851e+11 → 8.206e-15 @ 24 h）、HO2 积累到 6.75e+10——**cbm4 在 ARR2 符号修复之外
  还需转换器进一步工作才科学可用**。对照：RACM 族是 WRF_conform 方言，其负 B 行是真实的
  小负 Ea 速率（最深约 -3.2e3 K，已核对），且由 racm_soa_vbs 终版的物理轨迹（HO ~7.5e6
  molec/cm³，见下）实证。**后续旗标**：cb05/radm2/crimech 亦带负 Ea 行（已核对最深各为
  -2300 / -3180 / -6830.6 K），方言归属未在本任务内判定；重转 cbm4 前应先在 wrf.py 落地
  逐族（或逐机制）ARR2 方言检测。
- **racm_soa_vbs 终版盒式读数（molec/cm³，初值 → 24 h → 48 h）**：O3 9.851e+11 → 1.945e+12
  → 1.763e+12（1e11–1e13 接受带内）；NO 1.231e+10 → 6.147e+08 → 4.078e+08；NO2 4.926e+10
  → 3.103e+09 → 1.901e+09；HO 0 → 7.663e+06 → 7.472e+06（RACM 氢氧自由基拼写为 HO）；
  HO2 0 → 7.745e+08 → 7.610e+08；HCHO 2.463e+10 → 2.522e+10 → 2.117e+10；H2O2 2.463e+10
  → 1.118e+11 → 1.316e+11；PAN 0 → 5.306e+09 → 2.523e+09；ISOP 全程数值零（-3.4e-10，
  无 ISOP 排放，预期）。racm_soa_vbs_het 轨迹与 racm_soa_vbs 逐列相对偏差至多 7.7e-6——
  非均相/氯块在无气溶胶场景输入、氯初值为零的清洁盒中贡献可忽略（预期而非缺陷，转换正确性
  由注册表单测覆盖）；氯通道 Pj_cl2/Pj_clno2/Pj_hocl 在 YAML 与光解表均在位、Pj_fmcl 的 J
  确认为 0.000000e+00（映射已记档）、k63 wrf-chem-act 行在位。
- **终版与 Batch4 计数差异**：终版 YAML 为 racm_soa_vbs 261 / racm_soa_vbs_het 285 反应
  （Batch4 首转为 259 / 282）——终版补入 k45/k57/k63（及仅 _het 有的 k268）注册所致；以
  提交的 YAML 为准（两机制均干净加载并跑通）。
- **本批已落地的转换器/注册表/审计器工作（提交号，均已核对在 main）**：① 收官三连转换提交
  racm_soa_vbs `1794ad8`、racm_soa_vbs_het `e8326df`、racm_soa_vbs_aqchem `879b419`（与
  racm_soa_vbs 字节孪生，cmp 零差）；② 光解通道大小写转换器侧归一 Pj_*（`dde4aac`）+
  cbm4/crimech/cri_mosaic_4bin_aq/cri_mosaic_8bin_aq 重转（`f7d859c`、`8252784`、`00519c6`、
  `fe5e4d6`）+ 括号行测试期望更新（`4f72575`）；③ racm_soa_vbs 族精确注册：k268 定 Fc Troe
  （`1712410`；仅存在于 _het）、k45 usr5 等价 EP2（`957b9c2`）、WrfChemAct 化学活化速率类
  （`ca55a66`）与 k57/k63 注册（`8133d1d`）。诚实点：化学活化实现的肢是 k0'/(1+Pr')·F(Pr')
  **无 ×M 因子**（源 Fortran 战胜早先草稿公式）；k268 指数为 (T/300)^-2 / (T/300)^-1
  （canonical low-b/high-b = -2/-1）。④ flux_audit.jl 增补 TroeFalloff + LindemannFalloff
  （+ 化学活化）求值分支（`5a8c4cc`），与运行时求值器核对相等——CRI 三件套定标由此补齐。
  ⑤ 再生的 photolysis_j.csv 保留三对大小写互异通道（Pj_O2/Pj_o2、Pj_PAN/Pj_pan、
  Pj_N2O5/Pj_n2o5）——是不同 WRF 机制里字面不同的名字，已在生成器记档。⑥
  cri_mosaic_8bin_aq 与 cri_mosaic_4bin_aq 在本 checkout 语义等同（YAML 字节相同，cmp
  零差）——名义 4/8 bin 之别在源里不存在。⑦ 宿主供给 k=0 占位行记档（场景输入，非缺陷）：
  rc_n2o5（radm2 N2O5 水解，RH 依赖闭式记录在出处）、rtdat_ae_so2（cb05_sorg_vbs_aq 的
  SO2→SULF，依赖气溶胶表面积）、t1_mozcart 的 usr_*_aer 摄取占位（Batch4）。
- **CRI 重转后既有轨迹的有效性（已核验）**：`8252784`/`00519c6`/`fe5e4d6` 各只改对应 YAML
  4 行——光解通道名 token（pj_ch2or→Pj_ch2or），系数与其余内容不动；三份 box_states.csv
  时间戳（17:41:40 / 17:42:31 / 17:51:28）均在重转（18:17）之前，但驱动器按 CSV 表头精确
  token 匹配，旧光解表带别名双列（96 行逐行字节相同），且 scripts/tuv_photolysis.py 把两种
  拼写映射到同一 TUV-x 反应——旧 token 消费的 J 值与新 token 完全相同，故既有轨迹对现行
  YAML 仍是有效证据；本批三份 CRI 定标即基于这些轨迹复算并通过。
- **运行口径与偏差**：配方值 --mem=8G（盒式）/ 4G（定标）在 node01 被外部作业占满内存
  （~242 G / 250 G 被占，仅 ~2.2 GB 可调度）时永远 PENDING（21:12 前驱尝试即如此夭折）——
  本批一律降为 `--mem=2G`（实测峰值 RSS 1.27–1.4 GiB，2G 足够），每个作业即刻起跑；除
  --mem 外全按配方（rodas5p、2 天、frozen；定标目标 O3,NO,NO2,HO2）。任一时刻队内仅本人
  一个 srun；外部作业（含另一项目的 bash 作业）一律未触碰；本批无转换、无 git 变更（收官
  docs 提交除外）。

### Batch6（2026-10-26）— cbm4 收官：ARR2 stock 方言 + 括号文档语义双修复

- **背景**：Batch3/5 的 cbm4 ✗（先崩溃、方言修复后 O3 仍灭绝）。本批连落两步修复，cbm4 达标，
  并顺带救活 CRI 三件套的硫化学（同因、不同表象）。
- **修复 1：ARR2 stock 方言检测 + 整文件 B 翻转**（预处理 `8b2cfe6`，重转 `f115d42`）：cbm4
  的 .kpp 虽声明 WRF_conform，但内容全按 stock `UserRateLaws.f90`（k=A·EXP(+B/T)）撰写——
  41 行 ARR2 中 18 行负 B（PAN −14000、N2O5 −10897、PNA −10121、ROR −8000），正 B 行同样
  stock（O 行 +1175、O3+NO −1370、HONO +806）。内容指纹：**B≤−2000 且 A≥1e6**（conform
  读法将得 k≥8e8 s⁻¹ 单分子，荒谬）；全 30 机制普查仅 cbm4.eqn 触发（crimech 的 −6830.6 行
  A=3.9e-41，radm2/cb05 负 B 行均为小 |B| 负温依赖 JPL 拟合）。整文件翻转后逐行对 JPL 验值：
  PAN 衰变 3.4e-4 s⁻¹ ✓、O3+NO 1.8e-14 ✓、HO+NO=HONO 6.7e-12 ✓。回归测试 3 个入
  test_wrf_preprocess.py。
- **修复 2：括号文档语义 A 量级防护**（预处理 `583f4d0`，重转 `737add0`）：方言修复后盒式可积
  （5.9 s，峰 1.40 GiB）但 O3 仍被灭绝（9.85e11 → 6.8e-8 @24h）。诊断链：flux_audit 排名
  **无 "O3 top PRODUCES" 段**（生成行通量为零）+ box_states.csv 的 AIR 列全程 0.0 → 根因是
  `O{+O2+M}=O3 : ARR2(1.4D+3, 1175)` 的挖掘合成 `+ 2 M`（→AIR）在无 M 物种的 cbm4 成悬空
  零浓度物种，O3 生成行死亡。**该行常数本身是折入 [O2][M] 的伪一级速率**：stock 读法
  1.4e3·exp(1175/298)=7.2e4 s⁻¹ ≈ 真实 6e-34·(300/T)^2.4·[O2][M]=7.7e4 s⁻¹（括号是文档）。
  防护：速率前导数值 A≤1e-25（JPL 三体 A 量级 1e-28..1e-34 cm⁶/molec²/s）才允许括号合成 M
  反应物；A 大者必为折入常数 → 文档括号。普查：挖掘现全仓 0 行触发（防御性保留小 A 路径）。
  `_rate_leading_A` 以"数字后单字母是 Fortran 指数记法"的负向后顾抹除标识符（`3.3D-31` 不被
  腰斩）。
- **同一防护救活 CRI 三件套 5 行硫化学**（crimech/cri_mosaic_4bin_aq/cri_mosaic_8bin_aq 各
  5 行）：`DMS + NO3 {+O2}` 实为 1.9e-13·exp(520/T)=1.2e-12 双分子（JPL ✓）、
  `CH3SCH2OO + CH3SCH2OO {+O2}` 1e-11 自反应、`CH3SO + NO2/O3 {+O2}`、`CH3SO3 {+H2O+O2}`
  1.36e14·exp(−11071/T)=9.2e-3 s⁻¹ 伪单分子水解——此前被加 M+0.21 折叠后慢 1e19–1e20 倍，
  DMS 化学实质死亡（盒式无 DMS 初始值故 O3 未受波及、未被发现）。
- **测试**：test_wrf_brace_annotated_rows.py 双 fixture 重写（cbm4 stock 场景含 PAN 指纹行 /
  CRI+cb05+真三体小 A 场景），test_wrf_preprocess.py 3 个 pin 更新为文档括号语义；全套 322 通过。
- **cbm4 盒式**（rodas5p、2 天、frozen、--mem=2G）：37 种/82 反，36 s 编译 / 6.3 s 积分。
  O3 **9.851e+11 → 1.283e+12（24 h，净增长）→ 8.073e+11（48 h，封闭盒 VOC/NOx 耗尽缓降）**；
  HO 7.6e6 / HO2 1.2e9 / PAN 4.8e8 / H2O2 3.2e11 全部健康。判 ✓。
- **cbm4 定标**（H2 生效，全程 48 h）：O3 比率 **1.000** ✓；NO 0.891 / NO2 1.007；HO2 111——
  近稳态小差值放大（HO2 产 2.264e7 vs 消 2.259e7，差 0.2%，与 CRI 的 NO2 0.010 同类，非缺陷）。
- **crimech 重转回归**（抽查代表 CRI 三件套；4bin/8bin 与其同源/字节孪生）：盒式 O3
  9.851e+11 → 1.650e+12（24h）→ 1.361e+12；定标 O3 1.000、NO 0.967、NO2 0.010、HO2 0.818
  ——与 Batch5 记录逐位一致，重转 YAML 复现已验证轨迹 ✓。三件套改动仅 5 行硫化学行，
  X_INIT 无 DMS（城市情景）故旧行为本就不受影响；回归跑确认之。
- **记档（非缺陷）**：cbm4.yaml 的三行 `+ M` 双侧行是 writer 的催化物种解法（CLAUDE.md 记载）：
  `NO3+NO2=NO+NO2`（NO2 双侧）→ `NO3 + M => NO + M` + efficiencies {NO2:1.0} + default
  0.0，语义 = k·[NO3]·[NO2] 精确等价；`ROR=…+0.02 ROR` 同理（ε(ROR)=1）。这也是 M→AIR 改名
  跳过 three-body 行的原因（cbm4 全文件无 AIR 属预期）。
- **本批提交**：`8b2cfe6`（方言检测+翻转）、`f115d42`（cbm4 重转）、`583f4d0`（A 量级防护）、
  `737add0`（cbm4+CRI 三件套重转）+ 本 docs 提交。
- **收官 8 机制烟雾盒**（Batch6，单 srun 顺序批，rodas5p、2 天、frozen、--mem=2G，全部
  exit 0；孪生/同族机制不单独定标，家族代表已定标）：

  | 机制 | O3 @24h → @48h（molec/cm³） | 备注 |
  | --- | --- | --- |
  | racmpm | 1.815e+12 → 1.559e+12 | racm 核心 |
  | racmsorg | 1.815e+12 → 1.559e+12 | 与 racmpm 逐位同轨迹 |
  | racmsorg_aqchem | 1.815e+12 → 1.559e+12 | **与 racmsorg 字节孪生**（新发现，cmp 零差；名义 aqchem 变体在本 checkout 与基版一致，与 cri 4/8bin 同类） |
  | racm_esrlsorg_aqchem | 1.785e+12 → 1.471e+12 | esrlsorg 家族 |
  | racm_soa_vbs_aqchem | 1.945e+12 → 1.763e+12 | = racm_soa_vbs 字节孪生（已定标 1.000） |
  | radm2sorg | 1.847e+12 → 1.728e+12 | radm2 家族（radm2 已定标） |
  | mozcart | 1.608e+12 → 1.356e+12 | mozart 家族（mozart 已定标） |
  | gocartracm | 1.815e+12 → 1.559e+12 | 与 racmpm 逐位同轨迹（racm 核心同源） |

  各盒 NO（3.6–6.1e8 @24h）、HO2（5.7–7.8e8 @24h）全部健康；家族内轨迹一致性是同核机制的
  预期行为。**至此 30/30 机制全部有烟雾盒记录**。

### Batch7（2026-10-27）— 30 机制 4 天日变化盒 + 原 6 冻结轨迹订正 + 日变化物种图

**数据一致性订正（先行）**：发现原 6 机制的磁盘冻结轨迹（2026-10-25 21:4x–21:5x）早于 X_INIT
物种名修复 `04035da`（10-26 14:35）：racm 曾把异戊二烯注入 `ISOP`（peroxy 加成产物）而非母体
`ISO`（依据 racm.spc/racm.eqn：`ISO+HO=ISOP`，ISO 才是参与 ISO+O3/ISO+NO3 的母体）；cbmz_bb
丢失 ETH/OLE/MeOH（应 C2H4/OLET+OLEI/CH3OH）；mozart 双子丢失 HCHO/BENZ（应 CH2O/BENZENE）；
saprc 丢失 ALK1/ALK2（应 C2H6/C3H8）。其余 24 机制均在修复后运行。本批用当前驱动器重跑原 6
冻结盒（注入逐项核验：racm ISO t0=2.002 ppb/ISOP=0、C2H4=0.501、CH2O=1.001、C2H6=5.006 ✓）。
订正后 30 机制冻结统计不变（O3@24h 41.8–82.7 ppb 中位 72.5，极值属 t1_mozcart/saprc 族）——
原 6 的偏差对 O3@24h 影响 ≤2 ppb，但 racm 异戊二烯化学路径自此正确。

**绘图列名修复**（`5ce37ac`）：RACM 族 11 机制的"ISOP"曲线此前画的是加成产物列；冻结 6/30
面板两脚本改为按族解析母体（RACM=ISO、CRI=C5H8、CBM/MOZART=ISOP、SAPRC=ISOPRENE、cb05 小写
isop）。

**日变化 J 表重生成**：`photolysis_j_diurnal.csv` 是 6 机制时代产物（40 列，含小写 pj_ch2or
笔误），cb05 双子缺 4 个氯通道（Pj_cl2/clno2/fmcl/hocl）首跑失败；以现行脚本重生成（96 h ×
42 通道，与冻结表同并集，夜间行全零已验证），双子补跑成功。

**30/30 日变化盒**（rodas5p、4 天、40°N/0°E、2026-07-01 起、TUV-x 逐时光解，单 srun 顺序批 +
双子补批，全部 exit 0）。跨机制结果（第 2 天窗口）：

| 指标 | 范围（30 机制） | 中位 |
| --- | --- | --- |
| O3 日峰 | 36.1–74.0 ppb | ~66 ppb |
| O3 @96h | 21.1–70.2 ppb | — |
| OH 日峰 | 4.3–17.2e6 | ~9.3e6 molec/cm³ |
| OH 夜谷 | 0.015–0.12e6 | — （昼夜对比 100–500×） |
| HO2 日峰 | 5.9–11.9e8 | ~8e8 molec/cm³ |
| ISOP @48h | 全部 0（2 ppb 初值两天内全耗尽） | — |

- 30 机制共享同一光解时钟：OH 突起时刻全部 07:30（采样格内一致）；夜间 O3 损耗仅
  0.09–0.61%（NO 耗尽后无滴定损耗，符合封闭盒物理）；NO 昼夜对比 >4 个量级。
- 孪生关系在日变化下复现：cbmz_bb≡cbmz_mosaic、radm2≡radm2sorg、racm≡racmpm≡racmsorg≡
  gocartracm≡racmsorg_aqchem、esrlsorg 对、soa_vbs 三连、CRI 三连、mozart≡mozcart、saprc 三连。
- 离群与冻结一致：t1_mozcart（O3 54.8→35.0 持续下降、OH 峰最高 17.2e6；usr_*_aer k=0 占位）
  与 cbm4（36.1→21.1；折算 O3 生成路径）；saprc 族 O3 日 2–日 4 持平 66.3→66.4（NOx 保持最
  高）。多数机制日 2→日 4 衰减 ~10%（封闭盒 VOC/NOx 耗尽）。

**图**：`scripts/plot_wrf_box_diurnal_species.py` 扩展为 30 机制版（3×3 物种面板、6 族
Okabe-Ito 配色 30 条 0.7pt α=0.55 曲线、pvlib 夜间阴影、族图例含成员数、按族异戊二烯列名、
大小写不敏感解析、CSV 读取缓存）；`figure_wrf_box_diurnal_species.{pdf,svg,png}` 三项 QA 全
PASS（对齐 strict 1.5pt / 字号 ≥5pt 零违例 / 碰撞 0 fail）。冻结两图（6 面板、30 面板）随订正
数据重新生成，QA 同全 PASS。

**运维记录**：队列两次堵塞（外来 32 核 bash 3005 优先级锁 + AllocMem 249.7/250 GB 内存锁），
经用户授权取消 3005/2962/3007 后放行；对方工作流已自行重新提交（3017/3018），未再触碰。

### Batch8（2026-10-27）— 反应 id / AIR 解引用三体载体 / 移项审计收官

**本批决策**（用户两轮 grill 确认）：反应 `id: R<NNN>`（源 `.eqn` 标签，多通道 `-a`/`-b`，
`note` 存归一化标签，仅 WRF；无标签机制顺次编号）；`:kinetic` 模式永久化 + writer
`--no-species-thermo` 旗标（默认仍发热力学；30 个 YAML 以无热力学口径生成）；交叉表
`julia/species_crosswalk.csv` 以概念键（O3/OH/HO2/NO/NO2/ISOP）索引，**不**改名物种
（cb05 族保持小写）；**AIR 物种整体删除**，载体集 N2/O2/H2O 进入每个 YAML（X_INIT
0.779/0.209/0.012）；载体行→真实 O2/N2 质量作用、浴行→原生 three-body
（+M 双侧、eff {N2:1,O2:1,H2O:1} 默认 0）；不做组分推断；允许重冻结（30 盒 + 双图重出）；
**移项审计门：任一机制 O3/OH/HO2 偏移 >5% 须归因后方可提交**。

**转换器改动**（代码+测试）：`wrf_preprocess.py` 增 `_deref_air`（载体行 `M{=O2}`/
`M {O2+air}`/裸 M+0.21 折叠→真实质量作用；折叠显式时与 WRF 积分器精确一致，须从标准
分数恢复时为预登记 ~0.2–0.5% 快类）、产物注记回收载体（`M{2O2}`→2 O2、`0.21 M`→O2、
`H2O +0.21M`→H2O+O2）、无主裸 M 汇→PROD、惰性自反应行整行删除、`_fix_cm_quadratic_m`
为深度 0 C_M 幂合成 `+ M` 反应物、分号黏连标签重缓冲（saprc99 `{236}`）；`transformer.py`
末端发 id/note 并把剩余浴-M Arrhenius 行提升为原生 three-body、M 移出物种表；
`writer.py` 增 `--no-species-thermo` 与催化物确定性选取（按方程自身反应物序取首个，
修复 mozart_mosaic VBS 双催化行跨进程 set 序随机）；新增测试
`test_wrf_air_deref.py`/`test_wrf_reaction_ids.py`/`test_writer_catalyst_determinism.py`/
`test_writer_no_species_thermo.py` 及括号注记/方言行扩展，套件 **399 passed**。

**5 个迟到修复**：① saprc99 分号黏连标签（丢则其后顺次 id 全体错位）；② 括号挖掘防护
（单词 Arrhenius 行 termolecular 尺度 A≤1e-25 不折叠空气）；③ 催化物确定性；④
`--no-species-thermo`；⑤ **`#EQUATIONS {}` 空括号吞噬**——COMMENT 规则首字符 `[^{]`
吃掉 `#EQUATIONS {}` 自身的 `}`，惰性匹配直奔下一个 `}`：标签改写为 `<NNN:JNN>` 后
恰是 56 行尾的 `{fixed H2 ...}`，**11 个 racm 族机制整段光解块 R001–R056 被吞（240→182
反，零光解仍"跑通"）**。预治理 `_DIRECTIVE_EMPTY_BRACE` 剥空括号修复（TDD 2 测），
11 个 YAML 重生成、22 盒重跑全 exit 0。教训入库：逐机制反应数与源文件核对——
"loader 可载 + 有 id"检不出吞噬。

**30 YAML 重生成与验证**：全 30 以当前代码字节级可复现（对照副本逐一 sha 相同）；QC 全
30 CLEAN（无 AIR/M 物种、载体三兄弟在位、每反应有 id、falloff 感知装载安全）；交叉表
重生成字节不变（516 行）。

**移项审计（门通过）**：`scripts/audit_batch8_shift.py` 对 Batch7 基线（HEAD 工作树副本）
比较 frozen@24h 与 diurnal@96h 五概念，**89/300 超 ±5% 门，全部归因**：

| 类 | 数量 | 归因 |
| --- | --- | --- |
| A | 65（28 机制，+2~7%） | **旧基线浴浓度双计**：装载器 `_meff` 对 WRF 压强参数速率取 α=1 全物种和；旧物种表 AIR+O2+H2O 并存 → 浴 = 49.9352 mol/m³ = **1.2210× 真实空气数密度**（29/30 机制一致）；新载体集 Σ=40.8970 恰等于 WRF 主机传入 C_M 的 cair。受影响行（每机制 13 个 wrf-troe-fc + ep3/ep2 等）参数两代相同、仅浴值变。mozart 深挖：行/载体均等价，CO+OH（ep3 M 线性项）旧浴下汇快 +8.4% ⇒ 新 OH +5~8%，方向一致；cbm4 无压强依赖行 → 比恰 1.000 的阴性对照。偏移为系统性纠偏，非回归 |
| B | 若干（已抑制） | 夜端点 NO 轨迹噪声：NO 落至 1e-27~1e-24 mol/m³（≈1e-10~1e-7 cm⁻³，零附近正负振荡），比值 159×/0.004/inf 均除零噪声；审计脚本加 trace 守卫（<1e5 cm⁻³ 不标记） |
| C | 16（esrlsorg 双子） | 已提交 Batch7 YAML 系陈旧副本（2026-10-24 生成，早于 k45/k57 注册项）：缺 `CO+HO=>HO2+CO2`（k57）与 `HO+HNO3=>NO3+H2O`（k45）两行——OH 0.734 / NO2 1.867 比值与缺行逐一吻合；Batch8 重生成恢复化学，属纠正非回归 |
| D | 8（t1_mozcart） | 旧 YAML `O1D+M=>O+M` eff={N2:1.0} 而旧 X_INIT 无 N2 → **[N2]≡0 整程**（CSV 无 n2 列 = 消去常量铁证）→ N2 猝灭死、旧 OH 虚高 2×、旧 O3 午后不升反降；载体初始化纠正的潜在基线缺陷 |

**复跑与图**：30 frozen + 30 diurnal + racm 族 22 重跑全 exit 0；racm 族 11 盒健康
（O3 75–81 ppb@24h、HO 8–9e6、HO2 8e8，回 Batch7 带）。双图（30 面板冻结图 + 3×3
日变化物种图）随重跑数据重生成，QA 全 PASS（对齐 strict 1.5pt / 碰撞 0 fail 0 warn）。
`julia/output/` 维持不跟踪（73eb0af 口径，图与轨迹仅在明确要求时提交）。

**负 Ea 旗标关闭（Batch8 补遗，2026-10-27）**：§7 旗标② 完成普查与锚定。负 Ea 行
**遍布全部 30 机制**（每机制 23–185 行，非三家特例；`scripts/census_negative_ea.py`
输出对照表），源文件只有两种写法：`ARR2/ARR3(A, -B)`（WRF 方言 k = A·exp(−B/T)）与
内联 `EXP(+B/T)`（写法本身无方言歧义）。五个锚点逐一核到官方文献：radm2 的
HO2+HO2+H2O 两通道 = IUPAC 推荐式（exp(2800/T)、[M]·exp(3180/T)）；cb05 R81
HCO3+HO2 = CB05 文档 5.6e-15·exp(2300/T)；cb05 R91 C2O3+HO2 = 4.3e-13·exp(1040/T)；
radm2 HO2+ACO3 = RADM2 原文（Stockwell 1990）；crimech SO3+2H2O 的 −6830.6 源行
自带 `{Jayne et al (1997) rate}` 引用。**反证**：若按 stock 方言读成 exp(−B/T)，
全部与官方文档矛盾；按 WRF 方言读则逐字一致 → 文件确为 WRF 方言、负 B 刻意（与
cbm4 的"正 Ea 大 A"整族翻转形态相反）。物理解释：自由基复合/缔合（HO2+HO2、
RO2+HO2、SO3+水二聚体）经预平衡复合物，低温下更稳定 → 负表观活化能是 IUPAC/JPL
标准形态。计数差异均有归因：cbm4 = Batch6 方言翻转的正当产物；racm 族 src>yaml =
`#INLINE F90_RATES` Fortran 函数体计入；cbmz = INLINE 内嵌 k 函数；TROE/FALL 族
负参数由 `test_wrf_rate_registry.py` 数值测试钉住。防回归：
`tests/test_wrf_negative_ea_anchors.py` 钉 4 锚点（含 1 个正 Ea 兄弟行哨兵）。

**平滑 J 修正（Batch8 补遗，2026-10-27 晚）**：Batch8 收官审图发现日变化轨迹存在
**每小时一跳的阶梯**（NO/NO2 最重）。根因：TUV-x 光解表逐小时给值，驱动器对其做
零阶保持（整小时沿用整点值）——光稳态物种（NO/NO2 随 J 秒级响应）在整点处齐跳；
单盒核证 racm 修复前 17/17 跳变全部对齐整点（黎明 +4.1 dec、黄昏 −3.7 dec 一步），
O3 因属积分量仅 0.007 dec。修复三件套：

1. **驱动器连续强迫**（`julia/wrf_box.jl` diurnal 分支）：J 改为表节点间线性插值，
   60 s DiscreteCallback 网格刷新（分钟级折点对 600 s saveat 不可见）；diurnal
   saveat 1800→600 s。frozen 分支不动（恒 J 无阶梯可谈）。
2. **审计器同步**（`julia/flux_audit.jl`）：`j_at` 改同款线性插值，保证通量审计
   与驱动器看到同一个 J。
3. **绘图去锯齿**（`scripts/plot_wrf_box_diurnal_species.py`）：夜间地板由 NaN 遮罩
   改**裁剪**（曲线沿地板连通，不再断线）；log10 空间居中滑动平均 k=3（600 s
   saveat 下 30 min 窗，仅磨掉采样角点，真实梯度跨多样本藏不进去）。

**30 盒日变化全量重跑**（srun 并行 ×6，30/30 exit 0 零失败）后跨机制跳变审计
（|Δlog10|>0.5，577 样本/盒）：**NO2 与 O3 在全部 30 机制 0 跳变**（cbm4 的 NO2
11 个原始跳变全部在绘图地板 1e-2 之下，被裁剪拉平）；NO 残余跳变仅两类真实物理
转变——黎明点火墙（NO 自夜间数值零于分钟尺度重建光稳态，4.17/28.17/52.17/76.17 h
族）与黄昏坍缩（20/44/68/92 h 族）+ 首 0.5 h spinup 弛豫；nmhc9 夜间另有地板下
数值闪烁，裁剪后渲染为连通平线。图重生成，QA 全 PASS（对齐 strict 1.5pt /
碰撞 0 fail 0 warn）。`julia/output/` 维持不跟踪。

**线性坐标伴随图（2026-10-27 晚）**：应"不能只有对数坐标"的要求，同一脚本加
`--linear` 变体（`figure_wrf_box_diurnal_species_linear.*`）：y 轴普通线性、跳过
地板裁剪与 log 平滑（两者皆 log 渲染专用装置）、负下冲裁 0。两图互补——log 展示
动态范围（夜间坍缩可读），linear 展示绝对量级与族间振幅差。matplotlib 线性轴的
ScalarFormatter 量级偏移（1e12）默认置于轴顶左——恰压面板字母，碰撞审计 8 fail；
修复：偏移移轴顶右（x 为 axes fraction，逐帧重绘保留）+ useMathText。QA 全 PASS。
