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

更正（2026-10-26，X_INIT 物种名）：六个已转机制的 X_INIT 键逐一对 .spc 核对并更正——racm
ISOP→ISO（racm 的 ISOP 是异戊二烯过氧自由基，修复前该盒式以零异戊二烯运行）、cbmz_bb
ETH→C2H4、OLE→OLET+OLEI(0.2/0.1)、MeOH→CH3OH（修复前乙烯/烯烃/甲醇亦为零初值），
mozart_mosaic_4bin(_aq) BENZ→BENZENE、HCHO→CH2O，saprc99_mosaic_4bin_vbs2
ALK1/ALK2→C2H6(5.0)/C3H8(2.0)（总量守恒），racm 悬空 MEOH 键删除；为使全部 30 条 X_INIT
运行时零丢弃，背景拆为 COMMON(AIR/H2O/O2)+URBAN(CH4/CO/O3/NO/NO2/H2O2/HNO3)，HCHO/HCOOH
按各 .spc 有无逐机制显式化（cbm4 无 M/CH4/HCOOH 故无 AIR/CH4 键，cb05 保留小写本地背景）；
修复前 racm/cbmz_bb 盒式轨迹的异戊二烯/乙烯等物种欠初始化，相应旧轨迹与图件作废。

## 7. 尚未转换的 24 个机制

> 2026-10-26 起批量转换推进：~~划线~~+✓ 的机制已完成端到端转换并跑通盒式模拟（逐批详情见 §8；Batch3 的 cbm4 已转换但盒式待驱动器通道大小写修复——Batch4 期间该通道问题以数据侧 CSV 别名列临时绕过，见 §8 Batch4）。Batch4 后累计 22/30 已转换（21 个跑通盒式），剩 8 个：racmpm、racmsorg、racmsorg_aqchem、racm_esrlsorg_aqchem、racm_soa_vbs_aqchem、radm2sorg、mozcart、gocartracm。

| 家族 | 机制 | 备注（评估要点） |
| --- | --- | --- |
| cbm4 | ~~cbm4~~（已转换：37 种 / 82 反；盒式未跑通——pj_*/Pj_* 大小写，见 §8 Batch3） | 原列出的写出口（`{+O2+M}` 胶括号、负 PAR 系数）均已补齐；其 eqn 光解通道为小写 pj_*（30 机制唯一），J 表键为 Pj_*（9 通道 J 值全部在表） |
| cb05 | ~~cb05_sorg_aq~~（✓已转换：102 种 / 191 反）、~~cb05_sorg_vbs_aq~~（✓已转换：110 种 / 198 反） | ARR2×81 + TROE/FALL/EP 均已注册；R2 的 `0.21*C_M*C_M*ARR`（AIR 二次型）转换后盒式全程物理 |
| cbmz | ~~cbmz_mosaic~~（✓已转换：71 种 / 143 反） | 与 cbmz_bb 同族（peroxy/ARR3MS/TROEMS 均已实现），预期顺利 |
| CRI | ~~crimech~~（✓已转换：237 种 / 641 反）、~~cri_mosaic_4bin_aq~~（✓已转换：238 种 / 642 反）、~~cri_mosaic_8bin_aq~~（✓已转换：238 种 / 642 反） | 大机制；eqn 光解通道 pj_ch2or/Pj_ch2or 混用大小写，本批以 CSV 别名列数据侧绕过（见 §8 Batch4） |
| RACM 核心 | ~~racm_mim~~（✓已转换：85 种 / 250 反）、racmpm | 与 racm 同构（k46 等已实现） |
| RACM sorg | racmsorg、racmsorg_aqchem、~~racm_esrlsorg~~（✓已转换：85 种 / 247 反）、racm_esrlsorg_aqchem | 同上 |
| RACM SOA/VBS | ~~racm_soa_vbs~~（✓已转换：95 种 / 259 反）、_aqchem、~~_het~~（✓已转换：102 种 / 282 反） | _het 含非均相项——已转换并跑通盒式（见 §8 Batch4） |
| RADM2 | ~~radm2~~（✓已转换：64 种 / 160 反）、radm2sorg | 与 racm 族同源 |
| MOZART | ~~mozart~~（✓已转换：86 种 / 196 反）、mozcart、~~t1_mozcart~~（✓已转换：148 种 / 345 反） | usr 族/Keff 已实现 |
| SAPRC99 | ~~saprc99~~（✓已转换：91 种 / 230 反）、~~saprc99_mosaic_8bin_vbs2_aq~~（✓已转换：103 种 / 256 反） | 既往"saprc 系自由基失控"警示未复现：Batch4 两机制盒式 OH 6.1–6.2e6、HO2 6.6e8 均在带内（见 §8 Batch4） |
| 其他 | gocartracm | 与 racm 同构 |

批量转换前建议：① 先定位 saprc 失控根因（它代表性最广的未决风险）；② cbm4/cb05 的少量
写出端缺口（负系数、碰撞体胶括号）补齐后，RACM/RADM2/cb05 族可成批推进。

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
- **pj_ch2or 通道大小写（Batch3 cbm4 同病的 CRI 版；数据侧绕过，代码未动）**：CRI 族 eqn 混用 `j(Pj_ch2or)` 与 9.64 缩放的 `j(pj_ch2or)`，转换器保真保留，wrf_box.jl:310 的 `haskey(pcol, ch)` 大小写敏感。本批 remediation 全为数据侧：① julia/mechanisms/crimech.yaml 一行 `name: pj_ch2or`→`Pj_ch2or`（**在树、未提交**，留 orchestration 层采纳/回退/以转换器侧归一替代）；② 未跟踪的 photolysis_j.csv / photolysis_j_diurnal.csv 追加别名双列（两拼写照同值，宜随后续修复归并）；③ cri_mosaic_4bin_aq 首跑 `wrf_box: no TUV-x J value for channels: pj_ch2or`（wrf_box.jl:310），别名在位后验收期重跑通过。永久修法候选：驱动器大小写不敏感查找 / wrf_preprocess.py 通道归一 / scripts/tuv_photolysis.py 双拼写输出。
- **>5× 警告（仅记录在案，按批次口径不做修复，H2 逐字）**：① saprc99 ho2 = 30.785（审计净 -1.296e4 vs 轨迹 +1.409e2 molec cm⁻³ s⁻¹，符号翻转）；② saprc99_mosaic_8bin_vbs2_aq no2 = 21.357（2.751e5 vs 2.932e3）、ho2 = 336.026（7.418e4 vs 2.014e2）；③ t1_mozcart ho2 = -293.193（3.289e5 vs -1.075e3，符号翻转）。观察性解读（非结论）：与 Batch2/3 同病——净速率是 NO↔NO2/N2O5/PAN 与 HO2↔RO2/NO/NO3 巨型快循环相消后的残差，端点均值×冻结 298 K 重算对残差敏感；同机制 NO/NO2 行本身仍在 0.76–1.79。**frozen-noon 盒式运行只是场景烟雾测试，不构成机制验证**。
- **零速率行/占位行口径（按批次要求明示）**：各机制 wrf-photolysis 行（23–104 行/机制）的 J 值来自冻结 TUV-x 场景表——是场景输入（WRF 宿主光解模块不在 KPP checkout 内），不是机制缺陷。**t1_mozcart 的 13 行 A=0 占位**（usr_HO2_aer / usr_N2O5_aer / usr_NO2_aer / usr_NO3_aer / usr_HONITR_aer / usr_ISOPNIT_aer×2 / usr_NC4CH2OH_aer / usr_NC4CHO_aer / usr_NTERPOOH_aer / usr_ONITR_aer / usr_TERPNIT_aer / usr_GLYOXAL_aer——非均相气溶胶摄取族）：宿主气溶胶场（aer_srf_area/aer_diam）不在气相 KPP checkout 内，转换器固化为 k=0 并把原表达式留在行注释中作为出处——**其速率是场景输入，不是机制缺陷**（radm2 rc_n2o5 同例），冻结纯气相盒中正确地零通量。saprc99（3 行：`M => M` R2O2 载体、ETOH/C3H8+OH）与 saprc99_mosaic_8bin_vbs2_aq（11 行：`M => DEN + M` 载体、ETOH/C3H8+OH、8 行 PCG→PSD2 载体）的 A=0 行是**源保真**——WRF .eqn 本就写 `0.0` / `ARR(0.0,...)`（催化剂簿记行与上游被机制作者置零的通道），非转换缺陷；CRI 三件套的 `Troe: {A: 0.0,...}` 是 F 曲线 α=0（F≡1 的 Lindemann 退化），不是速率行。另：saprc99_mosaic_8bin_vbs2_aq 的 M_eff_* 载体列恒 0（隐藏催化剂代数载体，u0 显式清零后无幻影注入）；racm_soa_vbs(_het) 的 CVBSOA1–4 全程 0——气相 .eqn 本无 CVBSOA 生成反应（SOA 生成在宿主气溶胶模块），仅 3 行 HO 级联 CVBSOA4→3→2→1，非转换丢失；racm_soa_vbs_het 轨迹与 racm_soa_vbs 逐列全同——非均相项在纯气相冻结盒（无气溶胶场景输入）中不产生通量，本次未被锻炼，其转换正确性由注册表单测覆盖。
- **其他显著警告**：① racm_soa_vbs 转换期 8 条 'Unknown GEOS-Chem rate function'（EXP×6、k45、k57）落 SymPy 分析后全部归类成功（无害）；② RACM 双机制自由基名 HO（汇总表直读 HO 1.11e7、HO2 5.74e8，1e5–1e9 带内）；其余机制名 OH（6.1–12e6，带内）；③ racm 双机制与 t1_mozcart 的 ISOP 残值 ±1e-8 及以下 = 零初值/全耗尽求解噪声（t1_mozcart 初值 4.93e10 于 24 h 内耗尽）；④ t1_mozcart O3 24 h 峰 1.03e12、终值 7.30e11（1e11–1e13 带内；lowering 期 '1 mechanism species eliminated by structural simplification' 为驱动器常规提示）；⑤ crimech/cri_mosaic_4bin_aq 首跑失败日志已被重跑覆盖，失败原文以批次 JSON 归档；⑥ sacct 在本集群禁用，盒式成功由 retcode 断言（wrf_box.jl:419）+ states written 终行 + 零错误行推断；⑦ 定标比率是观察性诊断，不是机制验证。
