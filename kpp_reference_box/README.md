# KPP 参考盒子(Phase-0 冒烟)

以钉版方式引入官方 KPP-Standalone 盒子(GEOS-Chem fullchem 14.5.0 gckpp 代码),
做 Phase-0 工具链冒烟。**定位:只验 gfortran 工具链 + 盒子运行语义,不验机制、
不验转换**——KPP-Standalone 是单步回放模式 driver,直接读样例归档的 RCONST,
只走一遍求解器,速率律本身不被检验(审计"转换"须等 Phase-1 自算模式)。
上游调研与证据表:`docs/kpp_reference_box_survey.md`。

## 用法

```bash
# 首次运行需联网下载 gckpp(本机直连 GitHub 受限,先设代理):
export https_proxy=http://127.0.0.1:7892 http_proxy=http://127.0.0.1:7892
bash kpp_reference_box/build_and_smoke.sh

# gckpp 已缓存后重跑,全程离线:
bash kpp_reference_box/build_and_smoke.sh
```

- 期望末行 `SMOKE PASS (356 species, no warnings)`;
- 盒子运行经 `srun -c 1 --mem=2G`(集群规矩,秒级单步也走 Slurm;编译属普通编译直跑);
- 脚本幂等:fetch gckpp(缓存 13/13 md5 命中则跳过下载)→ 组装 `build/` →
  `make` → srun 跑 Beijing 样例 → 断言(退出码 0 / "KPP Standalone Output" 头 /
  恰好 356 物种 CSV 行 / stdout 无 "Warning:")。

## 目录与溯源

git 内(vendored 自上游
`KineticPreProcessor/KPP-Standalone@858cf1cb91b97aa72027cfb443e1341f4fd866e9`,
分支 kpp-standalone,2026-05-29;字节原样,含上游 Makefile):

| 文件 | md5 |
|---|---|
| `driver/kpp_standalone.F90` | `fa7942d759daefbde4918de583911a4d` |
| `driver/kpp_standalone_init.F90` | `56bb3cb556e0f7785131ebe01e0697c2` |
| `driver/Makefile` | `84299f337d23715f7615be069169cab0` |
| `samples/Beijing_L1_20190701_0040.txt` | `15e1330e0309b92949d1f033d11d023d` |

git 外(`.gitignore` 六模式 `/build/` `/gckpp/` `/output/` `*.o` `*.mod` `*.exe`):

- `gckpp/` — 上游同一 commit 预生成的 13 个 `gckpp_*.F90`(KPP 3.3.0 产物),
  按需从 `codeload.github.com/KineticPreProcessor/KPP-Standalone/tar.gz/@858cf1cb…`
  下载缓存,逐文件 md5 门控(完整 17 项 md5 表内嵌于 `build_and_smoke.sh`)。
  GitHub tarball 打包字节不保证稳定,故不钉 tarball 级 md5,以逐文件 md5 为准;
- `build/` — 组装 + 编译现场:driver + samples + gckpp + 3 个速率/共享文件
  (`fullchem_RateLawFuncs.F90`、`rateLawUtilFuncs.F90`、`commonIncludeVars.H`,
  构建期从只读的 `origin_mechanisms/geoschem_14.5.0/` 拷入,不重复进 git),
  组装后逐文件 md5 复检防漂移;
- `output/` — 运行 stdout 与样例输出日志。

**与 origin_mechanisms 的一致性**:上游 @858cf1cb 机制文件与本仓 vendored
`origin_mechanisms/geoschem_14.5.0/` 的 9 个共享机制文件中 **8/9 md5 一致**,
唯一 DIFF `fullchem_SulfurChemFuncs.F90` **不参与编译**(Makefile 不编它)——
因此"我们的速率文件 + 上游 driver + 上游 gckpp"组装 = 上游自建,字节等价
(逐文件证据表见 survey §1.4)。

## Phase-1 预告

- 机制换 **14.8.0**(取自 `origin_mechanisms/geoschem_14.8.0/`;其
  `#MINVERSION 3.5.0`,届时引入 KPP 3.5.0 预处理器自生成 gckpp,同样只钉
  机制源、生成码不进 git);
- 长出 `gas_box/`:自算模式 driver(设 met + `PHOTOL` 后 `CALL Update_RCONST()`,
  多步盒子 + 逐行 k 审计),与 Julia ChemMechSim 交叉验证;
- 沿用本目录 `build/` 组装与 gckpp 下载缓存模式。

## Phase-1 用法 — `gen`(Task 1 已实现)

```bash
# 首次运行需联网下载 KPP dist(本机直连 GitHub 受限,先设代理):
export https_proxy=http://127.0.0.1:7892 http_proxy=http://127.0.0.1:7892
bash kpp_reference_box/build_phase1.sh gen

# dist tarball 已缓存后重跑,全程离线:
bash kpp_reference_box/build_phase1.sh gen
```

- 流程:`PINNED_KPP_TAG=v3.5.0` → 取
  `https://api.github.com/repos/KineticPreProcessor/KPP/tarball/3.5.0`
  (上游 tag 无 `v` 前缀,URL 由常量去 `v` 派生;GitHub tarball 字节不稳,
  不钉 tarball 级 md5)缓存到 `kpp_dist/kpp-3.5.0.tar.gz`(存在即跳过下载)
  → 解包 `src/ && make` 出 `bin/kpp` → staging `gen/` 自只读的
  `origin_mechanisms/geoschem_14.8.0/` 拷入 `fullchem.kpp`/`fullchem.eqn`/
  `atoms.kpp`(fullchem.eqn `#include atoms.kpp`;`#INLINE F90_GLOBAL` 引用的
  `commonIncludeVars.H` 是生成码的编译期依赖,生成时不需要)→ 以 **`gckpp.kpp`
  为根**运行 kpp(KPP 的模块名/文件名随根名,上游 KPP-Standalone 同款约定,
  直接用 fullchem.kpp 会生成 `MODULE fullchem_*`,下游 driver 无法消费)
  → 收集 `gckpp_*.F90` 到 `gckpp_1480/`,逐文件 md5 门控(首跑空表打印待固化,
  固化后硬校验;篡改生成文件会被重新生成自愈,篡改表内 md5 则 FAIL)
  → 打印 census;
- 期望末行 `GEN PASS (NSPEC=362, NREACT=1067, 13 gckpp files)`
  (首代 census 记录值,非断言;Task 2 组装编译用);
- `gen` 只有编译,不走 Slurm;`gas|het`(盒子运行,走 `srun -c 1 --mem=2G`)、
  `export`/`precompute` 与 `figs`(python3 绘图,不 srun)已在 Task 2-6 实现,
  见下文各段;
- 生成/缓存目录 `kpp_dist/` `gckpp_1480/` `gen/` `build_phase1/` 均在
  `.gitignore`,KPP dist 与生成码永不进 git。

离线结构测试:`tests/test_kpp_reference_box.py`(不触网、不 srun)。

## Phase-1 全流程用法(Task 6 收尾,全部子命令已实现)

```bash
# 首跑需联网下载 KPP dist(本机直连 GitHub 受限,先设代理):
export https_proxy=http://127.0.0.1:7892 http_proxy=http://127.0.0.1:7892

bash kpp_reference_box/build_phase1.sh gen         # Task 1:KPP 3.5.0 dist + gckpp(md5 门控)
bash kpp_reference_box/build_phase1.sh precompute  # Task 2:species_table/census/slot_j_60s
bash kpp_reference_box/build_phase1.sh export      # Task 3:het_box --export-scenario + IC join
bash kpp_reference_box/build_phase1.sh gas         # Task 4:gas 盒子(srun)
bash kpp_reference_box/build_phase1.sh het         # Task 5:het 盒子(srun)
bash kpp_reference_box/build_phase1.sh figs        # Task 6:对照图 + delta CSV(python3 直跑)
bash kpp_reference_box/build_phase1.sh all         # 以上全部按序
```

期望末行分别为 `GEN PASS` / `PRECOMPUTE PASS` / `EXPORT PASS` / `GAS RUN PASS` /
`HET RUN PASS` / `FIGS PASS`。盒子运行走 `srun --ntasks=1 -c 1 --mem=2G`
(集群规矩);`figs` 只跑 `python3 tools/plot_kpp_vs_chemmechsim.py`(两次:
对数轴 + `--linear` 孪生)——绘图/pytest 属普通分析工具,不 srun(仓库惯例)。

## 三份数据流(Phase-1 对照的输入)

1. **KPP 侧输出** `output/{gas_1480,het_1480}/box_states.csv`:577 数据行
   (t = 0..345600 s,600 s 步长)× 362 物种(KPP SPC_NAMES 序),值为
   molec/cm³(盒子驱动原生 CGS,**加载时不乘 NA**)。格式为 Fortran
   ES13.6:大写 `E` 指数 + 前导空格,且三位数指数时 Fortran 为塞进宽度会
   **丢掉 E**(`6.125815-106`,仅 C4HVP1/C4HVP2 的 1e-100 级尾部触达)——
   `kpp_states_for` 加载器(图脚本内)逐值按 float 解析并修复该形态;
   物种名与 Julia 侧仅大小写不同,join 双侧小写(Task-3 先例)。
2. **Julia 冻结参考**(只读,永不重跑/覆盖):gas 对
   `julia_runner/output/data/geoschem_fullchem_tuvx_1480/box_states_diurnal.csv`,
   het 对 `.../geoschem_fullchem_het_1480/box_states_diurnal_het.csv`;
   值为 mol/m³,加载时 ×NA = 6.02214076e17 折到 molec/cm³(复用模板
   `states_for`,不另起炉灶)。
3. **Task-3 导出**(`gen/scenario/` + `gen/*.csv`,KPP het 盒子的输入):
   `timeline.csv`(147 列 × 5761 行,60 s 网格,含 134 个 State_Het 列与
   `k_cld_1..6`/`k_mdl` 兜底列)、`ic_{gas,het}_kpp.csv`(与 Julia 参考同 IC)、
   `educt_pin_kpp.csv`(9 个 option-B educt 常数,tick 首 re-pin)。

**对照产物**(git 外):`julia_runner/output/figs/png/
figure_kpp_vs_chemmechsim_{gas,het}{,_linear}.png`(svg/pdf + 对齐 QA 在
`figs/artifacts/`)+ `figs/artifacts/figure_kpp_vs_chemmechsim_{gas,het}_delta.csv`
——列 `species,side,end_julia,end_kpp,ratio_kpp_julia`;`side` 由表头在场性
导出并与 `gen/census.json` 交叉核对(yaml_only 8:M/O3A/O3C/PROD/SALASO2/
SALASO3/SALCSO2/SALCSO3;kpp_only 7:LCH4/LCO/LOX/PCO/PH2O2/POX/PSO4);
both 行按 |log10 ratio| 降序(比值为 inf 或 KPP 恰 0 而 Julia>0 的行按
"无穷偏差"置顶;双侧同底 0/0 的行 ratio 留空沉底),单侧行列在最后
(只报在场一侧末值,ratio 留空)。
Phase-2 起(下节)het 对的数据源与产物改用 `het_1480_phase2` / `_phase2`
后缀,gas 对与列契约不变。

## Phase-1 偏差记录(对照结论,全程无阈值、无 pass/fail 门)

- **gas 对**(同 IC/met/slot-J 光解的完全独立两栈):4 天末态一致到
  ~1e-4 相对 —— O3 0.99992 / NO2 0.99985 / OH 1.00028 / CO 0.99991;
  残差部分来自 ATOL 底噪(ATOL×10 敏感性 max rel 9.6e-5)与 slot-J 表
  %.6e 精度地板(~5e-7 相对,Task-2 遗留记录)。
- **het 对**:O3 1.23× / HMS 0.32× / Br2 3e-4× / HCl 1165× / SO2 双侧
  耗尽 —— 已对照 origin Fortran 验证(非转录 bug),归因于两条设计记录的
  语义差异:
  1. **K_CLD/K_MDL 导出兜底**:KPP 盒子从 Julia 导出的 timeline 直接拷贝
     这两条链(冻结在 Julia 的轨迹上,ZOH),而 Julia 侧每 60 s tick 从
     自己的活状态刷新;
  2. **educt 语义**:KPP 保留 9 个 option-B educt 为真状态反应物(tick 内
     衰减、tick 首 re-pin 的零阶保持),Julia 为全时 prescribed 常数/活
     示踪(其 HCl/HBr 示踪近 0 而 KPP 钉 2.5e9/2.5e7 —— 卤素循环主导
     通道不同);叠加 KPP 积分器 ICNTRL(15)=5 对活 C 重算 RCONST
     (vs Julia 的 tick 参数刷新),快催化循环多日轨迹发散。
- **K_MT 转录溯源**:逐字转录自只读的
  `origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_SulfurChemFuncs.F90`
  K_MT 块(:220-303;SALAAL/SALCAL >0.1 门、bin 11/12 的 xArea/xRadi、
  γ 阶梯 0.11/0.07/0.5、K_MT(1)/(4) 的 O3>1e10 门 + /C(ind_O3) 折叠),
  唯一改写是数据源改道注释(State_Chm%WetAeroArea/AeroRadi →
  State_Het%xArea/xRadi,取 Julia 导出的 timeline 列,即 Julia 侧 GEOS_Chem_KMT
  所读的同一 xArea/xRadi(common.jl:204)——是角色顶替而非
  fullChem_SetStateHet 的拷贝::188 把干 AeroArea 拷入 xArea,湿
  WetAeroArea 的拷贝在 :191 落到 H%wetArea,只有 xRadi 半边(:189)
  是同一成员);
  `Ars_L1k`/`kIIR1Ltd` 显式 USE 自 rateLawUtilFuncs。
- **H2(KPP FIXED 物种)**:gckpp NFIX=3(H2/N2/O2,ind 360-362)从不
  积分,KPP 盒子按 IC join 保持 H2=0;转换后的 YAML 机制积分它(光化学
  产生累积到 ~1.4e11 molec/cm³)—— gas delta 表置顶的 H2 ratio 0 即此
  结构性差异(N2/O2 两侧同为常数缓冲,不受影响)。

## Phase-2:真 Fortran het 链逐 tick 驱动(2026-11-03,Task 6 收尾)

Phase-1 的 het 盒子把 K_CLD/K_MDL 当作 Julia 导出 timeline 的回放、9 个 option-B
educt 全钉;Phase-2(Task 4/5)把两者都换成真链:每 60 s tick 在盒子内跑真实的
GEOS-Chem Fortran het 链,educt 钉扎收窄到 6 个气溶胶储库。产物落位(Task-6
preflight 裁决):het 4 天重跑在 `output/het_1480_phase2/`(Phase-1 的回放运行
留在 `output/het_1480/`,盘上保留、已被取代),对照图与 delta CSV 用
`_phase2` 后缀;gas 对产物名不变。

### 每 tick 调用序(`gas_box/kpp_box_driver.F90` 的 `het_tick_fill`)

timeline 行 → met globals(temp/numden/h2o/relhum/suncos)→ **钉 6** 气溶胶
educt(**钉在 host_fill_tick 之前**——链的门读 Species%Conc,glue 的恒等映射把
C 的钉值带进 Species,先填后钉会给这个 tick 留一个陈旧 Species)→
`host_fill_tick`(glue:State_Met/State_Chm + Species%Conc 恒等 +
KHETI_SLA_1..11)→ `fullchem_ConvertAlkToEquiv` → `fullchem_SulfurAqChem`
(填 K_MT)→ `fullchem_SulfurCldChem`/SET_SO2(填 K_CLD/K_MDL)→
fupdateHOBr/HOCl=1 → `fullChem_SetStateHet`(拥有 State_Het)→ 非有限 K 守卫
→ slot-J → `Update_RCONST`(het 行活)→ `Integrate`(60 s)。初始化跑一次
`fullchem_InitSulfurChem`(否则 SET_SO2 的模块 id_H2O2/id_SO2 为 0,其
`< 0` 守卫不触发而越界读 Spc(0))。链序逐字对照 classic
`fullchem_mod.F90` 的 Set_Sulfur_Chem_Rates + SetStateHet 序列(:920-:989,
REMARKS :2800-:2805 定"硫速率在 SetStateHet 前"、:911-:916 定"格点值在
速率前")。

### 钉 6 / 释放 3

- **钉**(每 tick 首 re-pin,ZOH):SALAAL/SALCAL/SALACL/SALCCL/BrSALA/BrSALC
  —— GEOS-Chem 盒语义中外在于气体 ODE 的气溶胶/卤化物储库,Julia 参考以
  `HetScenario.educt_conc` 全时处方;
- **释放**(活状态):HCl/HBr/H2O(H2O 是 KPP VAR,ind 358 < NFIXST 360;
  timeline 的 h2o 列继续喂 gckpp 全局 H2O 速率符号,只去掉 C(ind_H2O) 钉);
  导出表仍带全部 9 行,驱动按 6 钉/3 释放两张名单分类,名单外行即中止;
- `ConvertAlkToEquiv` 只在 C 向量内换算当量,Species%Conc 保持换算前值
  (classic 一致:SET_SO2/SetStateHet 的 f_Alk 读未换算值);classic 在
  Integrate 后以 ConvertEquivToAlk 复原(:1382),盒子刻意不复原 —— 下一
  tick 的钉会复原,代价是输出行携带当量换算后的值。

### Phase-2 重跑(2026-11-03,均经 `build_phase1.sh` 门控重跑)

- **gas 4 天**:`GAS RUN PASS`(577 行、时间列逐位、0 NaN/Inf、362 列,
  wall 6 s);`output/gas_1480/box_states.csv` md5
  `a5c729bab22c9546e1e775264e527c1c` 复验不变 —— 气体路径零改动;
- **het 4 天(真链)**:`HET RUN PASS`(同族断言 + "educt pin table: 6"
  横幅,wall 15 s);t=0 SO2 种子 9.850929e+09 与 ic_het 一致(rel 1.1e-8,
  ES13.6 舍入);其余 4 个钉扎 educt 的步末 ZOH 漂移小(SALACL 3.6e-5、
  SALCCL 1.0e-4、BrSALC 8.7e-3、BrSALA 1.5e-2);
- **图 + delta**:`julia_runner/output/figs/png/
  figure_kpp_vs_chemmechsim_het_phase2{,_linear}.png`(svg/pdf + 对齐 QA 在
  `figs/artifacts/`,log 轴各配 `--linear` 孪生,仓库规矩)+
  `figs/artifacts/figure_kpp_vs_chemmechsim_het_phase2_delta.csv`
  (355 both + 8 yaml_only + 7 kpp_only 行);均 gitignore 内盘上产物。

### Phase-2 delta 表(已知偏离 + 4 天实测;发现,非失败,无阈值/门)

末态对照(molec/cm³,t = 96 h;完整表在 delta CSV):

| 物种 | Julia 末态 | KPP 末态 | KPP/Julia | 主归因 |
|---|---|---|---|---|
| O3 | 8.46e11 | 1.78e11 | 0.21 | 卤素爆发轨迹分歧(见下) |
| HMS | 1.17e5 | 27.6 | 2.4e-4 | K_CLD 三输入差(条 4) |
| SO4 | 5.56e9 | 9.84e9 | 1.77 | S(IV) 产物分配不同(条 2/4) |
| PSO4AQ | 1.26e9 | 4.14e7 | 3.3e-2 | 同上 |
| PSO4MP | 0 | 9.79e9 | inf | KaqHMS 链内推导 vs Julia 处方 0(条 2) |
| Br2 | 4.21e8 | 4.26e7 | 0.101 | 轨迹分歧(Phase-1 为 2.6e-4,收敛一个量级以上) |
| HCl | 2.13e6 | 5.62e9 | 2.6e3 | 释放后活演化,净增长(条 3) |
| HBr | 7.36e8 | 2.23e8 | 0.303 | 同上 |
| SO2 | 耗尽(-1.7e-20) | 耗尽(1.7e-6) | — | 9.85e9 种子双侧耗尽 |

已知偏离清单:

1. **fullchem_HetDropChem 未调用**:`SulfurCldChem` 的 `size_res` 出参被忽略
   —— 其 TRUE 分支会调 HetDropChem(Yuen 1996 硫酸盐云滴沉降,size-resolved),
   盒子永不走该路径,size_res 丢弃。
2. **K_MDL/KaqHMS 的 Julia 文档化偏离**:Julia `GEOS_Chem_CloudMDL` 取纯闭式,
   Fortran 在 SET_SO2 单体门内计算(t=0 fortran/julia 比值实测 0.5606,
   `tests/test_host_t0_parity.py` 报告无门);KaqHMS Julia 为 scenario 钉值
   (het 场景 0)而 Fortran 链在 SetHetState 的 AEROSOL 通道内推导(NO×0.7、
   AEROSOL H⁺,非 K_CLD(5) 的云孪生)—— 故 KPP 盒子的 HMS 通道活
   (PSO4MP 9.79e9 / LHMSMP 3.4e-4 / PHMSMP),Julia het 参考三者恒 0。
3. **K_MT/HBr 释放后的新差异**:HCl/HBr/H2O 释放为活状态后,K_MT 行与卤素
   循环改由活储库驱动:HCl 末 5.62e9(峰 5.71e9,净增自 SALACL/SALCCL 卤化物
   通道)vs Julia 活 HCl 示踪耗至 2.13e6;HBr 峰 1.20e10(42.8 h)后落
   2.23e8 vs Julia 末 7.36e8。
4. **K_CLD 三输入差**(T5 裁决 2026-11-03):H⁺ 链内 GET_HPLUS 离子平衡
   (实测 pH 3.04 → 1e-3 mol/L)vs Julia 处方 1e-4;过渡金属 0(无尘盒,
   DSTbin1-7/pFe 为数据库物种不入 KPP)vs 处方 MnII 1e-6/FeIII 5e-6;LWC
   链推导(aLiq·AIRDEN·1e-3/cldFr,实测 2.3698e-8)vs 处方 3.0e-7。timeline
   的 `k_cld_*` 列是 Julia 处方情景值,故行 1-5 设计性偏离(t=0 rel 实测
   0.882/0.996/1.000/0.999/0.890);行 6(SET_SO2 局部 KaqHMS2·FC/[SO2],
   不依赖 H⁺/LWC/金属)16 位匹配(rel 0.0)—— 接线/顺序/单位的硬钉。
5. **SALA/SALC f_Alk 酸支路在 conc 0**(T4 裁决 B):SALA/SALC 是 chain-only
   数据库物种(glue 把它们连同 NH3/NH4/pFe/DSTbin1-7 注册进 advected 集,
   使链的 id_* 查找与 SET_SO2 的未门控 Spc 读解析),盒子无种子、conc 恒 0,
   SetStateHet 的 f_Alk 酸支路在此状态下走 0。
6. **SALAAL/SALCAL 近总碱度消耗**(4 天实测;T4 600 s 冒烟曾见容差级负值):
   两储库每个 60 s 步内被消耗到 ~0 —— 末态 SALCAL 0.892(钉 1e9)、SALAAL
   0.0182(钉 4e8),≥9 个量级;前 ~10 h 有 60(SALCAL)/34(SALAAL)个负样本
   (最低 −1.57e2 / −1.54e0,均远低于 ATOL 6.02e5,符号不受求解器约束),
   之后回正;每 tick 的 re-pin 恢复储库,输出行捕捉的是步末耗竭态(且携带
   ConvertAlkToEquiv 当量换算)。

**轨迹形态**:前 24 h 两栈 O3 一致到 ~1%(t=6 h ratio 1.008、t=24 h
0.995);此后 KPP 的挥发性卤素储库(条 3)驱动更强的 Cl/Br 激活 —— BrO 峰
2.39e9(53.3 h)vs Julia 0.86e9,Cl2 峰 8.07e7(28.2 h)vs 2.78e6 —— 卤素
催化 O3 消耗把 KPP O3 在 55.5 h 压到 5.86e8(Julia 全程 ≥8.46e11),day 2
起两轨迹分岔放大(NO 末 1.8e9×、N2O5 5.1e8× 等极端 ratio 皆是该分岔的
下游,不是速率级分歧)。这与既记的"分岔放大 + 钉 6(非 9)"根因一致:
字节级轨迹不可达,rate 级对照(t=0 parity 门 + K_CLD(6)/KHETI_SLA 硬钉)
才是可达目标。

## 工具链版本(宿主实测)

bison 3.8.2 / flex 2.6.4 / gfortran 12.2.0(Debian 12.2.0-14deb12u1)/
KPP dist tag `v3.5.0`(`PINNED_KPP_TAG`;上游 tag 无 `v` 前缀,URL 由
常量去 `v` 派生);生成码 13 文件逐文件 md5 门控(表内嵌
`build_phase1.sh`),首代 census NSPEC=362 / NREACT=1067。
