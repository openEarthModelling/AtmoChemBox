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
  State_Het%xArea/xRadi,取 Julia 导出的 timeline 列,即 Julia 侧 GeosKMT
  所读的同一 xArea/xRadi(common.jl:204)——是角色顶替而非
  fullChem_SetStateHet 的拷贝::188 把干 AeroArea 拷入 xArea,湿
  WetAeroArea 的拷贝在 :191 落到 H%wetArea,只有 xRadi 半边(:189)
  是同一成员);
  `Ars_L1k`/`kIIR1Ltd` 显式 USE 自 rateLawUtilFuncs。
- **H2(KPP FIXED 物种)**:gckpp NFIX=3(H2/N2/O2,ind 360-362)从不
  积分,KPP 盒子按 IC join 保持 H2=0;转换后的 YAML 机制积分它(光化学
  产生累积到 ~1.4e11 molec/cm³)—— gas delta 表置顶的 H2 ratio 0 即此
  结构性差异(N2/O2 两侧同为常数缓冲,不受影响)。

## 工具链版本(宿主实测)

bison 3.8.2 / flex 2.6.4 / gfortran 12.2.0(Debian 12.2.0-14deb12u1)/
KPP dist tag `v3.5.0`(`PINNED_KPP_TAG`;上游 tag 无 `v` 前缀,URL 由
常量去 `v` 派生);生成码 13 文件逐文件 md5 门控(表内嵌
`build_phase1.sh`),首代 census NSPEC=362 / NREACT=1067。
