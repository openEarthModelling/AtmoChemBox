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
- `gen` 只有编译,不走 Slurm;后续 `gas|het|figs|all` 子命令为本任务占位
  (调用即报"未实现"),盒子运行届时走 `srun -c 1 --mem=2G`;
- 生成/缓存目录 `kpp_dist/` `gckpp_1480/` `gen/` `build_phase1/` 均在
  `.gitignore`,KPP dist 与生成码永不进 git。

离线结构测试:`tests/test_kpp_reference_box.py`(不触网、不 srun)。
