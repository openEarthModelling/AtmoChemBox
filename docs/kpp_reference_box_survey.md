# KPP 参考盒子搭建路径调研(任务 b)

> 调研目的:为 Julia ChemMechSim vs 原生 KPP-Fortran 的交叉验证搭建一个**同源自建参考盒子**。
> 覆盖三个子问题:**机制依赖**、**rate-law funcs 链接方式**、**driver 写法**。
> 调研日期 2026-11-02;信息源:KPP/KPP-Standalone 源码(已下载到 `/tmp/kpp_survey/`)、
> GEOS-Chem 14.5.0 官方代码(GitHub API 拉取)、GEOS-Chem/KPP 官方文档、Lin et al. 2023(本地全文)。

---

## 0. 结论速览

1. **官方参考盒子已经存在,而且与我们同源**:`KineticPreProcessor/KPP-Standalone`
   (由 Lin et al. 2023 的 KPP-AR-boxmodel 演化改名而来;GCST 维护一份 fork
   `geos-chem/KPP-Standalone`,GEOS-Chem ≥14.5.1 已将其 vendored 进主仓 `KPP/standalone/`)。
   其 HEAD 携带的 fullchem 机制与我们 `origin_mechanisms/geoschem_14.5.0/` 的 vendored 快照
   **9 个共享文件中 8 个 md5 完全一致**(唯一 DIFF 是 `fullchem_SulfurChemFuncs.F90`,
   它跟踪 upstream main 更新版;gas 阶段根本不需要该文件)。见 §1.4 证据表。
2. **搭建 = 三步**:`kpp gckpp.kpp` 生成 → `make` 编译 → 跑 driver。编译期手写依赖只有
   两个 Fortran 模块:`rateLawUtilFuncs.F90` + `fullchem_RateLawFuncs.F90`;
   HetStateFuncs / SulfurChemFuncs / AutoReduceFuncs / stubs **全部不参与链接**(§1.3)。
3. **rate-law 链接的本质**:`.eqn` 的速率表达式本身就是 Fortran 调用
   (`O3 + NO = NO2 + O2 : GCARR_ac(3.00d-12, -1500.0d0);`),KPP 把它们逐行编进生成的
   `SUBROUTINE Update_RCONST(YIN)`;`#INLINE F90_RCONST_USE` 把
   `USE fullchem_RateLawFuncs` 拼进该子程序、`#INLINE F90_GLOBAL` 把
   `commonIncludeVars.H`(TEMP/H2O/NUMDEN/PHOTOL(200)/HetState TYPE…)拼进 gckpp_Global(§2)。
4. **驱动契约极简**:填 `C/ATOL/RTOL` → 设 `RCONST`(回放)或设 met+`PHOTOL` 后
   `CALL Update_RCONST()`(自算)→ `CALL Integrate(TIN,TOUT,ICNTRL,RCNTRL,ISTATUS,RSTATE,IERR)`。
   `ICNTRL(15)=-1`(GEOS-Chem 生产实践)= 步内速率冻结(ZOH),与本仓库 Julia het 层
   60 s 网格 refresh 设计**完全同构**(§2.4)。
5. **对我们的用途**:回放模式只检验求解器,不检验速率律;要审计"转换"本身必须用
   **自算模式**多步盒子(§3c)+ 一项**逐行 k 审计**(同一状态下 `RCONST(i)` vs Julia `k_i`,
   rel err —— 比轨迹更早定位问题行的最锐利探针)。落地分两阶段:Phase 0 冒烟
   (零生成,直接 make KPP-Standalone)→ Phase 1 gas freeze 盒子(§4)。

---

## 1. 机制依赖

### 1.1 输入侧文件清单(机制本体)

| 文件 | 角色 | gas 盒子需要? |
|---|---|---|
| `fullchem.kpp` | KPP 根文件(directives + #INLINE 拼接点) | ✅(我们自写变体) |
| `fullchem.eqn` | 物种 + 反应(速率表达式 = Fortran 调用) | ✅(用 `fullchem_gas.eqn`) |
| `rateLawUtilFuncs.F90` | 底层工具库:GCARR_*, Ars_L1k, kIIR1Ltd, CloudHet, SafeDiv/SafeExp…(USE gckpp_Global) | ✅ 必需 |
| `fullchem_RateLawFuncs.F90` | ~300 个 GC_* 速率函数(USE gckpp_Global/Parameters/Precision + rateLawUtilFuncs) | ✅ 必需 |
| `commonIncludeVars.H` | 共享状态:CON_R, MW/SR_MW(NSPEC), HENRY_K0/CR, INV_TEMP, SR_TEMP, TEMP_OVER_K300, K300_OVER_TEMP, NUMDEN, SUNCOS, **PHOTOL(200)**, H2O,以及 **TYPE HetState + State_Het 实例**(全部 THREADPRIVATE) | ✅ 必需(经 #INLINE 拼入) |
| `fullchem_HetStateFuncs.F90` | 填 State_Het 的 GEOS-Chem 侧代码(USE State_Chm_Mod/State_Met_Mod/Input_Opt_Mod…model-tied) | ❌ 不链接 |
| `fullchem_SulfurChemFuncs.F90` | K_CLD 云内硫化学(USE State_Chm/Met/Grid/Diag) | ❌ 不链接 |
| `fullchem_AutoReduceFuncs.F90` | 3D AR 诊断/选项辅助 | ❌ 不链接 |
| `stub_aciduptake_DustChemFuncs.F90` / `stub_Hg_HetStateFuncs.F90` | 其他机制编译桩(standalone 自带) | ❌ 不链接 |
| `atoms.kpp` | 原子定义(fullchem.kpp 不含它 → fullchem.eqn 内嵌原子声明;我们的 `fullchem_gas.kpp` 则 `#INCLUDE atoms.kpp`) | 仅 gas 变体需要 |

关键点:**HetState TYPE 定义在 `commonIncludeVars.H`**(随 #INLINE 进 gckpp_Global),
不在 HetStateFuncs 里 —— 所以 rateLawUtilFuncs 的 het 函数在 gas 盒子里照常编译链接,
只是运行时不会被调用(gas eqn 已剔除全部 het 行,实测 `grep -c "K_MT\|K_CLD" fullchem_gas.eqn` = 0)。

### 1.2 生成侧:gckpp_* 全家桶(KPP-Standalone 预生成,可直接用)

`gckpp_Precision / Parameters / Global / Rates / Function / JacobianSP / Jacobian /
LinearAlgebra / Util / Monitor / Initialize / Integrator / Model`
(+ 可选 `gckpp_Main`,fullchem.kpp 用 `#DRIVER none` 不生成)。
根名来自 `gckpp.kpp` symlink → `fullchem.kpp`(symlink 决定输出前缀 `gckpp_`)。

规模参数(生成自我们的同一份 eqn):

```
NSPEC = 356   NVAR = 353   NFIX = 3(H2, N2, O2 — FIX 物种,盒子内恒浓度)
NVARACT = 322 NREACT = 1058(945 gas + 113 het;945+113 = 1058 ✓)
PHOTOL(200)   实际用到的最大通道号 = 177
```

### 1.3 编译依赖链(KPP-Standalone 的 `Makefile`,gfortran `-cpp -O`)

```
gckpp_Precision.o → gckpp_Parameters.o → gckpp_Global.o
rateLawUtilFuncs.o            (USE gckpp_Global)
fullchem_RateLawFuncs.o       (← rateLawUtilFuncs.o)
gckpp_Rates.o                 (← GENOBJ + fullchem_RateLawFuncs.o   ★链接销钉)
gckpp_Initialize/Function/JacobianSP/Jacobian/LinearAlgebra/Util/Model.o
gckpp_Integrator.o            (← 上述全部)
kpp_standalone_init.o         (← gckpp_Parameters.o)
kpp_standalone.o              (← init.o + Integrator.o + ALLOBJ)
链接:gfortran kpp_standalone.F90 gckpp_Integrator.o kpp_standalone_init.o $(ALLOBJ) -o kpp_standalone.exe
```

另备 `build_executable.sh` / `CMakeLists.txt` 两条等价构建路径;`Makefile_gckpp` 是
KPP 发行版的通用 makefile(构建 gckpp.exe 用,参考用)。

### 1.4 同源性证据(md5,2026-11-02 实测)

| 文件 | KPP-Standalone HEAD vs 本仓库 vendored 14.5.0 |
|---|---|
| fullchem.eqn / fullchem.kpp / fullchem_RateLawFuncs.F90 / fullchem_HetStateFuncs.F90 / fullchem_AutoReduceFuncs.F90 / rateLawUtilFuncs.F90 / commonIncludeVars.H / CHANGELOG_fullchem.md | **MATCH**(8/9) |
| fullchem_SulfurChemFuncs.F90 | DIFF(它跟踪 upstream main 新版;我们钉在 fa0c2354f1 2025-04-09;gas 阶段无需) |

即:**官方参考盒子跑的就是我们转换的那份机制**。其预生成 gckpp_* 文件由 KPP 3.3.0 生成。

### 1.5 KPP 本体(仅 Phase 1 需要)

- vendored `fullchem.kpp` 声明 `#MINVERSION 3.2.0`;最新发行 **3.5.0(2026-07-15)**。
- 构建:`git clone` → `export KPP_HOME=...; export PATH=$PATH:$KPP_HOME/bin`
  → 依赖 `gcc / bison / flex` → `cd $KPP_HOME/src && make` → `bin/kpp`。
- KPP 发行版自带 `drv/general.f90`(通用 driver 模板)与 `examples/`(small_strato 等)、
  `models/`(含 atoms.kpp)。GEOS-Chem 文档建议配合当前 GEOS-Chem main 用 ≥3.5.0;
  对我们钉死的 14.5.0 快照,≥3.2.0 即可(3.3.0/3.5.0 生成代码与 3.3.0 预生成版可能有小差异,属正常)。

---

## 2. rate-law funcs 链接方式(核心答案)

### 2.1 四层机制

```
① .eqn 速率表达式本身就是 Fortran 调用:
      O3 + NO = NO2 + O2 :  GCARR_ac(3.00d-12, -1500.0d0);
      O3 + hv = O + O2 :    PHOTOL(2);
      SO2 + SALAAL + O3 = SO4 - SALAAL :  K_MT(1);        ← het 行(gas 变体已剔除)
   KPP 把它们**原样逐行**编进生成的 Update_RCONST(GEOS-Chem 14.5.0 committed
   gckpp_Rates.F90 实测):
      RCONST(1) = (K_MT(1))          …  RCONST(7) = (K_CLD(1))
      RCONST(882) = (PHOTOL(2))      …  (光解行 = PHOTOL 通道直通)

② #INLINE F90_RCONST_USE  →  把 "USE fullchem_RateLawFuncs" 拼进 Update_RCONST 头部,
   使 ① 的调用可解析。存在原因(fullchem.kpp 原注释):KPP 无法直接内联 >200000 字符的
   大文件(Bob Yantosca, 11 Jun 2021)——所以速率库走"独立模块 + USE 拼接"而非内联。

③ #INLINE F90_GLOBAL  →  把 #include "commonIncludeVars.H" 拼进 gckpp_Global.F90,
   提供速率函数引用的全部共享状态(§1.1):TEMP 系派生量、NUMDEN、H2O、PHOTOL(200)、
   MW/SR_MW、HENRY 数组、CON_R,以及 HetState TYPE + State_Het 实例。

④ 编译期依赖(Makefile):rateLawUtilFuncs.o → fullchem_RateLawFuncs.o → gckpp_Rates.o
   —— 手写速率库垫在 KPP 生成代码之下;其余 gckpp_* 只依赖 Global/Parameters/Precision。
```

### 2.2 Update_RCONST 签名与浓度依赖速率律

```fortran
SUBROUTINE Update_RCONST ( YIN )        ! 注意大小写:CONST 全大写(grep 陷阱)
  REAL(kind=dp), OPTIONAL :: YIN(NVAR)  ! 可选:传入当前浓度
  Y(1:NSPEC) = C(1:NSPEC)               ! 默认用全局 C
  IF ( PRESENT(YIN) ) Y(1:NVAR) = YIN   ! 提供时用 YIN(积分器内部逐次调用时传入)
  … RCONST(i) = GCARR_ac(...) / PHOTOL(j) / …
```

YIN 存在的原因:**浓度依赖速率律**。气相 eqn 实测有 32 处 `C()` 引用
(C(O)×17, C(CH3)×10, C(OOH)×3, C(ONO2)×1, C(OH)×1;全 eqn 另有 12 处 `C(ind_*)`,
在 het 行)。ZOH 语义下(见 2.4)这些项取**步初浓度**求值。
⚠️ 这是交叉验证时的"重点对齐行":Julia 侧对应行的 species-name 参数语义必须同样是步初浓度。

### 2.3 速率刷新的两种模式:谁调用 Update_RCONST

| 模式 | 设置 | 行为 |
|---|---|---|
| 外层调用(ZOH) | `ICNTRL(15) = -1` | 积分器内部**不**刷新;driver/模型每算子步 `CALL Update_RCONST()` 一次,步内 RCONST 冻结 |
| 内部刷新 | `ICNTRL(15)` 位组合:bit0(1)=RCONST, bit1(2)=PHOTO, bit2(4)=SUN;不传参默认 5(SUN+RCONST) | 每次 Fun 求值时 `CALL Update_RCONST(Y)`(kppsa Integrator:2508)——浓度依赖律用实时 Y |

**GEOS-Chem 生产实践 = ZOH**:Beijing 归档输入的 `ICNTRL(15) = -1`;外层调用在
`fullchem_mod.F90:925`(`CALL Update_RCONST()`,每化学算子步一次)。这与本仓库 Julia
het 层的 60 s 网格 zero-order-hold refresh **设计同构** —— 两侧对齐到同一刷新网格即可公平比较。

### 2.4 GEOS-Chem 主模型怎么喂数(我们自算 driver 照抄这段)

`GeosCore/fullchem_mod.F90`(tag 14.5.0 实测):

```fortran
! 每化学步:
PHOTOL(N) = State_Chm%Phot%ZPJ(L,N,I,J)     ! :619  Cloud-J 光解率 → PHOTOL 数组
NUMDEN    = State_Met%AIRNUMDEN(I,J,L)      ! :2080
H2O       = State_Met%AVGW(I,J,L) * NUMDEN  ! :2081
INV_TEMP  = 1.0_dp / TEMP                   ! :2086
TEMP_OVER_K300 = TEMP / 300.0_dp            ! :2087
SR_TEMP   = SQRT( TEMP )                    ! :2089   (+ K300_OVER_TEMP)
CALL Update_RCONST( )                       ! :925
CALL Integrate( ... )                       ! Rosenbrock, ICNTRL(15)=-1 → 步内冻结
```

单位:CGS(molec/cm³、s),与转换器/本仓库约定一致,无换算层。

---

## 3. driver 写法

### 3a. 官方参考:KPP-Standalone(回放模式,单算子步)

`kpp_standalone.F90`(376 行,建议通读)结构:

```
PROGRAM Main
  读命令行: input.txt [output.log] [tolerance.log]
  RCONST=0; C=0
  CALL Read_Input(inputfile, R, Cinit, SPC_NAMES, Hstart, Hexit, cosSZA, level,
                  fileTotSteps, OperatorTimestep, ICNTRL, RCNTRL, ATOL)
  CALL FullMech(RTOL_VALUE=0.5e-2_dp)
      C=Cinit; RCONST=R; TIN=0; TOUT=TIN+OperatorTimestep
      RCNTRL(3)=Hstart; WHERE(ATOL<0) ATOL=1e-2; RTOL=…(标量,作用于全物种)
      CALL Integrate(TIN, TOUT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR)
      打印/比对:ISTATUS(3)(内部步数) vs fileTotSteps;RSTATE(2)(Hexit) vs 归档值(0.1%)
  CALL WriteOutput(...)   ! CSV: Species, Initial, Final(2533 行样例 → 356 行输出)
  可选 CALL ToleranceLoop(...)  ! 16×16 ATOL×RTOL 参数扫描(4×4e-4 … 0.75)
```

`kpp_standalone_init.F90` 的输入格式(`Beijing_L1_20190701_0040.txt`,2533 行):

```
第 1 行: NHEADER(=60)
头部: 按标签解析 'GEOS-Chem Vertical Level:' / 'Cosine of solar zenith angle:' /
      'Init/Exit KPP Timestep (seconds):' / 'Number of internal timesteps:' /
      'Chemistry operator timestep (seconds):'
      'ICNTRL integrator options used:' + 2 行 10i6   (Beijing: 1 0 4 0 0 0 1 0 0 0 / 0 0 0 345 -1 0 …)
      'RCNTRL integrator options used:' + 行 5F13.6   (RCNTRL(3)=520.29=Hstart, RCNTRL(18)=5e-5)
物种: 356 行  "Name, Value, ATOL"                    (H2/N2/O2 的 ATOL=0 → 用默认)
速率: 1058 行 "Rn, value"                            (RCONST 直读 —— 回放!)
参考: 1058 行 "An, value"                            (瞬时反应速率,仅参考)
```

**回放模式的本质**:盒子直接吃归档的 `RCONST`(`RCONST = R`),复现 3D 运行**一个**
化学算子步(比对内部步数/Hexit 判一致性)。速率律代码被链接但不被求值 —— 所以它检验
求解器与机制,不检验速率计算。输入来自 GEOS-Chem ≥14.5.1 的
`GeosCore/kppsa_interface_mod.F90`(KPP Standalone Interface,3D 运行中稀疏采样网格胞,
归档全化学状态)。

### 3b. KPP 通用模板(`drv/general.f90`,多步循环)

```fortran
CALL Initialize()
DO WHILE ( T < TEND )
   CALL Update_SUN()          ! 光解盒才需要;fullchem 走 PHOTOL 数组,无需
   CALL Update_RCONST()
   CALL INTEGRATE( TIN=T, TOUT=T+DT, ICNTRL_U=ICNTRL, RCNTRL_U=RCNTRL, RSTATUS_U=RSTATE )
   T = RSTATE(1)
END DO
```

### 3c. 我们的自建 driver(推荐:自算模式,多步)⭐

```fortran
PROGRAM gas_box
  USE GCKPP_GLOBAL, GCKPP_PARAMETERS, GCKPP_RATES, GCKPP_INTEGRATOR, GCKPP_INITIALIZE
  ! 1) IC 与公差: C(:) 从我们 YAML 的 X_INIT 对应填充;RTOL/ATOL = 1e-8(向量)
  !    (蓝本要求 solver 误差 ≪ 转换误差)
  ! 2) PHOTOL 通道表: 从 julia_runner/data/photolysis_{j,solar}{,_diurnal}_geoschem.csv
  !    逐时刻插值 → PHOTOL(1..Nchan)(光解行 RCONST(n)=PHOTOL(j) 直通)
  ! 3) 主循环(输出网格 = 60 s,与 Julia 侧 het refresh 网格/box_states 对齐):
  DO t = 0, TEND, 60
     ! met 填充(照抄 fullchem_mod §2.4):TEMP/INV_TEMP/SR_TEMP/TEMP_OVER_K300/
     !   K300_OVER_TEMP/NUMDEN/H2O 来自同一 T(t) 场
     CALL Update_RCONST()                       ! 自算速率律 ← 被审计对象
     CALL Integrate(TIN=t, TOUT=t+60, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR)
     ! ICNTRL(15)=-1:ZOH,与 GEOS-Chem 生产及 Julia 刷新语义一致
     WRITE(CSV) t, C(:), RCONST(:)              ! 列对齐 Julia box_states*.csv
  END DO
END PROGRAM
```

与 Julia 侧的对齐要点:同一 T(t)/J(t) 源(我们的 TUV-x CSV)、同一 60 s 网格、
同一 ZOH 语义、CGS 单位、N2/O2/H2 为 FIX 恒浓度、公差 1e-8。

---

## 4. 落地到本仓库的分阶段路径

### Phase 0 —— 冒烟(零生成,~半小时)

```bash
# 已在 /tmp/kpp_survey/kppsa 有一份;建议拷入 kpp_reference_box/kppsa/
cd kppsa && make            # gfortran -cpp -O;普通编译,无需 srun
./kpp_standalone.exe Beijing_L1_20190701_0040.txt out.log   # 出 356 行 Initial/Final CSV
# 判定:无 "Warning: Number of internal steps …" / "final timestep …" → 工具链 OK
```

价值:证明官方参考盒子在本机可编译可运行,给出我们对它行为的基线认知
(顺带:它就是 md5 同源机制的完整版,gas+het 1058 行)。

### Phase 1 —— gas freeze 交叉验证盒子(核心交付)

1. **独立 build 目录**(建议新顶层 `kpp_reference_box/gas/`;不要在
   `origin_mechanisms/` 里生成 —— vendored 目录只读)。拷入:
   `fullchem_gas.eqn, fullchem.eqn(供行号比对), atoms.kpp, rateLawUtilFuncs.F90,
   fullchem_RateLawFuncs.F90, commonIncludeVars.H`(全部来自 vendored 14.5.0)。
2. **自写根文件** `gckpp.kpp` → `fullchem_gas_box.kpp`:

   ```
   #MINVERSION 3.2.0
   #INTEGRATOR rosenbrock            ! 或照抄 rosenbrock_autoreduce(standalone 证明可链)
   #AUTOREDUCE off
   #LANGUAGE Fortran90
   #UPPERCASEF90 on
   #DRIVER none
   #HESSIAN off   #MEX off   #STOICMAT off
   #INCLUDE atoms.kpp
   #INCLUDE fullchem_gas.eqn
   #INLINE F90_RCONST_USE
     USE fullchem_RateLawFuncs
   #ENDINLINE
   #INLINE F90_GLOBAL
   #include "commonIncludeVars.H"
   #ENDINLINE
   ```

3. `kpp fullchem_gas_box.kpp`(KPP ≥3.2.0)→ 生成 gckpp_*;沿用 kppsa 的 `Makefile`
   (把 kpp_standalone 换成我们的 driver 或直接改写它 —— 单步→多步循环 + met/PHOTOL 注入)。
4. **PHOTOL 映射**:RCONST(n)=(PHOTOL(j)) 中 n 即我们 YAML 的行序(j 为 TUV-x 通道);
   我们冻结时保留了 eqn 行序,故 j ↔ 通道表就是恒等映射(实现时以
   `RCONST(n)=PHOTOL(j)` 行建立 n↔j 表,防止错位)。
5. **运行**:`srun -c 1 --mem=2G ./gas_box.exe`(跑批经 srun,遵守集群规则)。
6. **判据**(parent 蓝本 + 本次调研补充):
   - ⭐ **逐行 k 审计**(新增,最锐利):固定若干状态点(T/H2O/NUMDEN/J 谱),
     对 945 行逐行比 `RCONST(i)` vs Julia `k_i`(rel err)—— 转换审计的显微镜,
     在轨迹对比之前做;
   - per-species RRMS(质量加权 + 浓度下限)、五家族守恒账本(接 parent 任务 (a) 的产物)、
     端点差;
   - 公差 1e-8 ⇒ 求解器误差 ≪ 转换误差,残差可归因。
7. **重点对齐行**:气相 32 处 `C()` 浓度依赖速率(C(O)×17, C(CH3)×10, C(OOH)×3,
   C(ONO2), C(OH))—— ZOH 步初浓度语义;falloff/三体行的 NUMDEN 语义。

### 风险清单

- `Update_RCONST` 大小写(grep 陷阱,亲测)。
- KPP 版本差异(3.3.0 预生成 vs 3.5.0 重生成)只影响生成代码形态,不影响机制语义;
  报告结果时注明生成所用版本。
- `fullchem_gas.kpp`(repo 现有 2 行版)**不能直接用**:缺 #INLINE 块与 integrator
  directives —— 上面的根文件是补齐版。
- HetState/云化学不在 gas 阶段:K_MT/K_CLD 行已剔除,State_Het 默认零值不会被触碰。
- GEOS-Chem 主仓 `KPP/build_mechanism.sh` 是官方重建入口(读 `KPP/<mech>/`,gckpp.kpp
  symlink 命名约定)—— 若想 100% 走官方路径可借用,但我们在独立目录自建更干净。

---

## 5. 备选/参照模式(简述)

- **boxmox**(KPP 盒子 + Python 驱动,ERA5 气象强迫):met 时间序列喂盒子的工程方式可借鉴。
- **CAABA/MECCA-4.0**(Sander et al. 2019,ACP):MECCA 自家盒子的分层 driver(机制无关
  核 + 情景配置)是另一种 driver 设计参考。
- **Lin et al. 2023 验证方法学**(本地全文 `~/myGEOSChem/literature/lin2023_kpp_autoreduce/`):
  δ=0 null-control 开销测试、**同一可执行 flag-off 作参考解**(我们这里是"同一机制跨实现")、
  家族守恒(Ox/NOy/Cl/Br ≤0.30%/10,000 步,4 组 GEOS-Chem IC)。KPP-Standalone 即该文
  盒子的直系后代(历史:GC_v13.4-AR-BoxModel, Zenodo 10.5281/zenodo.6791657 →
  KineticPreProcessor/KPP-Standalone)。

---

## 6. Sources

- KPP-Standalone 仓库:https://github.com/KineticPreProcessor/KPP-Standalone (本地副本 `/tmp/kpp_survey/kppsa`)
- KPP 本体:https://github.com/KineticPreProcessor/KPP · 文档 https://kpp.readthedocs.io (本地副本 `/tmp/kpp_survey/kppdist`)
- GEOS-Chem KPP 指南(官方):https://geos-chem.readthedocs.io/en/latest/geos-chem-shared-docs/supplemental-guides/using-kpp-with-gc.html
- KPP-Standalone 官方使用指南:https://geos-chem.readthedocs.io/en/latest/geos-chem-shared-docs/supplemental-guides/using-kpp-standalone.html
- geos-chem 14.5.0 源码(API 拉取):`KPP/fullchem/gckpp_Rates.F90`、`GeosCore/fullchem_mod.F90`、`KPP/build_mechanism.sh`
- Lin, H., et al. (2023). JAMES 15, e2022MS003293. https://doi.org/10.1029/2022MS003293 (本地全文)
- Long & Lin (2022) GC_v13.4-AR-BoxModel: https://doi.org/10.5281/zenodo.6791657 (历史版本)
- Sander et al. (2019). CAABA/MECCA-4.0 box model. ACP 19, 12867–12924. https://doi.org/10.5194/acp-19-12867-2019
