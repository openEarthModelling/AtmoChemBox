# Run the M1 to M4 interface regression

Run the checks from the host repository. Use a separate Git checkout of
ChemMechSim.jl with the soot example and reference generators. The runner
also supports earlier checkouts with a tracked soot reference table.

## Prepare the inputs

Use Python 3.11 or later for the [runner](../tools/run_interface_regression.py).
Set `CMS` to the root of the ChemMechSim.jl checkout. Instantiate its own project.

```sh
export CMS=/path/to/ChemMechSim.jl
julia --startup-file=no --project="$CMS" -e 'using Pkg; Pkg.instantiate()'
```

The quick run uses NumPy and SciPy in the Python environment running the
command. The full run requires gfortran, uv and the generated KPP 14.8.0 files.
The runner uses uv with Python 3.12 and the [pinned Python requirements](../tools/interface-regression-requirements.txt).
On a fresh machine uv and Julia can require network access.

If you have no KPP inputs yet, follow the [KPP build instructions](../kpp_reference_box/README.md).
The `gen`, `precompute` and `export` stages supply the generated Fortran files,
species table, census and scenario inputs. The runner reads these in place.
It compiles the reference programs and writes the initial-condition join into
temporary directories. A skipped export test fails full acceptance.

## Run the checks

Pick a **new** output directory for each run. The runner refuses to reuse
an existing directory, including an empty one. The following paths are under
the host's ignored output tree.

```sh
out=julia_runner/output/interfaces/$(date -u +%Y%m%dT%H%M%SZ)
python3 tools/run_interface_regression.py run --cms "$CMS" --output "$out" --jobs 4
```

Use `--jobs 1` on a memory-constrained machine. This is the default.
Each worker starts a separate process. The runner sets Julia, OpenMP,
MKL and OpenBLAS to one thread each. Every run starts by checking the
actual Julia project and loaded ChemMechSim source path.

For development, add `--quick` to use the interface suite, R784, the assembled
source checks and the soot comparison. This profile runs without the KPP build.
A quick pass covers only the selected checks. Automation that requires full
acceptance must check both `profile == "full"` and `status == "PASS"` in
`report.json`. Both profiles return a nonzero exit code on failure.

With runtime references, each run generates `soot_ozone_ref.csv` in its
output directory. The interface tests and the CLI comparison share this
table. Full runs also generate `plog_ref_rates.csv` with Cantera before
`Pkg.test()`. The runner sets `CHEMMECHSIM_REFERENCE_DIR` to the run
directory, so concurrent runs use separate files. A failed generator blocks
its consumers while unrelated checks continue.

| Stage | Full run | Acceptance evidence |
|---|---|---|
| M1 | Run `Pkg.test()` and the interface tests | Gas compatibility, a reactive wall, C0, C1, C3, C4, C7, C7b and CT2 |
| M2 | Run the remaining interface cases and the compiled R784 reference | C2, C5, C6, C8, C9, C10, CT1, two aerosol sizes, humidity and cloud gates |
| M3 | Run host tests, KPP and six depletion solves | Source inventory, rate terms, full box, same-state comparisons, solver noise and trajectory budgets |
| M4 | Run the soot CLI, then compare by exposure conditions | Eight explicit cases, one equilibrium control and a fresh SciPy reference checked with Radau and BDF |

The package suite already includes the interface tests. The standalone interface
log identifies individual cases. Never add both assertion counts to estimate
the number of unique tests. CT1 and CT2 use offline Cantera 3.2.0 values.

## Inspect and replay the report

Open `report.md` for each stage's result and links to the raw evidence.
`report.json` contains the same verdicts and numerical summaries. A failed
command leaves its dependent checks unrun. Independent checks continue.
A stage reports `FAIL` if any of its checks failed, `NOT RUN` if checks are
missing and none failed, and `PASS` if all selected checks passed.
Only a pass in every stage yields a successful exit.
Inspect the failed command in `run.json` and its corresponding log before
starting a new run.

`run.json` records both Git revisions, local change status, selected input
digests, commands, paths and tool versions. Keep the checkouts and any local
changes if you need to reproduce the calculations. Hashes identify inputs
but cannot reconstruct them. The logs and manifest can contain local paths.

To review an existing run, copy the entire output directory and use the
same revision of the reporting scripts. Run the following command with
Python only. Both the original plan (schema 1) and the runtime reference
plan (schema 2) replay without the original checkouts or reference generators.
The report checks the recorded SHA-256 digests, exit codes, test
summaries, KPP differences, trajectory metrics and soot results, then
replaces the two reports. It never executes commands from the saved run.

```sh
python3 tools/run_interface_regression.py report "$out"
```

An interrupted run without `checksums.json` cannot pass. The checksums
detect accidental changes. They do not authenticate the publisher.

## Interpret the comparisons

For each fullchem 14.8.0 variant, the full run compares standard legacy,
tighter legacy and interface solves at 60, 3600, 86400 and 345600 seconds.
The report checks 363 species and 123 channel integrals per variant and
duration. The species threshold is the largest of 10⁻⁵ times the legacy
peak magnitude, 10⁻¹¹ mol/m³, and five times the observed legacy solver
noise. A ratio above one fails. The M3 comparator checks the alkalinity
balance and records family totals and external reservoir exchanges.
See [GEOS validation](geos_interfaces_validation.md) for the KPP alignment,
open budgets and limits of each mechanism.

The M4 check uses a relative half-life error and an absolute error on
coverages and remaining fractions. Both tolerances are 10⁻⁶. The humid
result's difference from the paper remains a separate scientific question.
The M4 calculation tracks converted BaP and ozone equivalents without
assuming an elemental composition for unresolved products.

This regression does not change the default chemistry, extend the 14.5.0
or Hg qualification, or repeat the separate E4 performance measurements.
The Hg box uses 30 minutes with photolysis off. Run performance measurements
on a quiet machine using the [benchmark instructions](geos_interfaces_validation.md#reproduce-from-the-repository-root).

## 跨版本重放 Fullchem

保留三组完整输出。第一组用宿主 `749a222` 和核心 `f19e6eb`。第二组只更新宿主，第三组再更新核心。两次比较都以第一组为准。下列命令从仓库根目录运行，三个环境变量分别指向这三组的输出目录。

```sh
for run in "$ORIGINAL" "$ADAPTED" "$CANDIDATE"; do
    python3 tools/run_interface_regression.py report "$run" || exit 1
done
for run in "$ADAPTED" "$CANDIDATE"; do
    uv run --offline --no-project --python 3.12 \
        --with-requirements tools/interface-regression-requirements.txt \
        python tools/compare_interface_runs.py "$ORIGINAL" "$run" > "$run-comparison.json" || exit 1
done
```

比较器复核存档校验和与完整报告，要求两仓工作区干净、物理输入一致、`profile=full` 且 `status=PASS`。它按物种名和 YAML 通道编号对齐两版结果，核对通道来源。对两种机制的每个时长，分别比较同一后端的常规求解、收紧容差的旧后端求解和接口求解。报告记录每项最差样本、误差及限值。结构零发生变化且限值为零时，误差比记作 `null`，比较失败。

浓度沿用上文的物种阈值，峰值与求解噪声均取自第一组。对通道积分和九种外部库存扣减量，另取第一组同一求解结果绝对值的 10⁻⁵ 与第一组两次 legacy 求解差值五倍中的较大者。两项均为零时要求精确为零。比较器从浓度和通道积分重算两个海盐箱的碱度需求、损失与残差。每个箱按这三项的最大绝对值及最大噪声设置同样的限值。未剥离版还要求需求与损失的相对差不超过 10⁻³。报告单位均为 mol/m³。
