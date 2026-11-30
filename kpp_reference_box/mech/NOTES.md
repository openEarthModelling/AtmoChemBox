# mech/ — 内嵌机制源文件（self-contained vendor，2026-11-04）

本目录是 KPP 参考箱的**盒内机制源**：`build.sh` 的全部机制/速率 Fortran 输入都从这里
拷入 `gen/`（KPP 生成 staging）与 `build/`（盒子编译场），不再引用 `origin_mechanisms/`。
上游正本仍在 `origin_mechanisms/geoschem_14.8.0/`（转换器侧只读树，单一事实源）；
本目录是**按 md5 锁定的内嵌副本**，由 `tests/test_kpp_reference_box.py` 校验下表。

## 来源与 md5（对 origin_mechanisms/geoschem_14.8.0/ 逐字节一致）

| 文件 | origin 相对路径 | md5 |
|---|---|---|
| `atoms.kpp` | `atoms.kpp` | `a29cd43dfe4cbdab54fcb157233dd391` |
| `fullchem.kpp` | `fullchem/fullchem.kpp` | `5c267504908e64a5dbda73a423cee6c1` |
| `fullchem.eqn` | `fullchem/fullchem.eqn` | `b41c46ec2ae3709cf82eba4c11565996` |
| `species_database.yml` | `species_database.yml` | `b34769343cc20e80459b560933ac9dca` |
| `commonIncludeVars.H` | `commonIncludeVars.H` | `40d252aa1d553613314561c50e944847` |
| `rateLawUtilFuncs.F90` | `rateLawUtilFuncs.F90` | `6415b6bad95f101ec8cfac8bec0a5e5d` |
| `fullchem_RateLawFuncs.F90` | `fullchem/fullchem_RateLawFuncs.F90` | `75b65d30a72593c68ce2fe9659d9f3e3` |
| `fullchem_HetStateFuncs.F90` | `fullchem/fullchem_HetStateFuncs.F90` | `705faf585c4ca7cae2a79e08c824a325` |
| `fullchem_SulfurChemFuncs.F90` | `fullchem/fullchem_SulfurChemFuncs.F90` | `8421fcff9edd67eb6031efde358cc1a2` |

## 再同步（上游 14.8.0 家族更新时）

```bash
cd <repo>
cp origin_mechanisms/geoschem_14.8.0/{atoms.kpp,species_database.yml,rateLawUtilFuncs.F90,commonIncludeVars.H} \
   kpp_reference_box/mech/
cp origin_mechanisms/geoschem_14.8.0/fullchem/{fullchem.kpp,fullchem.eqn,fullchem_RateLawFuncs.F90,fullchem_HetStateFuncs.F90,fullchem_SulfurChemFuncs.F90} \
   kpp_reference_box/mech/
md5sum kpp_reference_box/mech/*   # 更新上表 + build.sh 的 GCKPP_1480_MD5（生成码会变）
```

注意：`fullchem_RateLawFuncs.F90` 等三个 `fullchem_*Funcs.F90` 同时出现在
`host_src/NOTES.md` 的闭包校验清单里（`extract_host_closure.py` 会用本目录副本做逐字
比对）——两处指的是同一批字节，上游标签同为 GEOS-Chem 14.8.0（a4551f9）。
