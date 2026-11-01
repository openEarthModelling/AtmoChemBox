# WRF-Chem KPP mechanisms — vendored upstream sources (v4.8.0)

## Source

- Upstream: https://github.com/wrf-model/WRF.git
- Tag / commit: **v4.8.0**, commit `06d4240ae989cc3e50af412bb472df3d9048783c`
  (verified: `git describe --tags --exact-match HEAD` → `v4.8.0`, clone clean)
- Upstream path: `chem/KPP/mechanisms/<mechanism>/`
- Copied 2026-11-01 from the local mirror at
  `/home/zhangfan/Project/PAPER/wrf-chem-kpp/chem/KPP/mechanisms/`
  (which this repo's converter consumed for the 30 WRF YAML conversions).
- Copy method: plain `cp -a` per mechanism dir — every file verbatim,
  including `atoms_red`, `<m>_wrfkpp.equiv`, and the one `.def.org`
  (cbm4). 30 dirs, 190 files, ~1.7 MB.

## License

NCAR/UCAR public-domain-style notice — see `LICENSE.txt` in this
directory (copied verbatim from the v4.8.0 clone root). WRF is released
for use by any person or entity for any purpose without fee; UCAR asks
that this notice accompany any partial or full copies.

## The vendored bytes are the source of truth

The converter consumed exactly these files (via the local mirror). If
any future upstream re-fetch differs from this vendored tree, the
**vendored bytes win**: conversions, fixtures, and frozen YAMLs were
produced from them.

## Provenance verification (two layers, run 2026-11-01)

### Layer a — vendored vs upstream v4.8.0 clone (`diff -rq`)

All 30 mechanism dirs are **byte-identical** to
`chem/KPP/mechanisms/<m>/` at commit `06d4240` (per-file `diff -rq`
empty for every dir; md5 of all 190 files matches). No local
hand-edits relative to upstream.

### Layer b — `<m>.def` vs `<m>.def.org` within each vendored dir

Only `cbm4` ships a `.def.org`, and there `cbm4.def != cbm4.def.org`.
The difference is **upstream's own** (both files are verbatim v4.8.0 —
see layer a): `cbm4.def` keeps only the 3 `#include` lines (atoms,
spc, eqn), while `cbm4.def.org` additionally carries the standalone
box-model KPP directives (`#LANGUAGE FORTRAN`, `#INTEGRATOR rodas3`,
`#DRIVER general`, `#LOOKATALL`, `#MONITOR O3`, `#INITVALUES` initial
concentrations, `#INLINE F_INIT`/`C_INIT` run window) that upstream
stripped from the live `.def` for the WRF-embedded build. The other 29
mechanisms have no `.def.org`.

## Verdict table

| mechanism | clone-identical (v4.8.0) | def == def.org |
|---|---|---|
| cb05_sorg_aq | yes | n/a (no .def.org) |
| cb05_sorg_vbs_aq | yes | n/a |
| cbm4 | yes | **no** — upstream stripped standalone-run directives from .def; .def.org keeps them (47 diff lines) |
| cbmz_bb | yes | n/a |
| cbmz_mosaic | yes | n/a |
| crimech | yes | n/a |
| cri_mosaic_4bin_aq | yes | n/a |
| cri_mosaic_8bin_aq | yes | n/a |
| gocartracm | yes | n/a (extra upstream file `temp.eqnf`) |
| mozart | yes | n/a (extra upstream file `mo_usrrxt.F90`) |
| mozart_mosaic_4bin | yes | n/a (extra `*.tuv.jmap`) |
| mozart_mosaic_4bin_aq | yes | n/a (extra `*.tuv.jmap`) |
| mozcart | yes | n/a (extra `*.tuv.jmap`) |
| nmhc9 | yes | n/a |
| racm | yes | n/a (extra `temp.eqnf`) |
| racm_esrlsorg | yes | n/a |
| racm_esrlsorg_aqchem | yes | n/a |
| racm_mim | yes | n/a |
| racmpm | yes | n/a (extra `temp.eqnf`) |
| racm_soa_vbs | yes | n/a |
| racm_soa_vbs_aqchem | yes | n/a |
| racm_soa_vbs_het | yes | n/a |
| racmsorg | yes | n/a |
| racmsorg_aqchem | yes | n/a |
| radm2 | yes | n/a (extra `temp.eqn`) |
| radm2sorg | yes | n/a |
| saprc99 | yes | n/a |
| saprc99_mosaic_4bin_vbs2 | yes | n/a |
| saprc99_mosaic_8bin_vbs2_aq | yes | n/a |
| t1_mozcart | yes | n/a (extra `*.tuv.jmap`) |

Counts: 30 dirs; 30 `<m>.def` files (one per dir); 190 files total.

## Re-verification recipe

```bash
git clone https://github.com/wrf-model/WRF.git && cd WRF
git checkout v4.8.0   # 06d4240ae989cc3e50af412bb472df3d9048783c
# NOTE: the clone's .gitattributes marks `* export-ignore`, so
# `git archive` produces an EMPTY tarball — check out or `git show`
# blobs instead of archiving.
for m in <mechanism dirs>; do
  diff -rq chem/KPP/mechanisms/$m <this-dir>/$m
done
```

Notes for anyone re-verifying: the original local clone at
`/home/zhangfan/Project/PAPER/wrf-chem-kpp/WRF` is a shallow + partial
clone (`blob:none`) with a sparse working tree — only top-level files
are checked out; the mechanism blobs were read via `git show
HEAD:<path>` (raw blob bytes, no smudge/eol filters apply).

Cross-reference: this family's conversion index row (origin -> command -> output YAML) lives in `origin_mechanisms/README.md`.
