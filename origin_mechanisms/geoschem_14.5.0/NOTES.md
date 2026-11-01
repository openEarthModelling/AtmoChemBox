atoms.kpp is vendored for completeness only (upstream source: the KPP
distribution, https://github.com/KineticPreProcessor/KPP, `models/atoms.kpp`,
last modified upstream 2022-05-19 @ 196256c84e). It is NOT wired into any
conversion path: the frozen converter outputs were produced WITHOUT it (the
aggregator skipped the missing `#INCLUDE atoms.kpp` with a warning), and
wiring it in would change conversion bytes. NOTE: because atoms.kpp now sits
next to fullchem_gas.kpp, converting fullchem_gas.kpp from THIS directory
resolves the include (previously skipped) — do not re-freeze outputs from
this directory and expect byte-identity with the frozen YAMLs.

Cross-reference: this family's conversion index row (origin -> command -> output YAML) lives in `origin_mechanisms/README.md`.
