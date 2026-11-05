# het/host.jl — the het drivers' rate-handler COMPOSITION, the single home of
# the merge rule (driver-kit refactor C2, 2026-11-05; was a 1-liner duplicated
# in drivers/het_box.jl and drivers/het_row_dump.jl).  A plain include file,
# NOT a module: include it into Main AFTER GeosRates.jl AND GeosHetRates.jl —
# GeosHetRates cannot host it (it would need GeosRates' gas handlers,
# breaking the standalone load the golden suites pin); Main-scope names
# resolve at call time, so no circular dependency.

het_box_handlers() = merge(GeosRates.geos_rate_handlers(),
                           GeosHetRates.geos_het_handlers())
