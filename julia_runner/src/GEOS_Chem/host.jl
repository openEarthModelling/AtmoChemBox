# het/host.jl — the het drivers' rate-handler COMPOSITION, the single home of
# the merge rule (driver-kit refactor C2, 2026-11-05; was a 1-liner duplicated
# in drivers/het_box.jl and drivers/het_row_dump.jl).  A plain include file,
# NOT a module: include it into Main AFTER GEOS_Chem_Gas.jl AND GEOS_Chem_Het.jl —
# GEOS_Chem_Het cannot host it (it would need GEOS_Chem_Gas' gas handlers,
# breaking the standalone load the golden suites pin); Main-scope names
# resolve at call time, so no circular dependency.

het_box_handlers() = merge(GEOS_Chem_Gas.geos_chem_gas_handlers(),
                           GEOS_Chem_Het.geos_chem_het_handlers())
