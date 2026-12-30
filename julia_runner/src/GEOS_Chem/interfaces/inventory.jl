"An indexed declaration. Only the replacing interface steps can lower its chemistry."
struct Channel{L} <: ChemMechSim.AbstractKinetics
    mechanism::String
    variant::Symbol
    source::Symbol
    channel::Symbol
    yaml_index::Int
    comment_line::Int
    batch::Symbol
    rate_function::String
    equation::String
    order::Int
    bath::Union{String,Nothing}
    state_educt::Union{String,Nothing}
    law::L
end

source_id(row) = Symbol(row.source, "_", row.channel)
source_key(row) = (row.mechanism, row.variant, row.source, row.channel)

function _sources(raw, freeze)
    comments = Tuple{Int,String}[]
    for (i, line) in enumerate(eachsplit(raw, '\n'))
        m = match(r"^# (R\d+)(?: \(Channel (\d+)\))?:", line)
        isnothing(m) || push!(comments, (i, m[1] * ".c" * something(m[2], "1")))
    end
    length(comments) == freeze.total || throw(ArgumentError("incomplete YAML source comments"))
    table = readlines(joinpath(@__DIR__, "sources.tsv"))
    records = [String.(split(line, '\t')) for line in Iterators.drop(table, 1)
               if startswith(line, freeze.mechanism * "\t")]
    length(records) == freeze.count || throw(ArgumentError("incomplete source table"))
    return map(records) do fields
        mechanism, key, index, line, batch, family, fn = fields
        j = parse(Int, index)
        n, comment = comments[j]
        kept = freeze.variant === :unstripped
        key == comment && (kept || n == parse(Int, line)) ||
            throw(ArgumentError("source mismatch at $mechanism reaction $j"))
        order, co, equation = kept ? fields[11:13] : fields[8:10]
        source, channel = Symbol.(split(key, '.'))
        (; mechanism, freeze.variant, source, channel, j, n, batch, family, fn,
           order=parse(Int, order), co, equation, terms=parse(Int, fields[14]))
    end
end

function _channel(src, row, reactants, ids)
    hp = get(row, "het-params", row)
    fn = if src.family == "aqueous"
        "K_CLD($(Int(row["index"])))"
    elseif src.family == "cloud-mdl"
        "K_MDL"
    elseif src.family == "sulfate-seasalt"
        "$(hp["function"])($(hp["index"]))"
    else
        hp["function"]
    end
    bath = get(hp, "second-order", nothing)
    state = get(hp, "state-second-order", nothing)
    co = !isnothing(bath) ? "bath:$bath" : !isnothing(state) ? "state:$state" : "-"
    row["type"] == "gc-het-" * src.family && src.fn == fn &&
        row["equation"] == src.equation && src.order == row["order"] == sum(values(reactants)) &&
        src.terms == length(get(hp, "terms", ())) && src.co == co &&
        (!haskey(hp, "mw-species") || haskey(reactants, ids[hp["mw-species"]])) &&
        (isnothing(state) || haskey(reactants, ids[state])) &&
        (isnothing(bath) || !haskey(reactants, ids[bath])) ||
        throw(ArgumentError("rate, stoichiometry or educt mismatch at $(src.source).$(src.channel)"))
    law = if src.family in ("uptake", "halide-uptake")
        parse_uptake(row)
    elseif src.family == "hg"
        parse_hg(row)
    else
        parse_volume(row)
    end
    return Channel(src.mechanism, src.variant, src.source, src.channel, src.j, src.n,
                   Symbol(src.batch), fn, src.equation, src.order, bath, state, law)
end

"Check the frozen comments before loading and preserve every original reaction index."
function inventory(path)
    raw = read(path)
    freeze = freeze_info(path, raw)
    isnothing(freeze) && throw(ArgumentError("unknown GEOS freeze SHA-256 for $path"))
    sources = _sources(String(raw), freeze)
    handlers = geos_chem_gas_handlers()
    rows = Channel[]
    function bind(row, reactants, ids, ctx)
        src = sources[length(rows) + 1]
        channel = _channel(src, row, reactants, ids)
        push!(rows, channel)
        return channel
    end
    for src in sources
        handlers["gc-het-" * src.family] = bind
    end
    mech = load_mechanism(path; rate_type_handlers=handlers)
    length(mech.reactions) == freeze.total && length(rows) == freeze.count &&
        allunique(source_key, rows) && allunique(r -> r.yaml_index, rows) &&
        allunique(r -> (r.rate_function, r.equation, r.bath, r.state_educt), rows) &&
        all(r -> mech.reactions[r.yaml_index].kinetics === r, rows) ||
        throw(ArgumentError("missing, duplicated or reordered channels in $path"))
    return (; mech, rows, freeze)
end
