using SHA: sha256

const FREEZES = Dict(
    "7255058786c94b549723a677af048050732fe61da82731d7e3eb04262eea85ca" =>
        (mechanism="fullchem-14.8.0", variant=:standard, total=1089, count=123),
    "17ba70e14bece6885915009c1eaf812294aa74ce9c257b509b0970613f6cd192" =>
        (mechanism="fullchem-14.8.0", variant=:unstripped, total=1089, count=123),
    "90ad6b10fa769309434119f237dfd708ddc8ada93edea14fe8c166259e1183cf" =>
        (mechanism="fullchem-14.5.0", variant=:standard, total=1080, count=115),
    "9a9f28be77da146a472ffa7c95e8442f249fe6b1c935a10ed86820e745c1402c" =>
        (mechanism="Hg-14.8.0", variant=:standard, total=94, count=35))

const VERIFIED = Dict(
    "geoschem_fullchem_het_1480.yaml" => :standard,
    "geoschem_fullchem_het_1480_unstripped.yaml" => :unstripped)

function freeze_info(path, raw)
    digest = bytes2hex(sha256(raw))
    freeze = get(FREEZES, digest, nothing)
    expected = get(VERIFIED, basename(path), nothing)
    if !isnothing(expected) && (isnothing(freeze) || freeze.mechanism != "fullchem-14.8.0" ||
                                freeze.variant !== expected)
        throw(ArgumentError("unexpected SHA-256 $digest for $(basename(path))"))
    end
    return freeze
end

function default_backend(path)
    freeze = freeze_info(path, read(path))
    return !isnothing(freeze) && freeze.mechanism == "fullchem-14.8.0" ? :interfaces : :legacy
end
