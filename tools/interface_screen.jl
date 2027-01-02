# Run the unchanged paired benchmark worker with one hot request per mechanism.
# Cases share loaded packages and compiled methods. Each has its own solver globals.
function screen_case(worker, out, root, host, name, requests, profile)
    mkdir(out)
    scope = Module(Symbol("Screen_", name))
    argv = [name, out, root, host, "--backend", "interfaces"]
    Core.eval(scope, :(const ARGS = $argv))
    Core.eval(scope, :(include(path) = Base.include($scope, path)))
    log = joinpath(out, "run.log")
    redirect_stdio(stdin=requests, stdout=log, stderr=log) do
        try
            Base.include(scope, worker)
            for file in ("states.tsv", "structure.tsv", "samples.tsv")
                filesize(joinpath(out, file)) > 0 || error("Missing screen output $file")
            end
            phases = first.(split.(readlines(joinpath(out, "samples.tsv")), '\t'))
            "first" in phases && "warm1" in phases && last(phases) == "hot1" ||
                error("Incomplete screen samples")
            if profile
                filesize(joinpath(out, "profile.txt")) > 0 || error("Missing CPU profile")
            end
            true
        catch err
            err isa InterruptException && rethrow()
            print(stderr, "ERROR: ")
            showerror(stderr, err, catch_backtrace())
            println(stderr)
            false
        finally
            isdefined(scope, :LOG) && close(Core.eval(scope, :LOG))
        end
    end
end

function main(args)
    length(args) >= 7 && args[end-1:end] == ["--backend", "interfaces"] ||
        error("Usage: interface_screen.jl WORKER OUTPUT ROOT HOST CASE... --backend interfaces")
    worker, output, root, host = abspath.(args[1:4])
    cases = args[5:end-2]
    allunique(cases) && all(in(("h2", "gri", "ffcm", "pt", "geos", "aramco")), cases) ||
        error("Unknown or duplicate mechanism in $cases")
    profile = get(ENV, "CMS_SCREEN_PROFILE", "0")
    profile in ("0", "1") || error("Expected CMS_SCREEN_PROFILE=0 or 1")
    if length(cases) > 1
        profile == "0" || error("Select a single mechanism for CPU profiling")
        any(in(("geos", "aramco")), cases) && error("Run GEOS and Aramco in separate processes")
    end
    isfile(worker) && isdir(output) || error("Expected a worker file and an output directory")
    any(name -> ispath(joinpath(output, name)), cases) && error("Screen output already exists")
    mktempdir() do dir
        requests = joinpath(dir, "commands")
        write(requests, profile == "1" ? "hot1\nprofile\nstop\n" : "hot1\nstop\n")
        failed = false
        for name in cases
            out = joinpath(output, name)
            ok = screen_case(worker, out, root, host, name, requests, profile == "1")
            println("WORKER ", name, ok ? " COMPLETE" : " ERROR")
            flush(stdout)
            failed |= !ok
            GC.gc()
        end
        failed ? 1 : 0
    end
end

exit(main(ARGS))
