using Test

@testset "One worker process, independent mechanism results" begin
    mktempdir() do root
        script = joinpath(@__DIR__, "..", "..", "tools", "interface_screen.jl")
        worker = joinpath(root, "mock.jl")
        write(joinpath(root, "model.jl"), "const model = CASE")
        write(worker, raw"""
            const CASE, OUT, ROOT, HOST = ARGS[1:4]
            @assert ARGS[5:6] == ["--backend", "interfaces"]
            @assert !isdefined(@__MODULE__, :model)
            include(joinpath(HOST, "model.jl"))
            const LOG = open(joinpath(OUT, "samples.tsv"), "w")
            println(LOG, "phase\nfirst\nwarm1")
            CASE == "gri" && error("mock solve failed")
            write(joinpath(OUT, "states.tsv"), string(getpid()))
            write(joinpath(OUT, "structure.tsv"), model)
            for command in eachline(stdin)
                command == "stop" && break
                if command == "profile"
                    write(joinpath(OUT, "profile.txt"), model)
                elseif CASE != "ffcm"
                    println(LOG, command)
                end
            end
            close(LOG)
            """)
        julia = `$(Base.julia_cmd()) --startup-file=no --compile=min`
        function screen(out, cases...; profile="0")
            cmd = `$julia $script $worker $out $root $root $cases --backend interfaces`
            cmd = addenv(cmd, "CMS_SCREEN_PROFILE" => profile)
            run(pipeline(ignorestatus(cmd), stdout=devnull, stderr=devnull)).exitcode
        end
        fresh = mkdir(joinpath(root, "fresh"))
        @test screen(fresh, "h2", "pt") == 0
        @test read(joinpath(fresh, "h2", "states.tsv")) == read(joinpath(fresh, "pt", "states.tsv"))
        @test read(joinpath(fresh, "pt", "structure.tsv"), String) == "pt"
        @test readlines(joinpath(fresh, "pt", "samples.tsv")) == ["phase", "first", "warm1", "hot1"]
        @test !ispath(joinpath(fresh, "pt", "profile.txt"))
        @test screen(fresh, "gri", "pt") != 0
        @test !ispath(joinpath(fresh, "gri"))
        @test screen(fresh, "geos", "ffcm") != 0
        @test screen(fresh, "geos"; profile="1") == 0
        @test read(joinpath(fresh, "geos", "profile.txt"), String) == "geos"
        other = mkdir(joinpath(root, "other"))
        @test screen(other, "gri", "ffcm", "h2") == 1
        @test occursin("mock solve failed", read(joinpath(other, "gri", "run.log"), String))
        @test occursin("Incomplete screen samples", read(joinpath(other, "ffcm", "run.log"), String))
        @test read(joinpath(other, "h2", "structure.tsv"), String) == "h2"
    end
end
