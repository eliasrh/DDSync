using Test, TOML, LinearAlgebra, Dates
if !isdefined(Main,:DDSync)
    include(joinpath(@__DIR__,"..","src","DDSync.jl"))
end

@testset "Direct picks on real events with one free datum" begin
    mktempdir() do root
        cat=joinpath(root,"catalog.txt"); dt=joinpath(root,"dt.cc")
        write(cat,"2020 2 28 23 59 59.75 0 0 0 0 701\n2020 2 29 0 0 0.10 0 0 0 0 805\n2020 2 29 0 0 0.50 0 0 0 0 919\n")
        write(dt,"")
        epoch=datetime2unix(DateTime(2020,2,29))
        path=joinpath(root,"picks.txt")
        valid=join(["701 $(epoch-0.25+4.5) 0.02","805 $(epoch+0.10+5.5) 0.03","919 $(epoch+0.5+7.5) 0.04"],"\n")*"\n"
        write(path,valid)
        manifest=joinpath(root,"sources.toml")
        write(manifest,"time_basis=\"arrival_epoch_s\"\n[[groups]]\nstation=\"STA\"\nphase=\"P\"\nfile=\"picks.txt\"\nxc_scale_s=0.001\n")
        cfg=DDSync.config_default()
        for (k,p) in ((:catalog_file,cat),(:infile_dt,dt),
                (:tmpdir,joinpath(root,"tmp")),(:metrics_file,joinpath(root,"metrics.txt")),
                (:thetadir,joinpath(root,"theta")),(:thetastd_dir,joinpath(root,"std")),
                (:out_dt_sync,joinpath(root,"dt_sync.cc")))
            cfg[:io][k]=p
        end
        cfg[:picks][:manifest]=manifest
        cfg[:robust][:MIN_EDGES]=2;cfg[:numeric][:RIDGE_EPS]=0.0
        cfg[:std][:mode]="exact";cfg[:runtime][:compact_theta]=true
        for queued in (false,true)
            cfg[:runtime][:queue_dir]=queued ? joinpath(root,"queue") : ""
            redirect_stdout(()->DDSync.run(cfg),devnull)
            theta=[split(l) for l in eachline(joinpath(root,"theta","theta_STA_P.txt"))]
            std=[split(l) for l in eachline(joinpath(root,"std","std_theta_STA_P.txt"))]
            @test [parse(Int,r[1]) for r in theta]==[1,2,3]
            @test all(r->parse(Int,r[3])==1,theta)
            @test [parse(Float64,r[2]) for r in theta] ≈ [0,1,3] atol=5e-7
            @test [parse(Float64,r[2]) for r in std] ≈ [0,hypot(.02,.03),hypot(.02,.04)] atol=1e-8
            @test all(r->parse(Int,r[4])==1,std)
            @test isempty(read(joinpath(root,"dt_sync.cc"),String))
            @test occursin("kept=3 max_independent_contrasts=2",read(cfg[:io][:metrics_file],String))
        end
        # A redundant independent waveform difference changes the fit and precision.
        cfg[:runtime][:queue_dir]=""
        write(dt,"# 701 805 0\nSTA -0.95 1 P\n")
        redirect_stdout(()->DDSync.run(cfg),devnull)
        fitted=[parse(Float64,split(l)[2]) for l in eachline(joinpath(root,"theta","theta_STA_P.txt"))]
        @test 0.95 < fitted[2] < 1.0
        @test fitted[1]==0
        @test !occursin("919",read(cfg[:io][:out_dt_sync],String))
        write(path,valid*"701 $(epoch+2) 0.01\n")
        @test_throws ErrorException redirect_stdout(()->DDSync.run(cfg),devnull)
        write(path,replace(valid,"0.04"=>"0.00"))
        @test_throws ErrorException redirect_stdout(()->DDSync.run(cfg),devnull)
        write(path,replace(valid,"919 "=>"995 "))
        @test_throws ErrorException redirect_stdout(()->DDSync.run(cfg),devnull)
    end
end

@testset "The latent pick datum has no ridge prior" begin
    a=[1,2,3]; b=[4,4,4]; w=[1.0,.25,.0625]; t=[2.,5.,11.]; free=[2,3,4]
    M=Matrix(DDSync.uncertaintyLaplacian(4,a,b,w,free,.4;datum_node=4))
    @test M[3,3] == sum(w)
    solution=DDSync.solvePinnedLS(4,a,b,t,w,1,free,.4;datum_node=4)
    shifted=DDSync.solvePinnedLS(4,a,b,t .+ 3600,w,1,free,.4;datum_node=4)
    @test shifted[1:3] ≈ solution[1:3] atol=1e-10
    @test shifted[4] ≈ solution[4]-3600 atol=1e-10
    P=Diagonal(w)-w*w'/sum(w)
    @test (M[1:2,1:2]-M[1:2,3]*M[3,1:2]'/M[3,3]) ≈ Matrix(P[2:3,2:3]+.4I)
    @test rank(P)==2
end
