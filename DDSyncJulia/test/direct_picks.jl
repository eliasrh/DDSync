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

@testset "Independent pick datums for established waveform components" begin
    mktempdir() do root
        ids=[990,701,703,704,705,208,206,207,205,1001,1002]
        cfg=DDSync.config_default()
        for (k,name) in ((:catalog_file,"catalog.txt"),(:infile_dt,"dt.cc"),(:tmpdir,"tmp"),
                         (:metrics_file,"metrics.txt"),(:thetadir,"theta"),(:thetastd_dir,"std"),(:out_dt_sync,"out.cc"))
            cfg[:io][k]=joinpath(root,name)
        end
        write(cfg[:io][:catalog_file],join(["2020 1 1 0 0 0 0 0 0 0 $i" for i in ids],"\n")*"\n")
        open(cfg[:io][:infile_dt],"w") do io
            edges=[(i,j) for group in (1:5,6:8) for i in group for j in i+1:last(group)]
            for (i,j) in vcat(edges,[(8,9),(1,6)])
                println(io,"# ",ids[i]," ",ids[j]," 0\nSTA ",(i-j)*0.01," 1 P")
            end
        end
        members=joinpath(root,"members.txt")
        membership=join(["$(ids[i]) $(ids[i<=5 ? 2 : 7])" for i in 1:9],"\n")*"\n"
        write(members,membership)
        function manifest(host)
            row=Dict("station"=>"STA","phase"=>"P","file"=>"picks.txt","xc_scale_s"=>0.001,
                "component_file"=>"members.txt","component_sha256"=>DDSync.fileDigest(members),"largest_xc_reference"=>host)
            open(cfg[:picks][:manifest],"w") do io
                TOML.print(io,Dict("time_basis"=>"travel_time_s","datum_scope"=>"waveform_component","groups"=>[row]))
            end
        end
        cfg[:picks][:manifest]=joinpath(root,"manifest.toml");manifest("701")
        cfg[:robust][:MIN_EDGES]=3;cfg[:std][:mode]="exact";cfg[:runtime][:compact_theta]=true
        function solve(picks; shift=0.0, perturb=0.0)
            open(joinpath(root,"picks.txt"),"w") do io
                for i in picks
                    t=i*0.01+(i in (6,9) ? shift : 0)+(i==9 ? perturb : 0)
                    println(io,ids[i]," ",t," 0.025")
                end
            end
            redirect_stdout(()->DDSync.run(cfg),devnull)
            exported_std=Dict(parse(Int,f[1])=>(parse(Float64,f[2]),parse(Int,f[3]),parse(Int,f[4]))
                for f in split.(readlines(joinpath(root,"std","std_theta_STA_P.txt"))))
            exported_theta=Dict(parse(Int,f[1])=>parse(Float64,f[2]) for f in split.(readlines(joinpath(root,"theta","theta_STA_P.txt"))))
            return exported_theta,exported_std,read(cfg[:io][:metrics_file],String)
        end
        allp=[1,6,9,10]
        theta,std,metric=solve(allp)
        @test length(theta)==10 && all(i->std[i][2]==2,[1,2,3,4,5,10])
        @test all(i->std[i][2]==7,6:9)
        @test std[9][3]==2 && std[10][3]==1
        @test theta[10]-theta[1] ≈ 0.09 atol=1e-6
        @test occursin("kept=4 max_independent_contrasts=2",metric)
        @test occursin("reference=2 kept=2 rank=1",metric) && occursin("reference=7 kept=2 rank=1",metric)
        @test !occursin("# 990 208",read(cfg[:io][:out_dt_sync],String))
        cfg[:runtime][:queue_dir]=joinpath(root,"queue")
        qt,qs,_=solve(allp)
        @test qt==theta && qs==std
        moved,ms,_=solve(allp;shift=1000,perturb=0.01)
        @test all(i->moved[i]==theta[i] && ms[i]==std[i],[1,2,3,4,5,10])
        @test abs(moved[9]-theta[9])>1e-8
        free,_,m=solve([6,9,10,11])
        @test !haskey(free,10) && !haskey(free,11)
        @test occursin("kept=2 max_independent_contrasts=1",m)
        manifest("206");@test_throws ErrorException solve(allp)
        write(members,replace(membership,"205 206\n"=>""));manifest("701")
        @test_throws ErrorException solve(allp)
        # Equal member counts resolve by numeric original reference ID, including in queued runs.
        write(members,replace(membership,"705 701\n"=>""));manifest("206")
        tied,ts,_=solve(allp)
        @test ts[10][2]==7
        @test haskey(tied,10)
    end
end
