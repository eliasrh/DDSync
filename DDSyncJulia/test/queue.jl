using Test, Random, LinearAlgebra, SparseArrays, TOML, Serialization, Distributed
if !isdefined(Main, :DDSync)
    include(joinpath(@__DIR__, "..", "src", "DDSync.jl"))
end

function merge_queue_fixture!(dst, src)
    for (k,v) in src
        key = Symbol(k)
        v isa AbstractDict ? merge_queue_fixture!(dst[key], v) : (dst[key] = v)
    end
    return dst
end

function scsn_config()
    cfg = DDSync.config_default()
    cfg[:std][:max_nred] = 1000000
    cfg[:runtime][:workers] = 10
    cfg[:runtime][:queue_dir] = "queue"
    cfg[:runtime][:queue_checkpoint_dir] = "checkpoints"
    cfg[:runtime][:compact_theta] = true
    return cfg
end

function queue_fixture(root; workers=1, groups=20, n=14)
    mkpath(root)
    cfg = scsn_config()
    for (key, value) in cfg[:io]
        cfg[:io][key] = joinpath(root, value)
    end
    for key in (:queue_dir, :queue_checkpoint_dir)
        cfg[:runtime][key] = joinpath(root, cfg[:runtime][key])
    end
    cfg[:runtime][:workers] = workers
    open(cfg[:io][:catalog_file], "w") do io
        # Include an unused event and use original IDs beyond Float64 precision.
        for i in 1:n+1
            println(io,"2026 1 1 0 0 0 64 -20 3 1 ",big(10)^20+i)
        end
    end
    open(cfg[:io][:infile_dt], "w") do io
        for i in 1:n-1, j in i+1:n
            println(io,"# ",big(10)^20+i," ",big(10)^20+j," 0.125")
            for g in 1:groups
                println(io,"ST",g," ",(i-j)*0.013+sin(i*j+g)*0.0001," 0.9 P")
            end
        end
    end
    return cfg
end

quietrun(cfg) = redirect_stdout(() -> DDSync.run(cfg), devnull)
function fixture_spools(cfg)
    mkpath(cfg[:io][:tmpdir])
    index = DDSync.readEventIndex(cfg[:io][:catalog_file])
    keys, files, counts = DDSync.spoolGroups(cfg[:io][:infile_dt], cfg[:io][:tmpdir]; event_index=index)
    return keys, files, counts, length(index.original)
end
quietqueue(cfg, args...) = redirect_stdout(() -> DDSync.computeQueue(cfg,args...), devnull)
groupdir(cfg, key; mirror=false) = joinpath(cfg[:runtime][mirror ? :queue_checkpoint_dir : :queue_dir],
    DDSync.queueSignature(cfg), bytes2hex(DDSync.sha256(key)))
read_done(cfg, key) = TOML.parsefile(joinpath(groupdir(cfg,key),"done.toml"))
function write_toml(path, data)
    open(path, "w") do io
        TOML.print(io, data)
    end
end

const queue_test_report = Dict{String,Any}()

@testset "Explicit SCSN uncertainty settings and safe configuration" begin
    cfg = scsn_config(); s = cfg[:std]
    for (key,value) in (:mode=>"auto", :auto_probe=>"hutch", :fallback=>"pseudo_degree", :probes=>4096,
        :min_probes=>128, :rel_tol=>0.10, :batch=>128, :max_nred=>1000000,
        :exact_max_nred=>2048, :repair_max_nodes=>128, :unconverged=>"keep")
        @test s[key] == value
    end
    @test cfg[:runtime][:workers] == 10
    @test cfg[:runtime][:random_seed] == 20261112
    @test DDSync.config_default()[:std][:mode] == "auto"
    @test DDSync.config_default()[:std][:unconverged] == "keep"
    @test !DDSync.queueEnabled(DDSync.config_default())
    for (key,value) in (:workers=>0, :workers=>1.5, :queue_dir=>"", :random_seed=>-1)
        bad = deepcopy(cfg); bad[:runtime][key] = value
        @test_throws ErrorException DDSync.validateQueueConfig(bad)
    end
    bad = DDSync.config_default(); bad[:runtime][:queue_checkpoint_dir] = "unreachable"
    @test_throws ErrorException DDSync.validateQueueConfig(bad)
    queue_test_report["scsn_std"] = Dict(string(k)=>v for (k,v) in s)
end

@testset "One/ten SCSN workers: exact results, exports and durable resume" begin
    mktempdir() do root
        configs = [queue_fixture(joinpath(root,"workers_$w");workers=w) for w in (1,10)]
        initial_workers = workers()
        for cfg in configs
            inputs_before = DDSync.fileDigest.([cfg[:io][:infile_dt],cfg[:io][:catalog_file]])
            quietrun(cfg)
            @test DDSync.fileDigest.([cfg[:io][:infile_dt],cfg[:io][:catalog_file]]) == inputs_before
            @test workers() == initial_workers
        end
        a,b = configs
        @test read(a[:io][:out_dt_sync]) == read(b[:io][:out_dt_sync])
        for name in ("event_id_map.csv", "catalog_seq.txt", "dt_sync_seq.cc")
            @test read(joinpath(dirname(a[:io][:out_dt_sync]),name)) == read(joinpath(dirname(b[:io][:out_dt_sync]),name))
        end
        for field in (:thetadir,:thetastd_dir)
            @test readdir(a[:io][field]) == readdir(b[:io][field])
            for name in readdir(a[:io][field])
                @test read(joinpath(a[:io][field],name)) == read(joinpath(b[:io][field],name))
            end
        end
        records = Dict[]
        for g in 1:20
            key = "ST$(g)_P"
            x = deserialize(joinpath(groupdir(a,key),"result.bin"))
            y = deserialize(joinpath(groupdir(b,key),"result.bin"))
            @test isequal(x,y) # full precision, masks, references and per-node diagnostics
            da,db = read_done(a,key),read_done(b,key)
            @test da["seed"] == db["seed"] == string(DDSync.groupSeed(a,key))
            # Serialization bytes may differ across processes (e.g. unused mask
            # padding); compare every decoded value above and each file hash here.
            @test da["result_sha256"] == DDSync.fileDigest(joinpath(groupdir(a,key),"result.bin"))
            @test db["result_sha256"] == DDSync.fileDigest(joinpath(groupdir(b,key),"result.bin"))
            @test db["julia_threads"] == db["blas_threads"] == 1
            @test length(readlines(joinpath(b[:io][:thetadir],"theta_$(key).txt"))) == 14
            for info in y[10].components
                @test info.unconverged_nodes == 0
                @test info.probes <= 4096
                @test info.repair_attempted <= 128
                @test all(m -> m != "graph_bound",info.node_methods)
            end
            push!(records,Dict("key"=>key,"worker_pid"=>db["pid"],"seed"=>db["seed"],
                "result_sha256"=>db["result_sha256"],"probes"=>[c.probes for c in y[10].components],
                "hutch"=>sum(c.hutch_converged for c in y[10].components),
                "exact"=>sum(c.exact_nodes for c in y[10].components),
                "proxy"=>sum(c.fallback_nodes for c in y[10].components)))
        end
        @test length(unique(r["worker_pid"] for r in records)) == 10
        queue_test_report["worker_parity"] = Dict("groups"=>20,"workers"=>10,
            "full_precision_equal"=>true,"exports_identical"=>true,"groups_checked"=>records)

        args = fixture_spools(a)
        paths = [joinpath(groupdir(a,k),"result.bin") for k in args[1]]
        hashes = DDSync.fileDigest.(paths); values = deserialize.(paths); before = [stat(p).mtime for p in paths]
        quietqueue(a,args...)
        @test [stat(p).mtime for p in paths] == before
        # A failed mirror publication is completed from the local checkpoint.
        rm(groupdir(a,"ST1_P";mirror=true);recursive=true)
        quietqueue(a,args...)
        @test [stat(p).mtime for p in paths] == before
        @test isfile(joinpath(groupdir(a,"ST1_P";mirror=true),"done.toml"))
        # Simulate lost scratch; restore only validated completed checkpoints.
        rm(a[:runtime][:queue_dir];recursive=true)
        quietqueue(a,args...)
        @test DDSync.fileDigest.(paths) == hashes
        # Simulate interruption before publishing a group's completion marker.
        incomplete = groupdir(a,"ST3_P")
        rm(joinpath(incomplete,"done.toml")); rm(groupdir(a,"ST3_P";mirror=true);recursive=true)
        write(joinpath(incomplete,"result.bin.partial"),"interrupted")
        others = [p for p in paths if dirname(p)!=incomplete]
        others_before = [stat(p).mtime for p in others]
        quietqueue(a,args...)
        @test all(isequal.(deserialize.(paths),values))
        @test [stat(p).mtime for p in others] == others_before
        @test !isfile(joinpath(incomplete,"result.bin.partial"))
        @test !ispath(joinpath(a[:runtime][:queue_dir],"active.lock"))
        @test !ispath(joinpath(a[:runtime][:queue_checkpoint_dir],"active.lock"))
        queue_test_report["resume"] = Dict("same_checkpoint_reused"=>true,
            "mirror_recovered_lost_scratch"=>true,"partial_group_recomputed_alone"=>true)
    end
end

@testset "Checkpoint identity, content and numeric validation" begin
    mktempdir() do root
        cfg = queue_fixture(root;groups=1)
        args = fixture_spools(cfg); quietqueue(cfg,args...)
        directory = groupdir(cfg,"ST1_P")
        resultpath = joinpath(directory,"result.bin"); donepath = joinpath(directory,"done.toml")
        data = read(resultpath); marker = read(donepath); done = TOML.parse(String(copy(marker)))
        open(resultpath,"a") do io; write(io,0xff); end
        @test_throws ErrorException quietqueue(cfg,args...)
        write(resultpath,data)
        # A checksum alone cannot establish valid numeric results.
        value = deserialize(resultpath); value[2][2] = Inf
        serialize(resultpath,value)
        altered = copy(done); altered["result_sha256"] = DDSync.fileDigest(resultpath)
        write_toml(donepath,altered)
        @test_throws ErrorException quietqueue(cfg,args...)
        write(resultpath,data); write(donepath,marker)
        for (key,value) in ("signature"=>"wrong","key"=>"other","edges"=>1,"nodes"=>999,"seed"=>"0","format_version"=>1)
            altered = copy(done); altered[key]=value; write_toml(donepath,altered)
            @test_throws ErrorException quietqueue(cfg,args...)
        end
        write(donepath,marker)
        spool = args[2][1]; original = read(spool)
        # Same length, different observations: must not return a stale group result.
        x = reinterpret(Float32,copy(original)); x[3] += 0.1f0; write(spool,x)
        @test_throws ErrorException quietqueue(cfg,args...)
        write(spool,original)
        signature = DDSync.queueSignature(cfg)
        @test signature != DDSync.queueSignature(cfg;source_digest="different source")
        for sectionkey in ((:std,:rel_tol),(:runtime,:random_seed))
            changed = deepcopy(cfg); changed[sectionkey[1]][sectionkey[2]] *= 2
            @test DDSync.queueSignature(changed) != signature
        end
        reordered = deepcopy(cfg); reordered[:std] = Dict(reverse(collect(cfg[:std])))
        @test DDSync.queueSignature(reordered) == signature
        changed = deepcopy(cfg); changed[:runtime][:workers] = 10
        @test DDSync.queueSignature(changed) == signature
        catalog = cfg[:io][:catalog_file]; original_catalog = read(catalog)
        open(catalog,"a") do io; println(io,"# changed snapshot"); end
        @test DDSync.queueSignature(cfg) != signature
        write(catalog,original_catalog)
        @test DDSync.queueSignature(cfg) == signature
        changed = deepcopy(cfg); changed[:std][:rel_tol] = 0.125
        quietqueue(changed,args...)
        @test isfile(joinpath(groupdir(changed,"ST1_P"),"done.toml"))
        @test read(resultpath) == data && read(donepath) == marker
        # A broken persistent copy also fails explicitly; it is not overwritten.
        mirrored = groupdir(cfg,"ST1_P";mirror=true)
        mirrorbytes = read(joinpath(mirrored,"result.bin"))
        write(joinpath(mirrored,"result.bin"),"damaged")
        @test_throws ErrorException quietqueue(cfg,args...)
        @test read(joinpath(mirrored,"result.bin"),String) == "damaged"
        write(joinpath(mirrored,"result.bin"),mirrorbytes)
        @test realpath.(quietqueue(cfg,args...)) == [realpath(resultpath)]
        @test !ispath(joinpath(cfg[:runtime][:queue_dir],"active.lock"))
    end
end

@testset "Locks and failed workers preserve prior completed groups" begin
    mktempdir() do root
        cfg=queue_fixture(root;groups=2); args=fixture_spools(cfg)
        quietqueue(cfg,args[1][1:1],args[2][1:1],args[3][1:1],args[4])
        saved=joinpath(groupdir(cfg,args[1][1]),"result.bin"); before=read(saved)
        for directory in (cfg[:runtime][:queue_dir],cfg[:runtime][:queue_checkpoint_dir])
            lock=joinpath(directory,"active.lock");mkdir(lock);write(joinpath(lock,"owner.txt"),"another owner")
            @test_throws ErrorException quietqueue(cfg,args...)
            @test read(joinpath(lock,"owner.txt"),String)=="another owner"
            rm(lock;recursive=true) # fixture owns this fake lock, never a production lock
        end
        # A second scratch directory must honor the shared mirror's ownership.
        other=deepcopy(cfg);other[:runtime][:queue_dir]=joinpath(root,"other_scratch")
        lock=joinpath(cfg[:runtime][:queue_checkpoint_dir],"active.lock");mkdir(lock)
        @test_throws ErrorException quietqueue(other,args...)
        @test isdir(lock);rm(lock;recursive=true)
        prior_workers=workers(); cfg[:runtime][:workers]=2
        valid=read(args[2][2]);write(args[2][2],"truncated")
        @test_throws Exception quietqueue(cfg,args...)
        @test workers()==prior_workers
        @test read(saved)==before
        @test !isfile(joinpath(groupdir(cfg,args[1][2]),"done.toml"))
        for directory in (cfg[:runtime][:queue_dir],cfg[:runtime][:queue_checkpoint_dir])
            @test !ispath(joinpath(directory,"active.lock"))
        end
        write(args[2][2],valid); cfg[:runtime][:workers]=1
        @test length(quietqueue(cfg,args...))==2
        @test read(saved)==before
        cfg[:runtime][:queue_checkpoint_dir]=cfg[:runtime][:queue_dir]
        @test_throws ErrorException quietqueue(cfg,args...)
    end
end

@testset "Existing SCSN spool manifests: hashes, IDs, counts and no rewrites" begin
    mktempdir() do root
        cfg=queue_fixture(root;groups=2);keys,files,counts,n=fixture_spools(cfg)
        groups=[Dict("key"=>keys[i],"path"=>relpath(files[i],root),"records"=>counts[i],
            "sha256"=>DDSync.fileDigest(files[i])) for i in eachindex(keys)]
        manifest=Dict("dt_sha256"=>DDSync.fileDigest(cfg[:io][:infile_dt]),
            "catalog_sha256"=>DDSync.fileDigest(cfg[:io][:catalog_file]),"input_rows"=>sum(counts),"groups"=>groups)
        path=joinpath(root,"spools.toml");write_toml(path,manifest)
        before=[stat(f).mtime for f in files]
        cfg[:runtime][:spool_manifest]=path
        quietrun(cfg)
        @test [stat(f).mtime for f in files]==before
        @test DDSync.loadCheckedSpools(path,cfg[:io][:infile_dt],cfg[:io][:catalog_file])==(keys,realpath.(files),counts)
        for field in ("dt_sha256","catalog_sha256","input_rows")
            bad=deepcopy(manifest);bad[field]=field=="input_rows" ? 0 : "wrong";write_toml(path,bad)
            @test_throws ErrorException DDSync.loadCheckedSpools(path,cfg[:io][:infile_dt],cfg[:io][:catalog_file])
        end
        for field in ("sha256","records","key","path")
            bad=deepcopy(manifest)
            bad["groups"][2][field] = field=="sha256" ? "wrong" : field=="records" ? -1 : bad["groups"][1][field]
            write_toml(path,bad)
            @test_throws ErrorException DDSync.loadCheckedSpools(path,cfg[:io][:infile_dt],cfg[:io][:catalog_file])
        end
        write_toml(path,manifest)
        bytes=read(files[1]);write(files[1],bytes[1:end-1])
        @test_throws ErrorException DDSync.readGroupFile(files[1])
        @test_throws ErrorException DDSync.loadCheckedSpools(path,cfg[:io][:infile_dt],cfg[:io][:catalog_file])
        write(files[1],bytes)
        x=reinterpret(Float32,copy(bytes));x[1]=1.5f0;write(files[1],x)
        @test_throws ErrorException DDSync.computeGroup(cfg,files[1],n)
        write(files[1],bytes)
    end
end

@testset "Linear-time grouping and compact row ordering" begin
    labels=[3,3,5,5,3,9];a=[1,2,3,4];b=[2,5,4,3];keep=Bool[true,true,true,false]
    nodes,edges=DDSync.componentMembers(labels,a,b,keep)
    for (i,c) in enumerate(unique(labels))
        @test nodes[i]==findall(==(c),labels)
        @test edges[i]==findall(keep .& (labels[a].==c) .& (labels[b].==c))
    end
    mktempdir() do root
        full=joinpath(root,"full");compact=joinpath(root,"compact")
        DDSync.writeThetaTriples(full,20,[2,7,14],[.1,NaN,.3],[2.,NaN,2.])
        DDSync.writeThetaTriples(compact,20,[2,7,14],[.1,NaN,.3],[2.,NaN,2.];compact=true)
        @test readlines(compact)==filter(x->!occursin("NaN",x),readlines(full))
    end
end



if haskey(ENV,"DDSYNC_QUEUE_TEST_REPORT")
    queue_test_report["validated"]=true
    queue_test_report["julia_version"]=string(VERSION)
    queue_test_report["source_digest"]=DDSync.QUEUE_SOURCE_DIGEST
    write_toml(ENV["DDSYNC_QUEUE_TEST_REPORT"],queue_test_report)
end
