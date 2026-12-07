# Optional SCSN worker queue. Each process owns a complete station+phase group;
# neither the fit nor uncertainty arithmetic is split across workers.
fileDigest(path) = open(io -> bytes2hex(sha256(io)), path)
const QUEUE_FORMAT_VERSION = 5
const QUEUE_SOURCE_DIGEST = bytes2hex(sha256(join(
    [fileDigest(joinpath(@__DIR__, name)) for name in
        ("DDSync.jl", "EventIDs.jl", "Uncertainty.jl", "Metrics.jl", "Picks.jl", "Queue.jl")], ':')))

queueEnabled(cfg) = cfg[:runtime][:workers] > 1 || !isempty(String(cfg[:runtime][:queue_dir]))

function validateQueueConfig(cfg)
    rt = cfg[:runtime]
    workers = rt[:workers]
    workers isa Integer && workers >= 1 || error("runtime.workers must be a positive integer")
    rt[:random_seed] isa Integer && rt[:random_seed] >= 0 || error("runtime.random_seed must be a nonnegative integer")
    rt[:compact_theta] isa Bool || error("runtime.compact_theta must be boolean")
    for key in (:queue_dir, :queue_checkpoint_dir, :spool_manifest)
        rt[key] isa AbstractString || error("runtime.$key must be a path string")
    end
    if queueEnabled(cfg)
        isempty(rt[:queue_dir]) && error("Set runtime.queue_dir for asynchronous work")
    elseif !isempty(rt[:queue_checkpoint_dir])
        error("runtime.queue_checkpoint_dir requires runtime.queue_dir")
    end
    return nothing
end

function loadCheckedSpools(manifest, dt, catalog)
    data = TOML.parsefile(manifest)
    fileDigest(dt) == data["dt_sha256"] || error("Spool manifest/input dt hash mismatch")
    fileDigest(catalog) == data["catalog_sha256"] || error("Spool manifest/catalog hash mismatch")
    groups = data["groups"]
    keys = String[x["key"] for x in groups]
    length(unique(keys)) == length(keys) || error("Repeated group key in spool manifest")
    files = String[realpath(joinpath(dirname(abspath(manifest)), x["path"])) for x in groups]
    length(unique(files)) == length(files) || error("Spool files reused by different groups")
    all(x -> x["records"] isa Integer && x["records"] >= 0, groups) || error("Invalid spool record count")
    counts = Int[x["records"] for x in groups]
    for (g, p) in enumerate(files)
        filesize(p) == 16*counts[g] || error("Spool length mismatch: $p")
        fileDigest(p) == groups[g]["sha256"] || error("Spool hash mismatch: $p")
    end
    sum(counts) == data["input_rows"] || error("Spool observation count mismatch")
    return keys, files, counts
end

function computeGroup(cfg, path, maxEventID, pick=nothing)
    X = readGroupFile(path)
    # Spools use exact Float32 sequential IDs, never original catalog IDs.
    all(x -> isfinite(x) && isinteger(x) && 1 <= x <= maxEventID, @view(X[1:2,:])) || error("Invalid spool event ID")
    gi = Int.(X[1,:]); gj = Int.(X[2,:]); gd = Float64.(X[3,:]); gc = Float64.(X[4,:])
    all(gi .!= gj) || error("Spool contains a self pair")
    base = makeBaseWeightFun(lowercase(String(cfg[:weights][:base_mode])))
    weights = map(gc) do cc
        wb = isfinite(cc) ? base(cc) : 0.0
        isfinite(wb) && wb > 0 ? wb : 0.0
    end
    robust = cfg[:robust]; irls = cfg[:irls]; s = cfg[:std]; out = cfg[:output]
    nxc = length(gd)
    n_picks = isnothing(pick) ? 0 : appendPicks!(gi, gj, gd, weights, pick, maxEventID+1)
    return processStationPhaseGroup(gi, gj, gd, weights, maxEventID;
        XC_COUNT=nxc, PICK_SCALE=n_picks>0 ? pick.scale : 0.0,
        COMPONENT_PICKS=!isnothing(pick) && !isempty(pick.members),
        K_SIGMA=Float64(robust[:K_SIGMA]), MIN_EDGES=Int(robust[:MIN_EDGES]), ROBUST_MIN_SCALE=Float64(robust[:min_scale]),
        IRLS_ITERS=Int(irls[:iters]), C_HUBER=Float64(irls[:C_HUBER]), IRLS_REL_TOL=Float64(irls[:rel_tol]),
        RIDGE_EPS=Float64(cfg[:numeric][:RIDGE_EPS]), EXPORT_THETA_STD=Bool(s[:export]),
        THETASTD_MODE=lowercase(String(s[:mode])), THETASTD_FALLBACK=lowercase(String(s[:fallback])),
        STD_PROBES=Int(s[:probes]), STD_PROBE_DIST=lowercase(String(s[:probe_dist])), STD_BATCH=Int(s[:batch]),
        STD_REPORT_EVERY=Int(s[:report_every_batch]), STD_MAX_NRED=Int(s[:max_nred]), STD_MIN_SIGMA=Float64(s[:min_sigma]),
        STD_APPLY_MIN_SIGMA=Bool(s[:apply_min_sigma]) && s[:min_sigma]>0, STD_MIN_DIAGREL=Float64(s[:min_diag_rel]),
        PSEUDO_WEIGHT_SOURCE=lowercase(String(s[:pseudo_weight_source])), PSEUDO_WEIGHT_EPS=Float64(s[:pseudo_weight_eps]),
        THETASTD_SCALE_FIXED=Float64(out[:thetastd_scale_fixed]), WRITE_ALT_NODEW_COL=Bool(s[:thetastd_write_alt_node_weightcol]),
        STD_MIN_PROBES=Int(s[:min_probes]), STD_REL_TOL=Float64(s[:rel_tol]), STD_EXACT_MAX_NRED=Int(s[:exact_max_nred]),
        STD_REPAIR_MAX_NODES=Int(s[:repair_max_nodes]), STD_UNCONVERGED=lowercase(String(s[:unconverged])),
        STD_AUTO_PROBE=lowercase(String(s[:auto_probe])))
end

function stableConfig(io, x)
    if x isa AbstractDict
        for key in sort(collect(keys(x)); by=string)
            print(io, repr(key), '='); stableConfig(io, x[key]); print(io, ';')
        end
    else
        print(io, repr(x))
    end
end

function queueSignature(cfg; source_digest=QUEUE_SOURCE_DIGEST, picks=Dict())
    io = IOBuffer()
    print(io, "format=", QUEUE_FORMAT_VERSION, ";julia=", VERSION, ";machine=", Sys.MACHINE, ";source=", source_digest)
    for key in (:weights, :robust, :irls, :numeric, :std, :output)
        print(io, ';', key, '='); stableConfig(io, cfg[key])
    end
    print(io, ";seed=", cfg[:runtime][:random_seed])
    print(io, ";catalog=", fileDigest(String(cfg[:io][:catalog_file])))
    for key in sort!(collect(keys(picks)))
        row=picks[key]
        print(io, ";picks=", repr(key), ":", row.fingerprint, ":", repr(row.scale),
            ":", row.member_digest, ":", row.largest)
    end
    return bytes2hex(sha256(take!(io)))
end

function groupSeed(cfg, key)
    digest = sha256(string(cfg[:runtime][:random_seed], ':', key))
    return foldl((x,b) -> (x<<8)|UInt64(b), digest[1:8]; init=UInt64(0))
end

function validateGroupResult(result, edges, n, export_std)
    length(result) == 10 || error("Invalid group result layout")
    ids, theta, refs, std, degree, nodew, keep, robust, sigma, info = result
    issorted(ids) && length(unique(ids)) == length(ids) || error("Unordered/duplicate group event ID")
    all(i -> i isa Integer && 1 <= i <= n, ids) || error("Out-of-range group event ID")
    length(keep) == length(robust) == edges || error("Group edge count mismatch")
    eltype(keep) <: Bool || error("Invalid retained-edge mask")
    all(x -> isfinite(x) && x >= 0 && isfinite(Float32(x)), robust) || error("Invalid robust weights")
    length(ids) == length(theta) == length(refs) == length(std) == length(degree) == length(nodew) || error("Group row count mismatch")
    rows = Dict(id=>i for (i,id) in enumerate(ids))
    for i in eachindex(ids)
        isfinite(theta[i]) || isnan(theta[i]) || error("Infinite theta")
        if isfinite(theta[i])
            isfinite(refs[i]) && isinteger(refs[i]) && haskey(rows, Int(refs[i])) && degree[i] > 0 || error("Usable theta missing reference/degree")
            ref = rows[Int(refs[i])]
            refs[ref] == refs[i] && theta[ref] == 0 || error("Invalid component reference")
            export_std && !(isfinite(std[i]) && std[i] >= 0 && isfinite(Float32(std[i]))) && error("Usable theta missing finite uncertainty")
        else
            isnan(refs[i]) && degree[i] == 0 || error("Unused theta has a reference/degree")
        end
    end
    seen = Set{Int}()
    allowed = ("reference", "hutch", "cholesky", "exact", "hutch_unconverged", "cholesky_unconverged", "pseudo_degree", "pseudo_weight", "graph_bound", "none")
    for component in info.components
        length(component.event_ids) == component.nodes == length(component.node_methods) == length(component.node_rel_se) || error("Invalid uncertainty diagnostics")
        for (j,id) in enumerate(component.event_ids)
            id in seen && error("Repeated diagnostic event ID")
            push!(seen, id)
            haskey(rows, id) && isfinite(theta[rows[id]]) && refs[rows[id]] == component.ref || error("Uncertainty diagnostics/reference mismatch")
            component.node_methods[j] in allowed || error("Unknown uncertainty method")
            (id == component.ref) == (component.node_methods[j] == "reference") || error("Invalid reference method")
        end
    end
    seen == Set(ids[isfinite.(theta)]) || error("Incomplete uncertainty diagnostics")
    return true
end

function checkedCheckpoint(dir, job, input_hash)
    done = TOML.parsefile(joinpath(dir, "done.toml"))
    done["format_version"] == QUEUE_FORMAT_VERSION && done["signature"] == job.signature &&
        done["input_sha256"] == input_hash && done["key"] == job.key && done["edges"] == job.edges &&
        done["seed"] == string(groupSeed(job.cfg, job.key)) || error("Incompatible queue checkpoint: $(job.key)")
    resultpath = joinpath(dir, "result.bin")
    fileDigest(resultpath) == done["result_sha256"] || error("Damaged queue result: $(job.key)")
    result = deserialize(resultpath)
    std = job.cfg[:std]
    validateGroupResult(result, job.edges, job.n, Bool(std[:export]) && lowercase(String(std[:mode])) != "none")
    done["nodes"] == length(result[1]) || error("Checkpoint node count mismatch")
    return done
end

# Publish the marker last: an interrupted result copy is never a complete checkpoint.
function copyCheckpoint(source, destination)
    mkpath(destination)
    for name in ("result.bin", "done.toml")
        cp(joinpath(source,name), joinpath(destination,name*".partial"); force=true)
        mv(joinpath(destination,name*".partial"), joinpath(destination,name); force=true)
    end
end

function queueCompute(job)
    job.source_digest == QUEUE_SOURCE_DIGEST || error("Worker source differs from coordinator")
    cfg = job.cfg; dir = job.dir; path = job.path
    previous_blas_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        filesize(path) == 16*job.edges || error("Spool length changed: $path")
        input_hash = fileDigest(path)
        mkpath(dir)
        resultpath = joinpath(dir, "result.bin"); donepath = joinpath(dir, "done.toml")
        mirror = String(cfg[:runtime][:queue_checkpoint_dir])
        mirrored = isempty(mirror) ? "" : joinpath(mirror, job.signature, bytes2hex(sha256(job.key)))
        if !isfile(donepath) && !isempty(mirrored) && isfile(joinpath(mirrored,"done.toml"))
            checkedCheckpoint(mirrored, job, input_hash)
            copyCheckpoint(mirrored, dir)
        end
        if isfile(donepath)
            checkedCheckpoint(dir, job, input_hash)
        else
            seed = groupSeed(cfg, job.key)
            Random.seed!(seed)
            started = time(); result = nothing
            open(joinpath(dir,"worker.log"), "w") do log
                redirect_stdout(log) do
                    redirect_stderr(log) do
                        result = computeGroup(cfg, path, job.n, get(job,:pick,nothing))
                    end
                end
            end
            s = cfg[:std]
            validateGroupResult(result, job.edges, job.n, Bool(s[:export]) && lowercase(String(s[:mode])) != "none")
            fileDigest(path) == input_hash || error("Spool changed during computation: $path")
            serialize(resultpath*".partial", result)
            mv(resultpath*".partial", resultpath; force=true)
            done = Dict("format_version"=>QUEUE_FORMAT_VERSION, "signature"=>job.signature,
                "input_sha256"=>input_hash, "result_sha256"=>fileDigest(resultpath), "key"=>job.key,
                "edges"=>job.edges, "nodes"=>length(result[1]), "seed"=>string(seed),
                "elapsed_seconds"=>time()-started, "pid"=>getpid(), "host"=>gethostname(),
                "julia_threads"=>Threads.nthreads(), "blas_threads"=>BLAS.get_num_threads(),
                "worker_peak_rss_bytes_so_far"=>Sys.maxrss())
            open(donepath*".partial", "w") do io
                TOML.print(io, done)
            end
            mv(donepath*".partial", donepath; force=true)
        end
        # A previous mirror failure may have left a valid local result. Resume
        # publication rather than recomputing, but never overwrite a corrupt marker.
        if !isempty(mirrored)
            if isfile(joinpath(mirrored,"done.toml"))
                remote = checkedCheckpoint(mirrored, job, input_hash)
                remote["result_sha256"] == fileDigest(resultpath) || error("Local/mirrored checkpoint disagreement: $(job.key)")
            else
                copyCheckpoint(dir, mirrored)
            end
        end
        return resultpath
    finally
        BLAS.set_num_threads(previous_blas_threads)
    end
end

function computeQueue(cfg, keys, files, counts, n; picks=Dict())
    validateStdConfig(cfg[:std]); validateQueueConfig(cfg)
    length(keys) == length(files) == length(counts) || error("Queue group count mismatch")
    length(unique(keys)) == length(keys) || error("Repeated queue key")
    length(unique(realpath.(files))) == length(files) || error("Repeated queue spool")
    all(x -> x isa Integer && x >= 0, counts) || error("Invalid queue record count")
    count_workers = Int(cfg[:runtime][:workers])
    root = abspath(String(cfg[:runtime][:queue_dir])); mkpath(root); root = realpath(root)
    mirror = String(cfg[:runtime][:queue_checkpoint_dir])
    roots = [root]
    if !isempty(mirror)
        mkpath(mirror); mirror = realpath(mirror)
        (root == mirror || startswith(root, mirror*"/") || startswith(mirror, root*"/")) && error("Queue scratch and persistent checkpoint directories must be separate")
        push!(roots, mirror)
    end
    locks = String[]; pids = Int[]; timer = nothing
    try
        # Lock the mirror too: different scratch directories must not publish
        # simultaneously to the same persistent store. Never break an old lock.
        for directory in sort(roots)
            lock = joinpath(directory,"active.lock")
            ispath(lock) && error("Queue has an active or interrupted coordinator. Verify it stopped before removing $lock")
            mkdir(lock); push!(locks,lock)
            write(joinpath(lock,"owner.txt"), "$(gethostname()) $(getpid()) $(get(ENV,"SLURM_JOB_ID","local"))\n")
        end
        signature = queueSignature(cfg; picks=picks)
        jobs = [(cfg=cfg, key=keys[i], path=abspath(files[i]), edges=counts[i], n=n, pick=get(picks,keys[i],nothing),
            dir=joinpath(root,signature,bytes2hex(sha256(keys[i]))), signature=signature,
            source_digest=QUEUE_SOURCE_DIGEST) for i in eachindex(keys)]
        order = sortperm(counts; rev=true)
        result = Vector{String}(undef,length(keys))
        timer = Timer(1; interval=30) do _
            completed = count(job -> isfile(joinpath(job.dir,"done.toml")), jobs)
            claimed = count(job -> isdir(job.dir), jobs)
            println("Queue: ",completed,"/",length(jobs)," groups complete; ",claimed-completed," claimed; workers=",count_workers)
            flush(stdout)
        end
        if count_workers == 1 || isempty(jobs)
            result[order] = map(queueCompute, jobs[order])
        else
            flags = VERSION >= v"1.10" ? `--startup-file=no --threads=1 --gcthreads=1` : `--startup-file=no --threads=1`
            pids = addprocs(min(count_workers,length(jobs)); exeflags=flags,
                env=["OPENBLAS_NUM_THREADS"=>"1", "OMP_NUM_THREADS"=>"1", "MKL_NUM_THREADS"=>"1"])
            source = joinpath(@__DIR__,"DDSync.jl")
            Distributed.remotecall_eval(Main,pids,:(include($source)))
            result[order] = pmap(queueCompute, WorkerPool(pids), jobs[order]; batch_size=1)
        end
        return result
    finally
        timer === nothing || close(timer)
        # If worker shutdown itself fails, keep ownership markers for inspection.
        isempty(pids) || rmprocs(pids...)
        for lock in reverse(locks)
            rm(lock; recursive=true)
        end
    end
end
