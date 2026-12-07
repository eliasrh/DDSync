# Each observed arrival has one independent timing error, conditional on its seed origin.
# Eliminating a common unknown datum gives diag(w) - w*w'/sum(w), of rank N-1.
struct PickGroup
    file::String
    fingerprint::String
    scale::Float64
end

function catalogOrigins(path, index)
    origins = zeros(length(index.original))
    for (lineno, line) in enumerate(eachline(path))
        catalogComment(line) && continue
        f = split(line)
        length(f) >= 7 || error("$path:$lineno: expected six UTC fields and an event ID")
        start = DateTime(parse.(Int, f[1:5])...)
        second = parse(Float64, f[6])
        isfinite(second) || error("$path:$lineno: invalid UTC seconds")
        id = canonicalEventID(f[end], "$path:$lineno")
        origins[index.internal[id]] = datetime2unix(start) + second
    end
    return origins
end

function preparePickGroups(manifest, catalog, index, tmpdir, keys, files, counts)
    groups = Dict{String,PickGroup}()
    isempty(manifest) && return groups
    spec = TOML.parsefile(manifest)
    basis = spec["time_basis"]
    basis in ("arrival_epoch_s", "travel_time_s") || error("Unknown pick time_basis: $basis")
    origins = basis == "arrival_epoch_s" ? catalogOrigins(catalog, index) : nothing
    dir = mktempdir(tmpdir; prefix="picks-", cleanup=false)
    existing = Set(keys)
    for row in spec["groups"]
        sta, ph = row["station"], row["phase"]
        occursin(r"^[a-zA-Z0-9.-]+$", sta) && occursin(r"^[a-zA-Z0-9]+$", ph) ||
            error("Invalid station or phase in pick manifest")
        key = string(sta,"_",ph)
        haskey(groups,key) && error("Duplicate pick group $key")
        s0 = Float64(row["xc_scale_s"])
        isfinite(s0) && s0 > 0 || error("Invalid unit-weight XC uncertainty for $key")
        path = joinpath(dirname(abspath(manifest)), row["file"])
        if haskey(row,"sha256")
            fileDigest(path) == row["sha256"] || error("Pick input checksum mismatch for $key")
        end
        # Each small disk record is an internal event index, travel time and one-pick sigma.
        spool = joinpath(dir,key*".bin")
        seen = Set{Int}()
        open(spool,"w") do out
            for (lineno,line) in enumerate(eachline(path))
                catalogComment(line) && continue
                f=split(line)
                length(f)==3 || error("$path:$lineno: expected original_id time sigma_s")
                id=canonicalEventID(f[1],"$path:$lineno")
                i=get(index.internal,id,0)
                i>0 || error("$path:$lineno: unknown pick event $id")
                i in seen && error("$path:$lineno: repeated station-phase pick for $id")
                push!(seen,i)
                t,s=parse.(Float64,f[2:3])
                isfinite(t) && isfinite(s) && s>0 || error("$path:$lineno: invalid pick or sigma")
                tt=isnothing(origins) ? t : t-origins[i]
                write(out,Int64(i),tt,s)
            end
        end
        groups[key]=PickGroup(spool,fileDigest(spool),s0)
        if !(key in existing)
            empty_spool=joinpath(dir,key*".empty")
            touch(empty_spool)
            push!(keys,key);push!(files,empty_spool);push!(counts,0)
        end
    end
    return groups
end

function appendPicks!(gi,gj,gd,weights,pick::PickGroup,datum)
    fileDigest(pick.file)==pick.fingerprint || error("Pick spool changed")
    n, tail = divrem(filesize(pick.file), 24)
    tail == 0 || error("Truncated pick spool")
    n < 2 && return 0
    t = Float64[]
    open(pick.file,"r") do io
        for _ in 1:n
            i = Int(read(io,Int64)); tt=read(io,Float64); s=read(io,Float64)
            w=(pick.scale/s)^2
            isfinite(w) && w>0 || error("Unsupported pick precision")
            push!(gi,i); push!(gj,datum); push!(t,tt); push!(weights,w)
        end
    end
    append!(gd,t .- median(t)) # centering only changes the arbitrary fitted datum
    return n
end

function publicPickInfo(info, real)
    methods=info.node_methods[real]; rel=info.node_rel_se[real]
    return merge(info, (node_methods=methods, node_rel_se=rel,
        exact_nodes=count(==("exact"),methods), hutch_converged=count(==("hutch"),methods),
        cholesky_converged=count(==("cholesky"),methods),
        cholesky_unconverged=count(==("cholesky_unconverged"),methods),
        unconverged_nodes=count(x->x in ("hutch_unconverged","cholesky_unconverged"),methods),
        fallback_nodes=count(x->x in ("pseudo_degree","pseudo_weight","graph_bound"),methods)))
end

function mixedResiduals(residuals, base, cc)
    standardized = copy(residuals)
    standardized[.!cc] .*= sqrt.(base[.!cc])
    return standardized
end

function mixedScale(residuals, weights, cc, calibrated, floor)
    measured = count(cc)>1 ? residualScale(residuals[cc],weights[cc]) : NaN
    return max(calibrated,floor,isfinite(measured) ? measured : 0.0)
end

function lowerBoundPickFallback!(std,info,a,b,w,scale,ridge)
    targets = findall(x->x in ("pseudo_degree","pseudo_weight"), info.node_methods)
    isempty(targets) && return
    precision = fill(ridge,length(std))
    for k in eachindex(w)
        precision[a[k]] += w[k]; precision[b[k]] += w[k]
    end
    for i in targets
        std[i] = max(std[i],scale/sqrt(precision[i]))
    end
end
