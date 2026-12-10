# ============================================================================
# s30: Main benchmark for the double-integrator problem
# ============================================================================
#
# Goal:
#   Run the selected methods on the stored local double-integrator benchmark
#   dimensions / initial points and write the benchmark rows into the local DB.
#
# What this script reads:
#   - the local double-integrator problem definition
#   - the local benchmark configuration from ARGS
#   - the shared optimal-control AEFBFP winner only when AEFBFP is requested
#
# What this script writes:
#   - results/optimal_control/double_integrator_control/experiments.db
#   - results/optimal_control/double_integrator_control/logs/
#   - representative `history` rows for the reference dim/seed
#
# Simple workflow:
#   Before Section 1:
#     Load shared code, load the local problem definition, and define the
#     constants/helpers reused by the local s20 / s30 / s70 workflow.
#
#   Section 1:
#     Read benchmark options from ARGS or, in summary mode, load stored rows
#     from the local experiments database.
#
#   Section 2:
#     Open logging and print a short benchmark banner.
#
#   Section 3:
#     Run the benchmark loop: dim -> method -> initial point.
#
#   Section 4:
#     Reload the stored benchmark rows and print the final summary.

include(joinpath(@__DIR__, "..", "..", "..", "src", "includes.jl"))
include(joinpath(@__DIR__, "problem_definition.jl"))
include(joinpath(@__DIR__, "..", "reference_parameters.jl"))

# ============================================================================
# Before Section 1: shared setup reused by the local s20 / s30 / s70 workflow
# ============================================================================
# What is here:
#   - method lists
#   - DB/path helpers
#   - plot style constants
#   - shared parsers
#   - AEFBFP builder helpers
#   - local benchmark/report helpers

const OC_METHOD_TYPES = (AEFBFP, VAFBS, MDITSM, RFBSM, IRFBSM, IFRAB)
const OC_METHOD_BY_NAME = Dict(name(T) => T for T in OC_METHOD_TYPES)
const CS_RESULT_ROOT = joinpath(REPO_ROOT, "results", "compressed_sensing")
const CS_DB_PATH = joinpath(CS_RESULT_ROOT, "experiments.db")
const OC_SHARED_AEFBFP_PARAMS = OC_REFERENCE_AEFBFP_PARAMS

const OC_DEFAULT_DIMS = [50, 100, 200]   # full benchmark mesh sizes
const OC_REF_DIM = 100                   # single representative mesh used for history/figures
const OC_REF_INIT = 1
const OC_DEFAULT_CANDIDATES = 101
const OC_SEARCH_SEEDS = 5
const OC_SEARCH_EPS = 1.0e-6
const OC_BENCH_INITS = 10
const OC_DEFAULT_REPS = 3
const OC_EPS_REF = 1.0e-5
const OC_NMAX_REF = 4000

const OC_WINNER_TABLE_SQL = """
CREATE TABLE IF NOT EXISTS tuned_winners (
    method TEXT NOT NULL,
    problem TEXT NOT NULL,
    config_hash TEXT NOT NULL,
    summary_json TEXT NOT NULL,
    created_at TEXT NOT NULL,
    PRIMARY KEY (method, problem)
)
"""

const OC_CONVERGENCE_STYLES = Dict(
    "AEFBFP" => (color = "#009AF9", lw = 1.8),
    "VAFBS"  => (color = "#E26F46", lw = 1.8),
    "MDITSM" => (color = "#3DA44D", lw = 1.8),
    "RFBSM"  => (color = "#C77CFF", lw = 1.8),
    "IRFBSM" => (color = "#AC8D18", lw = 1.8),
    "IFRAB"  => (color = "#00A9AD", lw = 1.8),
)

const OC_CONTROL_STYLES = (
    initial = (color = "#009AF9", lw = 1.8, linestyle = :solid),
    computed = (color = "#E26F46", lw = 1.8, linestyle = :solid),
    exact = (color = "#3DA44D", lw = 1.8, linestyle = :dash),
)

const OC_STATE_STYLES = (
    comp1 = (color = "#009AF9", lw = 1.8, linestyle = :solid),
    comp2 = (color = "#E26F46", lw = 1.8, linestyle = :solid),
    exact1 = (color = "#3DA44D", lw = 1.8, linestyle = :dash),
    exact2 = (color = "#C77CFF", lw = 1.8, linestyle = :dash),
)

# ============================================================================
# Shared parsing and path helpers
# ============================================================================

function parse_cli(args)
    opts = Dict{String,String}()
    flags = Set{String}()
    for arg in args
        startswith(arg, "--") || continue
        parts = split(arg[3:end], "="; limit = 2)
        if length(parts) == 2
            opts[parts[1]] = parts[2]
        else
            push!(flags, parts[1])
        end
    end
    return opts, flags
end

function parse_int_list(text::String)
    vals = Int[]
    for part in split(text, ",")
        item = strip(part)
        isempty(item) && continue
        push!(vals, parse(Int, item))
    end
    isempty(vals) && throw(ArgumentError("Expected at least one integer in '$text'"))
    return vals
end

function parse_method_list(text::String)
    vals = String[]
    for part in split(text, ",")
        item = strip(part)
        isempty(item) && continue
        haskey(OC_METHOD_BY_NAME, item) || throw(ArgumentError("Unknown method '$item'"))
        push!(vals, item)
    end
    isempty(vals) && throw(ArgumentError("Expected at least one method in '$text'"))
    return vals
end

parse_symbol_option(text::String) = startswith(text, ":") ? Symbol(text[2:end]) : Symbol(text)

function round_namedtuple_values(nt::NamedTuple, digits::Int)
    digits >= 0 || throw(ArgumentError("round digits must be >= 0, got $digits"))
    vals = map(values(nt)) do v
        if v isa AbstractFloat
            vr = round(v; digits = digits)
            if digits > 0 && vr == 0.0 && v != 0.0
                return sign(v) * 10.0^(-digits)
            end
            return vr
        end
        return v
    end
    return NamedTuple{keys(nt)}(Tuple(vals))
end

function canonical_maxiter(eps::Float64)
    eps > 0 || throw(ArgumentError("eps must be > 0, got $eps"))
    return round(Int, OC_NMAX_REF * (log10(1 / eps) / log10(1 / OC_EPS_REF)))
end

# Local optimal-control outputs live under results/optimal_control/<problem>/...
result_root(spec) = joinpath(REPO_ROOT, "results", "optimal_control", spec.problem_name)
local_db_path(spec) = joinpath(result_root(spec), "experiments.db")
local_logdir(spec) = joinpath(result_root(spec), "logs")
local_figdir(spec) = joinpath(result_root(spec), "figures")
local_manifestdir(spec) = joinpath(result_root(spec), "manifests")

function control_time_grid(spec, prob::TestProblem)
    h = spec.final_time / prob.dim
    return collect(0.0:h:(spec.final_time - h))
end

exact_control(prob::TestProblem) = copy(prob.exact_x)
exact_state(spec, prob::TestProblem) = spec.state_trajectory(exact_control(prob), prob)

function ensure_local_tables!(db)
    DBInterface.execute(db, OC_WINNER_TABLE_SQL)
    return nothing
end

decode_symbol(text::AbstractString) = startswith(text, ":") ? Symbol(text[2:end]) : Symbol(text)

function parse_aefbfp_params(params_json::AbstractString)
    raw = JSON3.read(params_json, Dict{String,String})
    return (
        mu = parse(Float64, raw["mu"]),
        tau_0 = parse(Float64, raw["tau_0"]),
        xi_rule = decode_symbol(raw["xi_rule"]),
        sigma_rule = decode_symbol(raw["sigma_rule"]),
        xi_exp = parse(Float64, raw["xi_exp"]),
        sigma_exp = parse(Float64, raw["sigma_exp"]),
        sigma_scale = parse(Float64, raw["sigma_scale"]),
    )
end

# ============================================================================
# Shared method construction
# ============================================================================

function compressed_sensing_aefbfp_from_db(; allow_untuned::Bool = false,
                                           round_digits::Union{Nothing,Int} = nothing)
    isfile(CS_DB_PATH) || begin
        allow_untuned && return AEFBFP(:search_center)
        error("Compressed-sensing AEFBFP winner DB not found at $(CS_DB_PATH). Run compressed_sensing/s20_aefbfp_parameter_search.jl first.")
    end

    db = open_db(CS_DB_PATH)
    ensure_local_tables!(db)

    row = try
        DBInterface.execute(db, """
        SELECT c.params_json AS params_json
        FROM tuned_winners tw
        JOIN configs c ON c.config_hash = tw.config_hash
        WHERE tw.method = 'AEFBFP' AND tw.problem = ?
    """, ("compressed_sensing",)) |> DataFrame
    finally
        SQLite.close(db)
    end

    if nrow(row) == 0
        allow_untuned && return AEFBFP(:search_center)
        error("No compressed-sensing AEFBFP winner found in $(CS_DB_PATH). Run compressed_sensing/s20_aefbfp_parameter_search.jl first.")
    end

    params = parse_aefbfp_params(row.params_json[1])
    round_digits === nothing || (params = round_namedtuple_values(params, round_digits))
    return AEFBFP(; params...)
end

function shared_optimal_control_aefbfp(; round_digits::Union{Nothing,Int} = nothing)
    params = OC_SHARED_AEFBFP_PARAMS
    round_digits === nothing || (params = round_namedtuple_values(params, round_digits))
    return AEFBFP(; params...)
end

function build_algorithm(db, spec, method_name::AbstractString;
                         allow_untuned_aefbfp::Bool = false,
                         aefbfp_preset::Union{Nothing,Symbol} = nothing,
                         aefbfp_round_digits::Union{Nothing,Int} = nothing)
    if method_name == "AEFBFP"
        return AEFBFP(; OC_REFERENCE_AEFBFP_PARAMS...)
    end

    T = OC_METHOD_BY_NAME[method_name]
    return T(:paper)
end

function make_stopping(prob::TestProblem, eps::Float64, maxiter::Int; consec::Int = 2)
    return (
        NativeResStopping(prob.native_residual, eps; consec = consec),
        MaxIterStopping(maxiter),
        NanStopping(),
    )
end

# ============================================================================
# s20: AEFBFP parameter search
# ============================================================================

function lhs_unit(rng, n::Int, d::Int)
    design = Matrix{Float64}(undef, n, d)
    for column in 1:d
        permutation = randperm(rng, n)
        for row in 1:n
            design[row, column] = (permutation[row] - 1 + rand(rng)) / n
        end
    end
    return design
end

function sample_candidate(u)
    return (
        mu = u[1] * 0.35 + 0.03,
        tau_0 = 10.0 ^ (u[2] * 2.95 - 3.0),
        xi_rule = :power,
        sigma_rule = :power,
        xi_exp = u[3] * 1.4 + 1.05,
        sigma_exp = u[4] * 0.4 + 0.6,
        sigma_scale = 10.0 ^ (u[5] * 1.9 - 2.6),
    )
end

function candidate_score(rows)
    nconv = count(r -> r.converged, rows)
    if nconv == 0
        return (nconv = 0, med_iter = Inf, med_eval = Inf, med_cpu = Inf)
    end
    conv_rows = filter(r -> r.converged, rows)
    return (
        nconv = nconv,
        med_iter = median(Float64[r.iterations for r in conv_rows]),
        med_eval = median(Float64[r.f_evals for r in conv_rows]),
        med_cpu = median(Float64[r.cpu_time for r in conv_rows]),
    )
end

function promote_winner!(db, spec, config_hash::String, summary)
    ensure_local_tables!(db)
    DBInterface.execute(db, """
        INSERT OR REPLACE INTO tuned_winners (method, problem, config_hash, summary_json, created_at)
        VALUES (?, ?, ?, ?, ?)
    """, (
        "AEFBFP",
        spec.problem_name,
        config_hash,
        JSON3.write(Dict(
            "nconv" => summary.nconv,
            "med_iter" => summary.med_iter,
            "med_eval" => summary.med_eval,
            "med_cpu" => summary.med_cpu,
        )),
        Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"),
    ))
    return nothing
end

function read_search_config(args)
    opts, flags = parse_cli(args)
    quick = "quick" in flags
    candidates = haskey(opts, "candidates") ? parse(Int, opts["candidates"]) :
                 (quick ? 2 : OC_DEFAULT_CANDIDATES)
    dims = haskey(opts, "dims") ? parse_int_list(opts["dims"]) : [OC_REF_DIM]
    seeds = haskey(opts, "seeds") ? parse(Int, opts["seeds"]) :
            (quick ? 1 : OC_SEARCH_SEEDS)
    eps = haskey(opts, "eps") ? parse(Float64, opts["eps"]) : OC_SEARCH_EPS
    maxiter = haskey(opts, "maxiter") ? parse(Int, opts["maxiter"]) : canonical_maxiter(eps)
    consec = haskey(opts, "consec") ? parse(Int, opts["consec"]) : 2
    seed_base = haskey(opts, "seed-base") ? parse(Int, opts["seed-base"]) : 20260714

    candidates >= 1 || throw(ArgumentError("candidates must be >= 1"))
    seeds >= 1 || throw(ArgumentError("seeds must be >= 1"))

    return (
        candidates = candidates,
        dims = dims,
        seeds = seeds,
        eps = eps,
        maxiter = maxiter,
        consec = consec,
        seed_base = seed_base,
        force = "force" in flags,
        quick = quick,
    )
end

# Main search loop: sample candidate params, run them on the local problem,
# score the candidates, then promote the best hash into tuned_winners.
function parameter_search_main(spec, args = ARGS)
    cfg = read_search_config(args)
    mkpath(local_logdir(spec))
    mkpath(local_figdir(spec))

    logpath, tee, _ = setup_logging("s20_aefbfp_parameter_search"; logdir = local_logdir(spec))
    db = open_db(local_db_path(spec))
    ensure_local_tables!(db)

    try
        println(tee, "="^78)
        println(tee, "  AEFBFP parameter search: $(spec.problem_name)")
        println(tee, "="^78)
        println(tee, "  candidates  : $(cfg.candidates)")
        println(tee, "  dims        : $(join(cfg.dims, ", "))")
        println(tee, "  seeds       : $(cfg.seeds)")
        @printf(tee, "  eps         : %.1e\n", cfg.eps)
        println(tee, "  maxiter     : $(cfg.maxiter)")

        rng = MersenneTwister(cfg.seed_base)
        design = lhs_unit(rng, cfg.candidates, 5)
        run_id = "s20_" * Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
        best = nothing

        for cand_idx in 1:cfg.candidates
            params = sample_candidate(@view design[cand_idx, :])
            alg = AEFBFP(:search_center; params...)
            hash, hash_input = make_config_hash(alg, spec.problem_name, cfg.eps, cfg.maxiter)
            ensure_config!(db, alg, spec.problem_name, cfg.eps, cfg.maxiter, hash, hash_input)

            rows = NamedTuple[]
            println(tee, "\n[candidate $(cand_idx)/$(cfg.candidates)] hash=$(hash)")
            println(tee, "  params = $(params)")

            for K in cfg.dims
                prob = spec.build_problem(K; n_inits = cfg.seeds)
                for init in prob.initial_points
                    stopping = make_stopping(prob, cfg.eps, cfg.maxiter; consec = cfg.consec)
                    nrec = NativeResRecorder(prob.native_residual)

                    local result::SolverResult
                    local native_val::Float64
                    try
                        result = solve(alg, prob, copy(init.x0); stopping = stopping, observers = (nrec,))
                        native_val = nrec.value
                    catch err
                        result = make_result(
                            converged = false,
                            iterations = 0,
                            f_evals = 0,
                            cpu_time = NaN,
                            x = copy(init.x0),
                            flag = :error,
                        )
                        native_val = NaN
                        println(tee, "  K=$(K) init=$(init.label) ERROR: $(sprint(showerror, err))")
                    end

                    insert_result!(db, hash, spec.problem_name, K, init.label, init.seed_idx, run_id, result;
                                   script = "s20", native_residual = native_val, production = false)

                    push!(rows, (
                        converged = result.converged,
                        iterations = result.iterations,
                        f_evals = result.f_evals,
                        cpu_time = result.cpu_time,
                    ))

                    @printf(tee,
                            "  K=%3d  init=%-6s  conv=%-5s  iter=%5d  fe=%5d  nat=%10.3e\n",
                            K, init.label, string(result.converged), result.iterations,
                            result.f_evals, native_val)
                end
            end

            score = candidate_score(rows)
            println(tee, "  score = $(score)")

            if best === nothing
                best = (hash = hash, params = params, score = score)
            else
                lhs = (-score.nconv, score.med_iter, score.med_eval, score.med_cpu, hash)
                rhs = (-best.score.nconv, best.score.med_iter, best.score.med_eval, best.score.med_cpu, best.hash)
                lhs < rhs && (best = (hash = hash, params = params, score = score))
            end
        end

        best === nothing && error("Search produced no candidate.")
        promote_winner!(db, spec, best.hash, best.score)

        println(tee, "\n--- promoted winner ---")
        println(tee, "  hash   = $(best.hash)")
        println(tee, "  params = $(best.params)")
        println(tee, "  score  = $(best.score)")
    finally
        teardown_logging(tee, logpath)
        SQLite.close(db)
    end

    return nothing
end

function read_benchmark_config(args)
    opts, flags = parse_cli(args)
    quick = "quick" in flags

    dims = haskey(opts, "dims") ? parse_int_list(opts["dims"]) : (quick ? [OC_REF_DIM] : OC_DEFAULT_DIMS)
    methods = haskey(opts, "methods") ? parse_method_list(opts["methods"]) : [name(T) for T in OC_METHOD_TYPES]
    initial_points = haskey(opts, "initial-points") ? parse(Int, opts["initial-points"]) : (quick ? 1 : OC_BENCH_INITS)
    eps = haskey(opts, "eps") ? parse(Float64, opts["eps"]) : OC_EPS_REF
    maxiter = haskey(opts, "maxiter") ? parse(Int, opts["maxiter"]) : canonical_maxiter(eps)
    consec = haskey(opts, "consec") ? parse(Int, opts["consec"]) : 2
    reps = haskey(opts, "reps") ? parse(Int, opts["reps"]) : (quick ? 1 : OC_DEFAULT_REPS)
    aefbfp_preset = haskey(opts, "aefbfp-preset") ? parse_symbol_option(opts["aefbfp-preset"]) : nothing
    aefbfp_round_digits = haskey(opts, "aefbfp-round-digits") ? parse(Int, opts["aefbfp-round-digits"]) : nothing

    initial_points >= 1 || throw(ArgumentError("initial-points must be >= 1"))
    eps > 0 || throw(ArgumentError("eps must be > 0, got $eps"))
    maxiter >= 1 || throw(ArgumentError("maxiter must be >= 1, got $maxiter"))
    consec >= 1 || throw(ArgumentError("consec must be >= 1, got $consec"))
    reps >= 1 || throw(ArgumentError("reps must be >= 1, got $reps"))
    aefbfp_preset === nothing || haskey(AEFBFP_PRESETS, aefbfp_preset) ||
        throw(ArgumentError("Unknown AEFBFP preset :$(aefbfp_preset)."))
    aefbfp_round_digits === nothing || aefbfp_round_digits >= 0 ||
        throw(ArgumentError("aefbfp-round-digits must be >= 0, got $aefbfp_round_digits"))

    return (
        quick = quick,
        dims = dims,
        methods = methods,
        initial_points = initial_points,
        eps = eps,
        maxiter = maxiter,
        consec = consec,
        reps = reps,
        force = "force" in flags,
        summary = "summary" in flags,
        allow_untuned_aefbfp = "allow-untuned-aefbfp" in flags,
        aefbfp_preset = aefbfp_preset,
        aefbfp_round_digits = aefbfp_round_digits,
        production = !quick,
    )
end

benchmark_result_signature(result::SolverResult) =
    (result.flag, result.iterations, result.f_evals)

"Return a representative deterministic result with the median measured CPU time."
function median_cpu_result(results::AbstractVector{<:SolverResult})
    isempty(results) && error("Cannot aggregate an empty repetition set.")
    expected = benchmark_result_signature(first(results))
    all(benchmark_result_signature(result) == expected for result in results) ||
        error("Repetition signature mismatch: expected $(expected), got $([benchmark_result_signature(r) for r in results])")

    representative = first(results)
    return make_result(
        converged = representative.converged,
        iterations = representative.iterations,
        f_evals = representative.f_evals,
        cpu_time = median(result.cpu_time for result in results),
        x = copy(representative.x),
        flag = representative.flag,
        history = copy(representative.history),
        residual = representative.residual,
        scaled_residual = representative.scaled_residual,
    )
end

"Hash the algorithm together with the definitive OC timing/stopping protocol."
function oc_config_hash(alg::AbstractAlgorithm, spec, cfg)
    _, base_input = make_config_hash(alg, spec.problem_name, cfg.eps, cfg.maxiter)
    input = string(base_input,
                   "|protocol=oc_reference_v1",
                   "|reps=", cfg.reps,
                   "|consec=", cfg.consec,
                   "|cpu=median",
                   "|warmup=2")
    return bytes2hex(sha256(input))[1:12], input
end

function warm_up_method!(alg::AbstractAlgorithm, prob::TestProblem, x0::Vector{Float64})
    solve(alg, prob, copy(x0);
          stopping = (MaxIterStopping(2), NanStopping()),
          observers = ())
    return nothing
end

function write_oc_manifest(db, spec, cfg, run_id::AbstractString, runtime,
                           prob::TestProblem, dim::Int)
    algorithms = Dict{String,String}()
    for method_name in cfg.methods
        algorithms[method_name] = sprint(show, build_algorithm(
            db, spec, method_name;
            allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
            aefbfp_preset = cfg.aefbfp_preset,
            aefbfp_round_digits = cfg.aefbfp_round_digits,
        ))
    end
    path = joinpath(local_manifestdir(spec), "K$(dim)_$(run_id).json")
    return write_run_manifest(
        path;
        runtime = runtime,
        protocol = (
            name = "oc_reference_v1",
            eps = cfg.eps,
            maxiter = cfg.maxiter,
            consecutive_hits = cfg.consec,
            repetitions = cfg.reps,
            warmup_iterations = 2,
            cpu_aggregation = "median",
            deterministic_signature = ["flag", "iterations", "f_evals"],
        ),
        seeds = prob.metadata.seeds,
        hashes = prob.metadata.hashes,
        parameters = (dimension = dim, algorithms = algorithms),
        project_manifest = joinpath(REPO_ROOT, "Manifest.toml"),
    )
end

# ============================================================================
# s30: Benchmark helpers
# ============================================================================

function current_benchmark_hashes(db, spec; production::Bool, eps::Float64, maxiter::Int)
    df = DBInterface.execute(db, """
        SELECT c.method AS method, r.config_hash AS config_hash, c.created_at AS created_at
        FROM results r
        JOIN configs c ON c.config_hash = r.config_hash
        WHERE r.script = 's30'
          AND r.production = ?
          AND r.problem = ?
          AND c.eps = ?
          AND c.maxiter = ?
        GROUP BY c.method, r.config_hash
    """, (production ? 1 : 0, spec.problem_name, eps, maxiter)) |> DataFrame

    latest = Dict{String,Tuple{String,String}}()
    for row in eachrow(df)
        method = String(row.method)
        created_at = String(row.created_at)
        hash = String(row.config_hash)
        if !haskey(latest, method) || created_at > latest[method][1]
            latest[method] = (created_at, hash)
        end
    end
    return Set(v[2] for v in values(latest))
end

function load_result_rows(db, spec; production::Bool, eps::Float64, maxiter::Int)
    hashes = collect(current_benchmark_hashes(db, spec; production = production, eps = eps, maxiter = maxiter))
    isempty(hashes) && return DataFrame()

    placeholders = join(fill("?", length(hashes)), ", ")
    params = Any[production ? 1 : 0, spec.problem_name]
    append!(params, hashes)

    sql = """
        SELECT c.method AS method,
               r.dimension AS dim,
               r.init_point AS init_point,
               r.seed_idx AS seed_idx,
               r.converged AS converged,
               r.iterations AS iterations,
               r.f_evals AS f_evals,
               r.cpu_time AS cpu_time,
               r.flag AS flag,
               r.native_residual AS native_residual
        FROM results r
        JOIN configs c ON c.config_hash = r.config_hash
        WHERE r.script = 's30'
          AND r.production = ?
          AND r.problem = ?
          AND r.config_hash IN ($placeholders)
    """
    return DBInterface.execute(db, sql, Tuple(params)) |> DataFrame
end

function load_history_rows(db, spec; production::Bool, eps::Float64, maxiter::Int, dim::Int = OC_REF_DIM, seed_idx::Int = OC_REF_INIT)
    hashes = collect(current_benchmark_hashes(db, spec; production = production, eps = eps, maxiter = maxiter))
    isempty(hashes) && return DataFrame()

    placeholders = join(fill("?", length(hashes)), ", ")
    params = Any[production ? 1 : 0, spec.problem_name, dim, seed_idx]
    append!(params, hashes)

    sql = """
        SELECT c.method AS method,
               h.k AS k,
               h.residual AS residual,
               h.config_hash AS config_hash
        FROM history h
        JOIN configs c ON c.config_hash = h.config_hash
        WHERE h.script = 's30'
          AND h.production = ?
          AND h.problem = ?
          AND h.dimension = ?
          AND h.seed_idx = ?
          AND h.config_hash IN ($placeholders)
        ORDER BY c.method, h.k
    """
    return DBInterface.execute(db, sql, Tuple(params)) |> DataFrame
end

function case_metric_summary(df, method::String, dim::Int)
    sub = df[(df.method .== method) .& (df.dim .== dim), :]
    nconv = sum(Int.(sub.converged) .== 1)
    ntot = nrow(sub)
    solved = sub[Int.(sub.converged) .== 1, :]
    if nrow(solved) == 0
        return (nconv = nconv, ntot = ntot, iter = Inf, feval = Inf, cpu = Inf)
    end
    return (
        nconv = nconv,
        ntot = ntot,
        iter = median(Float64.(solved.iterations)),
        feval = median(Float64.(solved.f_evals)),
        cpu = median(Float64.(solved.cpu_time)),
    )
end

function print_benchmark_summary(df, tee, dims)
    println(tee, "\n--- benchmark summary (median over converged starts) ---")
    for dim in dims
        println(tee, "\n[K=$(dim)]")
        @printf(tee, "  %-8s %8s %10s %10s %10s\n", "method", "conv", "median it", "median fe", "median cpu")
        for T in OC_METHOD_TYPES
            method = name(T)
            stats = case_metric_summary(df, method, dim)
            stats.ntot == 0 && continue
            iter_text = isfinite(stats.iter) ? @sprintf("%.1f", stats.iter) : "DNC"
            fe_text = isfinite(stats.feval) ? @sprintf("%.1f", stats.feval) : "DNC"
            cpu_text = isfinite(stats.cpu) ? @sprintf("%.3f", stats.cpu) : "DNC"
            @printf(tee, "  %-8s %3d/%-3d %10s %10s %10s\n",
                    method, stats.nconv, stats.ntot, iter_text, fe_text, cpu_text)
        end
    end
end

function print_method_parameter_block(tee, db, spec, cfg)
    println(tee, "  method parameters:")
    if "AEFBFP" in cfg.methods
        if cfg.aefbfp_preset === nothing
            println(tee, "    AEFBFP source : shared optimal-control frozen set")
            println(tee, "    AEFBFP params : $(OC_SHARED_AEFBFP_PARAMS)")
        else
            params = AEFBFP_PRESETS[cfg.aefbfp_preset]
            cfg.aefbfp_round_digits === nothing || (params = round_namedtuple_values(params, cfg.aefbfp_round_digits))
            println(tee, "    AEFBFP source : preset $(cfg.aefbfp_preset)")
            println(tee, "    AEFBFP params : $(params)")
        end
    end

    for method_name in cfg.methods
        alg = build_algorithm(db, spec, method_name;
                              allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
                              aefbfp_preset = cfg.aefbfp_preset,
                              aefbfp_round_digits = cfg.aefbfp_round_digits)
        println(tee, "    $(method_name) config: $(sprint(show, alg))")
    end
    return nothing
end

function print_benchmark_banner(tee, spec, cfg, run_id::AbstractString, runtime)
    println(tee, "="^78)
    println(tee, "  benchmark: $(spec.problem_name)")
    println(tee, "="^78)
    println(tee, "  dims          : $(join(cfg.dims, ", "))")
    println(tee, "  methods       : $(join(cfg.methods, ", "))")
    println(tee, "  initial points: $(cfg.initial_points)")
    @printf(tee, "  eps           : %.1e\n", cfg.eps)
    println(tee, "  maxiter       : $(cfg.maxiter)")
    println(tee, "  repetitions   : $(cfg.reps) (median CPU; deterministic signature enforced)")
    println(tee, "  production    : $(cfg.production)")
    println(tee, "  force         : $(cfg.force)")
    println(tee, "  runtime       : Julia $(runtime.julia_version), Julia threads=$(runtime.julia_threads), BLAS threads=$(runtime.blas_threads)")
    println(tee, "  run_id        : $(run_id)")
    return nothing
end

function run_benchmark_cell(db, spec, cfg, run_id::AbstractString, prob::TestProblem,
                            dim::Int, method_name::String, init)
    alg = build_algorithm(db, spec, method_name;
                          allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
                          aefbfp_preset = cfg.aefbfp_preset,
                          aefbfp_round_digits = cfg.aefbfp_round_digits)
    hash, hash_input = oc_config_hash(alg, spec, cfg)
    ensure_config!(db, alg, spec.problem_name, cfg.eps, cfg.maxiter, hash, hash_input)

    if !cfg.force && is_done(db, hash, spec.problem_name, dim, init.label; script = "s30", production = cfg.production)
        return (status = :skipped,)
    end

    collect_hist = dim == OC_REF_DIM && init.seed_idx == OC_REF_INIT

    local result::SolverResult
    local native_residual::Float64
    local history

    try
        repetitions = SolverResult[]
        native_values = Float64[]
        history = IterRecord[]
        for rep in 1:cfg.reps
            stopping = make_stopping(prob, cfg.eps, cfg.maxiter; consec = cfg.consec)
            nrec = NativeResRecorder(prob.native_residual)
            if collect_hist && rep == 1
                hc = HistoryCallback()
                push!(repetitions, solve(alg, prob, copy(init.x0);
                                         stopping = stopping, observers = (hc, nrec)))
                history = hc.history
            else
                push!(repetitions, solve(alg, prob, copy(init.x0);
                                         stopping = stopping, observers = (nrec,)))
            end
            push!(native_values, nrec.value)
        end
        result = median_cpu_result(repetitions)
        native_residual = first(native_values)
    catch err
        history = IterRecord[]
        result = make_result(
            converged = false,
            iterations = 0,
            f_evals = 0,
            cpu_time = NaN,
            x = copy(init.x0),
            flag = :error,
        )
        native_residual = NaN
        return (
            status = :error,
            result = result,
            native_residual = native_residual,
            error_text = sprint(showerror, err),
        )
    end

    insert_result!(db, hash, spec.problem_name, dim, init.label, init.seed_idx, run_id, result;
                   script = "s30", native_residual = native_residual, production = cfg.production)
    if collect_hist && !isempty(history)
        insert_history!(db, hash, spec.problem_name, dim, init.label, init.seed_idx, history;
                        script = "s30", production = cfg.production)
    end

    return (
        status = :ran,
        result = result,
        native_residual = native_residual,
    )
end

function print_benchmark_row(tee, method_name::String, dim::Int, init, cell)
    if cell.status == :skipped
        println(tee, "  $(method_name) K=$(dim) init=$(init.label) skipped")
        return nothing
    end

    if cell.status == :error
        println(tee, "  $(method_name) K=$(dim) init=$(init.label) ERROR: $(cell.error_text)")
        return nothing
    end

    @printf(tee,
            "  %-8s K=%3d init=%-6s conv=%-5s iter=%5d fe=%5d nat=%10.3e\n",
            method_name, dim, init.label, string(cell.result.converged),
            cell.result.iterations, cell.result.f_evals, cell.native_residual)
    return nothing
end

function benchmark_main(spec, args = ARGS; script_name::AbstractString = "s30_benchmark")
    cfg = read_benchmark_config(args)
    runtime = configure_reproducible_runtime!()
    cfg.production && cfg.reps != OC_DEFAULT_REPS &&
        error("Production OC runs require exactly $(OC_DEFAULT_REPS) repetitions; got $(cfg.reps).")
    mkpath(local_logdir(spec))
    mkpath(local_figdir(spec))

    logpath, tee, _ = setup_logging(String(script_name); logdir = local_logdir(spec))
    db = open_db(local_db_path(spec))
    ensure_local_tables!(db)
    run_id = "s30_" * Dates.format(Dates.now(), "yyyymmdd_HHMMSS")

    try
        # Section 1: summary-only mode
        if cfg.summary
            df = load_result_rows(db, spec; production = cfg.production, eps = cfg.eps, maxiter = cfg.maxiter)
            if nrow(df) == 0
                println(tee, "No benchmark rows found for $(spec.problem_name).")
            else
                print_benchmark_summary(df, tee, cfg.dims)
            end
            return nothing
        end

        # Section 2: benchmark banner
        print_benchmark_banner(tee, spec, cfg, run_id, runtime)
        print_method_parameter_block(tee, db, spec, cfg)

        # Section 3: main benchmark loop
        for dim in cfg.dims
            prob = spec.build_problem(dim; n_inits = cfg.initial_points)
            manifest_path = write_oc_manifest(db, spec, cfg, run_id, runtime, prob, dim)
            println(tee, "\n[K=$(dim)]")
            println(tee, "  manifest: $(manifest_path)")

            for method_name in cfg.methods
                alg = build_algorithm(db, spec, method_name;
                                      allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
                                      aefbfp_preset = cfg.aefbfp_preset,
                                      aefbfp_round_digits = cfg.aefbfp_round_digits)
                warm_up_method!(alg, prob, first(prob.initial_points).x0)
                for init in prob.initial_points
                    cell = run_benchmark_cell(db, spec, cfg, run_id, prob, dim, method_name, init)
                    print_benchmark_row(tee, method_name, dim, init, cell)
                end
            end
        end

        # Section 4: final benchmark summary
        df = load_result_rows(db, spec; production = cfg.production, eps = cfg.eps, maxiter = cfg.maxiter)
        nrow(df) == 0 || print_benchmark_summary(df, tee, cfg.dims)
    finally
        teardown_logging(tee, logpath)
        SQLite.close(db)
    end

    return nothing
end

# Run the benchmark only when this file is the selected entry point.
if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_main(DOUBLE_INTEGRATOR_SPEC)
end
