# ============================================================================
# s55_matched_tolerance.jl
# ============================================================================
#
# Purpose
#   Rerun the compressed-sensing benchmark using a common optimality residual
#   as the stopping criterion. The same accuracy levels are used for all
#   methods.
#
# Common stopping residual
#   r(x) = || x - prox_{gamma*||.||_1}( x - C'(C x - y) ) ||,
#   which is the LASSO fixed-point residual with a unit forward step
#   (= 1/L, since C has orthonormal rows and L = ||C||^2 = 1).
#
#   A run stops when r(x_n) <= 1e-5 for two consecutive iterations or when
#   the iteration limit is reached (default: 10000).
#
# Matched tolerances
#   During each run, record the first iteration at which r(x_n) <= tol for
#   two consecutive iterations, for tol = 1e-3, 1e-4, and 1e-5. Also record
#   the number of forward evaluations at each tolerance.
#
# Evaluation counting
#   The residual is computed directly using prob.B(x). These monitoring
#   evaluations are not included in the F-evaluation counts; the solvers
#   count only algorithmic evaluations made through algorithm_B!.
#
# Elapsed time at each tolerance
#   Measure elapsed wall-clock time in a separate replay without residual monitoring.
#   For each tolerance, run the solver with MaxIterStopping(k_tol), set
#   monitor_residual = false, perform one warm-up run, and then use three
#   timed repetitions. Report the median time.
#
#   The replay must reproduce the same iteration and F-evaluation counts.
#   Otherwise, the script stops with an error.
#
# Instances and parameters
#   Use exactly the same instances and parameters as in s30_benchmark.jl:
#   build_reference_problem, the published seeds, ten starting points,
#   gamma = 1e-3, REFERENCE_AEFBFP_PARAMS, and the :paper presets.
#
# Output directory
#   results/compressed_sensing/matched_tolerance/
#
#   per_start.csv
#       One row for each case, method, start, and tolerance.
#
#   summary.csv
#       Solved counts and median values for each case, method, and tolerance.
#
#   table_matched_tolerance.tex
#       LaTeX rows matching the reported comparison table.
#
#   history_start1.csv
#       Residual history for start 1 across all cases and methods.
#
# How to run from the repository root (single thread)
#   julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl --quick
#   julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl
#   julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl --maxiter=20000
#   julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl --cases=M256_N512_k30 --methods=AEFBFP,IFRAB
#   julia --project=. scripts/compressed_sensing/s55_matched_tolerance.jl --no-timing   # skip elapsed-time replays
# ============================================================================

include(joinpath(@__DIR__, "s30_benchmark.jl"))

const MT_ROOT = joinpath(RESULT_ROOT, "matched_tolerance")
const MT_TOLS = (1.0e-3, 1.0e-4, 1.0e-5)
const MT_STOP_TOL = 1.0e-5
const MT_CONSEC = 2
const MT_MAXITER_DEFAULT = 10_000
const MT_TIMING_REPS = 3

# ----------------------------------------------------------------------------
# Common-residual stopping callback that also records first sustained hits
# ----------------------------------------------------------------------------

"Unit-step LASSO fixed-point residual; uses prob.B directly (not counted)."
function mt_common_residual(x::Vector{Float64}, prob::TestProblem)
    Bx = prob.B(x)
    return norm(x .- prob.resolvent_A(x .- Bx, 1.0))
end

mutable struct MatchedToleranceStopping <: AbstractStoppingCallback
    prob::TestProblem
    tols::Vector{Float64}
    stop_tol::Float64
    consec::Int
    streak::Vector{Int}
    hit_iter::Vector{Int}        # 0 = not reached
    hit_fevals::Vector{Int}
    hit_mse::Vector{Float64}
    hit_objective::Vector{Float64}
    keep_history::Bool
    history::Vector{Float64}
    last_residual::Float64
end

function MatchedToleranceStopping(prob::TestProblem; tols = MT_TOLS,
                                  stop_tol::Float64 = MT_STOP_TOL,
                                  consec::Int = MT_CONSEC,
                                  keep_history::Bool = false)
    n = length(tols)
    return MatchedToleranceStopping(prob, collect(Float64, tols), stop_tol, consec,
                                    zeros(Int, n), zeros(Int, n), zeros(Int, n),
                                    fill(NaN, n), fill(NaN, n),
                                    keep_history, Float64[], NaN)
end

function check_stop(cb::MatchedToleranceStopping, state::SolverState)
    r = mt_common_residual(state.x, cb.prob)
    cb.last_residual = r
    cb.keep_history && push!(cb.history, r)
    isfinite(r) || return (true, :nan)
    for i in eachindex(cb.tols)
        cb.hit_iter[i] > 0 && continue
        if r <= cb.tols[i]
            cb.streak[i] += 1
            if cb.streak[i] >= cb.consec
                cb.hit_iter[i] = state.k
                cb.hit_fevals[i] = state.f_evals
                cb.hit_mse[i] = reconstruction_mse(state.x, cb.prob.metadata.x_star)
                cb.hit_objective[i] = cs_objective(state.x, cb.prob)
            end
        else
            cb.streak[i] = 0
        end
    end
    i_stop = findfirst(==(cb.stop_tol), cb.tols)
    if i_stop !== nothing && cb.hit_iter[i_stop] > 0
        return (true, :converged)
    end
    return (false, :none)
end

# ----------------------------------------------------------------------------
# Monitoring-free elapsed-time replay to a given iteration count
# ----------------------------------------------------------------------------

function mt_replay_elapsed_ms(alg, prob::TestProblem, x0::Vector{Float64},
                              k::Int, expected_fevals::Int; reps::Int = MT_TIMING_REPS)
    k >= 1 || return NaN
    run_once() = solve(alg, prob, copy(x0);
                       stopping = (MaxIterStopping(k),), observers = (),
                       monitor_residual = false, record_elapsed = false)
    res = run_once()   # warm-up + signature check
    (res.iterations == k && res.f_evals == expected_fevals) || error(
        "replay mismatch for $(name(typeof(alg))): expected (k=$k, F=$expected_fevals), " *
        "got (k=$(res.iterations), F=$(res.f_evals))")
    times = Float64[]
    for _ in 1:reps
        t0 = time_ns()
        r = run_once()
        push!(times, (time_ns() - t0) / 1.0e6)
        (r.iterations == k && r.f_evals == expected_fevals) ||
            error("replay signature changed between repetitions")
    end
    return median(times)
end

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------

function mt_config(args)
    opts, flags = parse_cli(args)
    quick = "quick" in flags
    cases = haskey(opts, "cases") ? parse_case_list(opts["cases"]) :
            [c.problem for c in DEFAULT_CASES]
    methods = haskey(opts, "methods") ? parse_method_list(opts["methods"]) :
              [name(T) for T in METHOD_TYPES]
    starts = haskey(opts, "starts") ? parse(Int, opts["starts"]) : DEFAULT_INITIAL_POINTS
    maxiter = haskey(opts, "maxiter") ? parse(Int, opts["maxiter"]) : MT_MAXITER_DEFAULT
    timing = !("no-timing" in flags)
    if quick
        cases = [first(cases)]
        starts = 2
        maxiter = min(maxiter, 3000)
    end
    1 <= starts <= DEFAULT_INITIAL_POINTS || error("starts must be in 1:$(DEFAULT_INITIAL_POINTS)")
    maxiter >= 1 || error("maxiter must be positive")
    return (quick = quick, cases = cases, methods = methods, starts = starts,
            maxiter = maxiter, timing = timing)
end

# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

function mt_main(args = ARGS)
    runtime = configure_reproducible_runtime!()
    cfg = mt_config(args)
    outdir = cfg.quick ? joinpath(MT_ROOT, "quick") : MT_ROOT
    mkpath(outdir)
    logpath, tee, _ = setup_logging("s55_matched_tolerance"; logdir = LOGDIR)

    per_start = NamedTuple[]
    history_rows = NamedTuple[]
    try
        println(tee, "="^78)
        println(tee, "  Compressed sensing: matched-tolerance rerun (common residual)")
        println(tee, "="^78)
        println(tee, "  cases    : $(join(cfg.cases, ", "))")
        println(tee, "  methods  : $(join(cfg.methods, ", "))")
        println(tee, "  starts   : $(cfg.starts)")
        println(tee, "  maxiter  : $(cfg.maxiter)")
        println(tee, "  tols     : $(MT_TOLS)  (stop at $(MT_STOP_TOL), $(MT_CONSEC) consecutive)")
        println(tee, "  aefbfp   : $(REFERENCE_AEFBFP_PARAMS)")
        println(tee, "  runtime  : $(runtime)")

        for case_id in cfg.cases
            case_index = findfirst(c -> c.problem == case_id, DEFAULT_CASES)
            case_index === nothing && error("unknown case: $case_id")
            case = DEFAULT_CASES[case_index]
            prob = build_reference_problem(case; case_index = case_index,
                                            gamma = GAMMA_REF,
                                            n_inits = DEFAULT_INITIAL_POINTS)
            parameters = Dict{String,Any}()
            for method in cfg.methods
                alg_for_manifest = build_algorithm(nothing, method)
                parameters[method] = Dict(
                    string(field) => repr(getfield(alg_for_manifest, field))
                    for field in fieldnames(typeof(alg_for_manifest))
                )
            end
            manifest_name = cfg.quick ? "matched_quick_$(case_id).json" : "matched_$(case_id).json"
            manifest_path = joinpath(RESULT_ROOT, "manifests", manifest_name)
            write_run_manifest(manifest_path;
                runtime = runtime,
                protocol = (
                    name = "compressed_sensing_matched_tolerance_v1",
                    case = case_id,
                    dimensions = (M = case.M, N = case.N, k = case.k),
                    gamma = GAMMA_REF,
                    residual = "unit_step_lasso_fixed_point",
                    tolerances = collect(MT_TOLS),
                    consecutive_hits = MT_CONSEC,
                    maxiter = cfg.maxiter,
                    starts = cfg.starts,
                    monitoring_evaluations_counted = false,
                    elapsed_timing_repetitions = cfg.timing ? MT_TIMING_REPS : 0,
                ),
                seeds = prob.metadata.seeds,
                hashes = prob.metadata.hashes,
                parameters = parameters,
                project_manifest = joinpath(REPO_ROOT, "Manifest.toml"),
            )
            println(tee, "\n[$(case_id)]  $(case_title(case))")
            println(tee, "  manifest: $(manifest_path)")

            for method in cfg.methods
                alg = build_algorithm(nothing, method)
                # warm-up compile
                solve(alg, prob, copy(prob.initial_points[1].x0);
                      stopping = (MaxIterStopping(2),), observers = (),
                      monitor_residual = false, record_elapsed = false)

                for init in prob.initial_points[1:cfg.starts]
                    cb = MatchedToleranceStopping(prob; keep_history = (init.seed_idx == 1))
                    result = solve(alg, prob, copy(init.x0);
                                   stopping = (cb, MaxIterStopping(cfg.maxiter)),
                                   observers = (), monitor_residual = false,
                                   record_elapsed = false)

                    for (i, tol) in enumerate(MT_TOLS)
                        reached = cb.hit_iter[i] > 0
                        elapsed_ms = (reached && cfg.timing) ?
                            mt_replay_elapsed_ms(alg, prob, init.x0, cb.hit_iter[i], cb.hit_fevals[i]) : missing
                        push!(per_start, (
                            case = case_id, method = method, start = init.seed_idx,
                            tol = tol, reached = reached,
                            iterations = reached ? cb.hit_iter[i] : missing,
                            f_evals = reached ? cb.hit_fevals[i] : missing,
                            elapsed_ms = elapsed_ms,
                            mse = reached ? cb.hit_mse[i] : missing,
                            objective = reached ? cb.hit_objective[i] : missing,
                            final_flag = string(result.flag),
                            final_iterations = result.iterations,
                            final_residual = cb.last_residual,
                        ))
                    end
                    if init.seed_idx == 1
                        for (k, r) in enumerate(cb.history)
                            push!(history_rows, (case = case_id, method = method, k = k, residual = r))
                        end
                    end
                    @printf(tee, "  %-7s %-6s flag=%-9s it=%6d  k(1e-3)=%6s k(1e-4)=%6s k(1e-5)=%6s  r_end=%.2e\n",
                            method, init.label, string(result.flag), result.iterations,
                            cb.hit_iter[1] > 0 ? string(cb.hit_iter[1]) : "DNC",
                            cb.hit_iter[2] > 0 ? string(cb.hit_iter[2]) : "DNC",
                            cb.hit_iter[3] > 0 ? string(cb.hit_iter[3]) : "DNC",
                            cb.last_residual)
                end
            end
        end

        df = DataFrame(per_start)
        CSV.write(joinpath(outdir, "per_start.csv"), df)
        CSV.write(joinpath(outdir, "history_start1.csv"), DataFrame(history_rows))

        summary = mt_summary(df, cfg)
        CSV.write(joinpath(outdir, "summary.csv"), summary)
        mt_write_latex(summary, joinpath(outdir, "table_matched_tolerance.tex"), cfg)
        mt_print_summary(summary, tee)
        println(tee, "\nOutputs written to $(outdir)")
    finally
        teardown_logging(tee, logpath)
    end
    return nothing
end

function mt_summary(df::DataFrame, cfg)
    rows = NamedTuple[]
    for case_id in cfg.cases, tol in MT_TOLS, method in cfg.methods
        sub = df[(df.case .== case_id) .& (df.method .== method) .& (df.tol .== tol), :]
        nrow(sub) == 0 && continue
        ok = sub[sub.reached, :]
        n = nrow(ok)
        med(v) = n == 0 ? missing : median(Float64.(collect(skipmissing(v))))
        push!(rows, (case = case_id, tol = tol, method = method,
                     solved = n, total = nrow(sub),
                     med_iterations = med(ok.iterations),
                     med_f_evals = med(ok.f_evals),
                     med_elapsed_ms = n == 0 || all(ismissing, ok.elapsed_ms) ? missing : med(ok.elapsed_ms),
                     med_mse = med(ok.mse)))
    end
    return DataFrame(rows)
end

function mt_print_summary(s::DataFrame, io)
    println(io, "\n--- matched-tolerance summary (medians over solved starts) ---")
    @printf(io, "  %-15s %-6s %-7s %7s %10s %10s %10s %11s\n",
            "case", "tol", "method", "solved", "iter", "F-evals", "Elapsed(ms)", "MSE")
    for r in eachrow(s)
        if r.solved == 0
            @printf(io, "  %-15s %-6.0e %-7s %3d/%-3d %10s %10s %10s %11s\n",
                    r.case, r.tol, r.method, r.solved, r.total, "DNC", "DNC", "DNC", "DNC")
        else
            @printf(io, "  %-15s %-6.0e %-7s %3d/%-3d %10.1f %10.1f %10s %11.3e\n",
                    r.case, r.tol, r.method, r.solved, r.total, r.med_iterations,
                    r.med_f_evals,
                    ismissing(r.med_elapsed_ms) ? "-" : @sprintf("%.2f", r.med_elapsed_ms),
                    r.med_mse)
        end
    end
end

"LaTeX rows: one block per case, one row per method, columns per tolerance."
function mt_write_latex(s::DataFrame, path::String, cfg)
    open(path, "w") do io
        println(io, "% Auto-generated by s55_matched_tolerance.jl.")
        println(io, "% Columns: case, method, then solved/total and median F-evals at each tolerance.")
        for case_id in cfg.cases
            case_index = findfirst(c -> c.problem == case_id, DEFAULT_CASES)
            case_index === nothing && error("unknown case: $case_id")
            for method in cfg.methods
                cells = String[string(case_index), "\\" * method]
                for tol in MT_TOLS
                    r = s[(s.case .== case_id) .& (s.method .== method) .& (s.tol .== tol), :]
                    if nrow(r) == 0 || r.solved[1] == 0
                        push!(cells, "0/$(nrow(r) == 0 ? cfg.starts : r.total[1])", "DNC")
                    else
                        push!(cells, "$(r.solved[1])/$(r.total[1])",
                              @sprintf("%.1f", r.med_f_evals[1]))
                    end
                end
                println(io, join(cells, " & "), " \\\\")
            end
            case_id == last(cfg.cases) || println(io, "\\midrule")
        end
    end
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    mt_main()
end
