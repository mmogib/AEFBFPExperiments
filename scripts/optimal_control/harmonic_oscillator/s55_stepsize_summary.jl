# ============================================================================
# s55_stepsize_summary.jl
# ============================================================================
# Report terminal and maximum stepsizes for the harmonic-oscillator benchmark.
# The default protocol uses K = 50, 100, 200, all six methods, and ten starts.
#
# Run from the repository root with one Julia thread:
#   julia --project=. scripts/optimal_control/harmonic_oscillator/s55_stepsize_summary.jl --quick
#   julia --project=. scripts/optimal_control/harmonic_oscillator/s55_stepsize_summary.jl
# ============================================================================

include(joinpath(@__DIR__, "s30_benchmark.jl"))

const STEP_ROOT = joinpath(result_root(HARMONIC_OSCILLATOR_SPEC), "stepsizes")

function stepsize_summary_main(args = ARGS)
    cfg = read_benchmark_config(args)
    runtime = configure_reproducible_runtime!()
    outdir = cfg.quick ? joinpath(STEP_ROOT, "quick") : STEP_ROOT
    mkpath(outdir)
    logpath, tee, _ = setup_logging("s55_stepsize_summary"; logdir = local_logdir(HARMONIC_OSCILLATOR_SPEC))
    rows = NamedTuple[]

    try
        println(tee, "="^78)
        println(tee, "  Harmonic oscillator: stepsize summary")
        println(tee, "="^78)
        println(tee, "  dimensions : $(join(cfg.dims, ", "))")
        println(tee, "  methods    : $(join(cfg.methods, ", "))")
        println(tee, "  starts     : $(cfg.initial_points)")
        println(tee, "  tolerance  : $(cfg.eps)")
        println(tee, "  maxiter    : $(cfg.maxiter)")
        println(tee, "  runtime    : $(runtime)")

        for K in cfg.dims
            prob = HARMONIC_OSCILLATOR_SPEC.build_problem(K; n_inits = cfg.initial_points)
            algorithms = Dict{String,String}()
            for method in cfg.methods
                algorithms[method] = sprint(show, build_algorithm(
                    nothing,
                    HARMONIC_OSCILLATOR_SPEC,
                    method;
                    allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
                    aefbfp_preset = cfg.aefbfp_preset,
                    aefbfp_round_digits = cfg.aefbfp_round_digits,
                ))
            end
            manifest_name = cfg.quick ? "stepsize_quick_K$(K).json" : "stepsize_K$(K).json"
            manifest_path = joinpath(local_manifestdir(HARMONIC_OSCILLATOR_SPEC), manifest_name)
            write_run_manifest(manifest_path;
                runtime = runtime,
                protocol = (
                    name = "harmonic_oscillator_stepsize_v1",
                    dimension = K,
                    tolerance = cfg.eps,
                    maxiter = cfg.maxiter,
                    consecutive_hits = cfg.consec,
                    starts = cfg.initial_points,
                    reported_values = ["terminal_step", "largest_step"],
                ),
                seeds = prob.metadata.seeds,
                hashes = prob.metadata.hashes,
                parameters = algorithms,
                project_manifest = joinpath(REPO_ROOT, "Manifest.toml"),
            )
            println(tee, "\nK=$K")
            println(tee, "  manifest: $(manifest_path)")

            for method in cfg.methods
                alg = build_algorithm(
                    nothing,
                    HARMONIC_OSCILLATOR_SPEC,
                    method;
                    allow_untuned_aefbfp = cfg.allow_untuned_aefbfp,
                    aefbfp_preset = cfg.aefbfp_preset,
                    aefbfp_round_digits = cfg.aefbfp_round_digits,
                )
                for init in prob.initial_points
                    history = HistoryCallback()
                    result = solve(
                        alg,
                        prob,
                        copy(init.x0);
                        stopping = make_stopping(prob, cfg.eps, cfg.maxiter; consec = cfg.consec),
                        observers = (history,),
                        record_elapsed = false,
                    )
                    isempty(history.history) && error(
                        "No iteration history for K=$K, method=$method, start=$(init.seed_idx)",
                    )
                    terminal_step = last(history.history).step_size
                    largest_step = maximum(record.step_size for record in history.history)
                    push!(rows, (
                        K = K,
                        method = method,
                        start = init.seed_idx,
                        flag = string(result.flag),
                        iterations = result.iterations,
                        f_evals = result.f_evals,
                        terminal_step = terminal_step,
                        largest_step = largest_step,
                    ))
                    @printf(tee, "  %-7s start=%2d flag=%-9s terminal=%12.9f maximum=%12.9f\n",
                            method, init.seed_idx, string(result.flag), terminal_step, largest_step)
                end
            end
        end

        detail = DataFrame(rows)
        summary_rows = NamedTuple[]
        for group in groupby(detail, [:K, :method])
            push!(summary_rows, (
                K = group.K[1],
                method = group.method[1],
                starts = nrow(group),
                converged = count(==("converged"), group.flag),
                min_terminal_step = minimum(group.terminal_step),
                max_terminal_step = maximum(group.terminal_step),
                largest_step_over_starts = maximum(group.largest_step),
            ))
        end
        summary = DataFrame(summary_rows)
        detail_path = joinpath(outdir, "stepsize_per_start.csv")
        summary_path = joinpath(outdir, "stepsize_summary.csv")
        CSV.write(detail_path, detail)
        CSV.write(summary_path, summary)
        println(tee, "\nOutputs written to $(outdir)")
    finally
        teardown_logging(tee, logpath)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    stepsize_summary_main()
end
