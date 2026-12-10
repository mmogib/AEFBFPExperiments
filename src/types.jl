# Solver results and optional per-iteration histories.

struct IterRecord
    k::Int
    f_evals::Int
    elapsed::Float64
    residual::Float64
    scaled_residual::Float64
    step_size::Float64
end

struct SolverResult
    converged::Bool
    iterations::Int
    f_evals::Int
    cpu_time::Float64
    x::Vector{Float64}
    flag::Symbol
    history::Vector{IterRecord}
    residual::Float64
    scaled_residual::Float64
end

function make_result(; converged::Bool, iterations::Int, f_evals::Int,
        cpu_time::Float64, x::Vector{Float64}, flag::Symbol,
        history::Vector{IterRecord}=IterRecord[], residual::Float64=NaN,
        scaled_residual::Float64=NaN)
    SolverResult(converged, iterations, f_evals, cpu_time, x, flag, history,
                 residual, scaled_residual)
end
