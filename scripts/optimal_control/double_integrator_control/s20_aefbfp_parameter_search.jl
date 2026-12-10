include(joinpath(@__DIR__, "s30_benchmark.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    parameter_search_main(DOUBLE_INTEGRATOR_SPEC)
end
