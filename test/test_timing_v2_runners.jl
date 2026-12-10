module TimingRunnerTests

using Test

const ROOT = normpath(joinpath(@__DIR__, ".."))
const RUNNERS = (
    joinpath(ROOT, "scripts", "compressed_sensing", "s35_timing_v2.jl"),
    joinpath(ROOT, "scripts", "optimal_control", "double_integrator_control", "s35_timing_v2.jl"),
    joinpath(ROOT, "scripts", "optimal_control", "harmonic_oscillator", "s35_timing_v2.jl"),
)
const TABLES = (
    joinpath(ROOT, "scripts", "compressed_sensing", "s70_tables.jl"),
    joinpath(ROOT, "scripts", "optimal_control", "double_integrator_control", "s70_tables.jl"),
    joinpath(ROOT, "scripts", "optimal_control", "harmonic_oscillator", "s70_tables.jl"),
)

@testset "timing entry points" begin
    for path in RUNNERS
        @test isfile(path)
        source = read(path, String)
        @test occursin("timing_v2", source)
        @test !occursin(r"(?m)^\s*(using|import)\s+(Plots|LaTeXStrings)", source)
    end
    common = read(joinpath(ROOT, "scripts", "optimal_control", "s35_timing_v2_common.jl"), String)
    @test occursin("warmups = 2", common)
    @test occursin("repetitions = 3", common)
    @test occursin("monitor_residual = false", common)
    for path in TABLES
        @test isfile(path)
        source = read(path, String)
        @test occursin("timing_v2_protocol_hash", source)
        @test occursin("timing_ms", source)
        @test !occursin(r"(?m)^\s*(using|import)\s+(Plots|LaTeXStrings)", source)
    end
end

end
