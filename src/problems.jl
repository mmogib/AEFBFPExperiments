# Common problem containers used by the experiment families.

struct InitialPoint
    label::String
    seed_idx::Int
    x0::Vector{Float64}
end

struct TestProblem{B,R,Res,Meta}
    id::Int
    name::String
    dim::Int
    B::B
    resolvent_A::R
    native_residual::Res
    exact_x::Union{Vector{Float64},Nothing}
    initial_points::Vector{InitialPoint}
    metadata::Meta
end
