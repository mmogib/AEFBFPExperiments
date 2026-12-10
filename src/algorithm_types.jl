# Algorithm descriptors and reproducible parameter constructors.

abstract type AbstractAlgorithm end
function name end
name(alg::AbstractAlgorithm) = name(typeof(alg))
function version end
version(alg::AbstractAlgorithm) = version(typeof(alg))
function solve end

struct AEFBFP <: AbstractAlgorithm
    mu::Float64
    tau_0::Float64
    xi_rule::Symbol
    sigma_rule::Symbol
    xi_exp::Float64
    sigma_exp::Float64
    sigma_scale::Float64
    function AEFBFP(; mu::Float64, tau_0::Float64, xi_rule::Symbol,
                    sigma_rule::Symbol, xi_exp::Float64, sigma_exp::Float64,
                    sigma_scale::Float64)
        new(mu, tau_0, xi_rule, sigma_rule, xi_exp, sigma_exp, sigma_scale)
    end
end

const AEFBFP_PRESETS = Dict{Symbol,NamedTuple}(
    :reference => (mu=0.32, tau_0=0.05, xi_rule=:power, sigma_rule=:power,
                   xi_exp=1.11, sigma_exp=0.97, sigma_scale=0.024),
    :search_center => (mu=0.35, tau_0=0.1, xi_rule=:power, sigma_rule=:power,
                       xi_exp=2.0, sigma_exp=1.0, sigma_scale=1.0),
)
function AEFBFP(preset::Symbol; kwargs...)
    haskey(AEFBFP_PRESETS, preset) ||
        throw(ArgumentError("Unknown AEFBFP preset :$preset. Known: $(join(sort(collect(keys(AEFBFP_PRESETS))), ", "))"))
    AEFBFP(; merge(AEFBFP_PRESETS[preset], NamedTuple(kwargs))...)
end
name(::Type{AEFBFP}) = "AEFBFP"
version(::Type{AEFBFP}) = v"1.1.0"

struct VAFBS <: AbstractAlgorithm
    delta::Float64
    ell::Float64
    mu::Float64
    gamma::Float64
    alpha_rule::Symbol
    alpha_scale::Float64
    f_scale::Float64

    function VAFBS(; delta::Float64, ell::Float64, mu::Float64, gamma::Float64,
                   alpha_rule::Symbol, alpha_scale::Float64, f_scale::Float64)
        return new(delta, ell, mu, gamma, alpha_rule, alpha_scale, f_scale)
    end
end

# VAFBS_PRESETS moved to configs/baseline_parameters.jl
# (loaded via includes.jl); the T(:preset) constructor below resolves it at call time.

function VAFBS(preset::Symbol; kwargs...)
    haskey(VAFBS_PRESETS, preset) ||
        throw(ArgumentError("Unknown VAFBS preset :$preset. Known: $(join(sort(collect(keys(VAFBS_PRESETS))), ", "))"))
    return VAFBS(; merge(VAFBS_PRESETS[preset], NamedTuple(kwargs))...)
end

name(::Type{VAFBS})    = "VAFBS"
version(::Type{VAFBS}) = v"1.0.0"

struct MDITSM <: AbstractAlgorithm
    mu::Float64
    lambda_1::Float64
    alpha_rule::Symbol
    alpha_scale::Float64
    alpha_base::Float64
    beta_rule::Symbol
    beta_cap::Float64
    beta_shift::Float64
    theta_rule::Symbol
    theta_cap::Float64
    theta_shift::Float64
    mu_rule::Symbol
    mu_scale::Float64
    mu_exp::Float64
    p_rule::Symbol
    p_scale::Float64
    p_exp::Float64

    function MDITSM(; mu::Float64, lambda_1::Float64,
                    alpha_rule::Symbol, alpha_scale::Float64, alpha_base::Float64,
                    beta_rule::Symbol, beta_cap::Float64, beta_shift::Float64,
                    theta_rule::Symbol, theta_cap::Float64, theta_shift::Float64,
                    mu_rule::Symbol, mu_scale::Float64, mu_exp::Float64,
                    p_rule::Symbol, p_scale::Float64, p_exp::Float64)
        return new(mu, lambda_1,
                   alpha_rule, alpha_scale, alpha_base,
                   beta_rule, beta_cap, beta_shift,
                   theta_rule, theta_cap, theta_shift,
                   mu_rule, mu_scale, mu_exp,
                   p_rule, p_scale, p_exp)
    end
end

# MDITSM_PRESETS moved to configs/baseline_parameters.jl
# (loaded via includes.jl); the T(:preset) constructor below resolves it at call time.

function MDITSM(preset::Symbol; kwargs...)
    haskey(MDITSM_PRESETS, preset) ||
        throw(ArgumentError("Unknown MDITSM preset :$preset. Known: $(join(sort(collect(keys(MDITSM_PRESETS))), ", "))"))
    return MDITSM(; merge(MDITSM_PRESETS[preset], NamedTuple(kwargs))...)
end

name(::Type{MDITSM})    = "MDITSM"
version(::Type{MDITSM}) = v"1.0.0"

struct RFBSM <: AbstractAlgorithm
    lambda_0::Float64
    theta::Float64
    mu::Float64

    function RFBSM(; lambda_0::Float64, theta::Float64, mu::Float64)
        return new(lambda_0, theta, mu)
    end
end

# RFBSM_PRESETS moved to configs/baseline_parameters.jl
function RFBSM(preset::Symbol; kwargs...)
    haskey(RFBSM_PRESETS, preset) ||
        throw(ArgumentError("Unknown RFBSM preset :$preset. Known: $(join(sort(collect(keys(RFBSM_PRESETS))), ", "))"))
    return RFBSM(; merge(RFBSM_PRESETS[preset], NamedTuple(kwargs))...)
end

name(::Type{RFBSM})    = "RFBSM"
version(::Type{RFBSM}) = v"1.0.0"

struct IRFBSM <: AbstractAlgorithm
    lambda_0::Float64
    theta::Float64
    mu::Float64
    alpha::Float64

    function IRFBSM(; lambda_0::Float64, theta::Float64, mu::Float64, alpha::Float64)
        return new(lambda_0, theta, mu, alpha)
    end
end

# IRFBSM_PRESETS moved to configs/baseline_parameters.jl
function IRFBSM(preset::Symbol; kwargs...)
    haskey(IRFBSM_PRESETS, preset) ||
        throw(ArgumentError("Unknown IRFBSM preset :$preset. Known: $(join(sort(collect(keys(IRFBSM_PRESETS))), ", "))"))
    return IRFBSM(; merge(IRFBSM_PRESETS[preset], NamedTuple(kwargs))...)
end

name(::Type{IRFBSM})    = "IRFBSM"
version(::Type{IRFBSM}) = v"1.0.0"

struct IFRAB <: AbstractAlgorithm
    delta_0::Float64
    delta_1::Float64
    rbar::Float64
    vartheta_bar::Float64
    sigma_rule::Symbol
    c_rule::Symbol
    vartheta_rule::Symbol

    function IFRAB(; delta_0::Float64, delta_1::Float64, rbar::Float64,
                   vartheta_bar::Float64, sigma_rule::Symbol, c_rule::Symbol,
                   vartheta_rule::Symbol)
        return new(delta_0, delta_1, rbar, vartheta_bar,
                   sigma_rule, c_rule, vartheta_rule)
    end
end

# IFRAB_PRESETS moved to configs/baseline_parameters.jl
# (loaded via includes.jl); the T(:preset) constructor below resolves it at call time.

function IFRAB(preset::Symbol; kwargs...)
    haskey(IFRAB_PRESETS, preset) ||
        throw(ArgumentError("Unknown IFRAB preset :$preset. Known: $(join(sort(collect(keys(IFRAB_PRESETS))), ", "))"))
    return IFRAB(; merge(IFRAB_PRESETS[preset], NamedTuple(kwargs))...)
end

name(::Type{IFRAB})    = "IFRAB"
version(::Type{IFRAB}) = v"1.0.0"
