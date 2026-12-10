# Literature parameter presets used by the reported comparisons.

const VAFBS_PRESETS = Dict{Symbol,NamedTuple}(
    :paper => (
        delta=0.5, ell=0.5, mu=0.5, gamma=1.0,
        alpha_rule=:c_over_n, alpha_scale=0.01, f_scale=0.9,
    ),
)

const MDITSM_PRESETS = Dict{Symbol,NamedTuple}(
    :paper => (
        mu=0.9, lambda_1=0.1,
        alpha_rule=:one_minus_scale_over_base_pow_n,
        alpha_scale=1.0, alpha_base=10.0,
        beta_rule=:cap_minus_inv_n_plus_shift,
        beta_cap=0.1, beta_shift=1000.0,
        theta_rule=:cap_minus_inv_n_plus_shift,
        theta_cap=0.45, theta_shift=1000.0,
        mu_rule=:scale_over_n_pow, mu_scale=1.0, mu_exp=2.0,
        p_rule=:scale_over_n_pow, p_scale=1.0, p_exp=2.0,
    ),
)

const RFBSM_PRESETS = Dict{Symbol,NamedTuple}(
    :paper => (lambda_0=1.0, theta=1.0, mu=0.9),
)

# The admissible inertial parameter follows the assumptions of
# Cholamjiak et al. (2021).
const IRFBSM_PRESETS = Dict{Symbol,NamedTuple}(
    :paper => (lambda_0=1.0, theta=1.0, mu=0.9, alpha=0.04),
)

# Parameters of Izuchukwu et al. (2023).
const IFRAB_PRESETS = Dict{Symbol,NamedTuple}(
    :paper => (
        delta_0=0.1, delta_1=0.3, rbar=0.3, vartheta_bar=0.04,
        sigma_rule=:izuchukwu_sigma,
        c_rule=:inv_n_sq_plus_1,
        vartheta_rule=:n_over_n_plus_1,
    ),
)
