# Solver implementations for the six methods used in the experiments.

@inline function algorithm_B!(state::SolverState, B, x)
    state.f_evals += 1
    return B(x)
end

@inline function _adaptive_increment(rule::Symbol, exp::Float64, k::Int)
    rule === :power && return 1.0 / (k + 1.0)^exp
    rule === :zero  && return 0.0
    rule === :cs_inv_k_plus_100_sq && return 1.0 / (k + 100.0)^2
    throw(ArgumentError("Unknown AEFBFP delta_rule :$rule; known: :power, :zero, :cs_inv_k_plus_100_sq"))
end

@inline function _anchoring_weight(rule::Symbol, scale::Float64, exp::Float64, k::Int)
    rule === :power && return scale / (k + 2.0)^exp
    rule === :cs_inv_1000k_plus_1 && return 1.0 / (1000.0 * k + 1.0)
    rule === :log_power && return scale / (1.0 + log(k + 1.0))^exp
    throw(ArgumentError("Unknown AEFBFP sigma_rule :$rule; known: :power, :cs_inv_1000k_plus_1, :log_power"))
end

@inline function _ifrab_sigma(rule::Symbol, n::Int)
    rule === :izuchukwu_sigma && return 0.005 / (3n + 25000)
    throw(ArgumentError("Unknown IFRAB sigma_rule :$rule; known: :izuchukwu_sigma"))
end

@inline function _ifrab_c(rule::Symbol, n::Int)
    rule === :inv_n_sq_plus_1 && return 1.0 / (n^2 + 1)
    throw(ArgumentError("Unknown IFRAB c_rule :$rule; known: :inv_n_sq_plus_1"))
end

@inline function _ifrab_vartheta(rule::Symbol, vartheta_bar::Float64, n::Int)
    rule === :n_over_n_plus_1 && return vartheta_bar * n / (n + 1)
    throw(ArgumentError("Unknown IFRAB vartheta_rule :$rule; known: :n_over_n_plus_1"))
end

@inline function _vafbs_alpha(rule::Symbol, scale::Float64, n::Int)
    rule === :c_over_n && return scale / n
    throw(ArgumentError("Unknown VAFBS alpha_rule :$rule; known: :c_over_n"))
end

@inline function _mditsm_alpha(rule::Symbol, scale::Float64, base::Float64, n::Int)
    rule === :one_minus_scale_over_base_pow_n && return 1.0 - scale / (base^n)
    throw(ArgumentError("Unknown MDITSM alpha_rule :$rule; known: :one_minus_scale_over_base_pow_n"))
end

@inline function _mditsm_beta(rule::Symbol, cap::Float64, shift::Float64, n::Int)
    rule === :cap_minus_inv_n_plus_shift && return cap - 1.0 / (shift + n)
    throw(ArgumentError("Unknown MDITSM beta_rule :$rule; known: :cap_minus_inv_n_plus_shift"))
end

@inline function _mditsm_theta(rule::Symbol, cap::Float64, shift::Float64, n::Int)
    rule === :cap_minus_inv_n_plus_shift && return cap - 1.0 / (shift + n)
    throw(ArgumentError("Unknown MDITSM theta_rule :$rule; known: :cap_minus_inv_n_plus_shift"))
end

@inline function _mditsm_mu_aux(rule::Symbol, scale::Float64, exp::Float64, n::Int)
    rule === :scale_over_n_pow && return scale / (n^exp)
    rule === :zero             && return 0.0
    throw(ArgumentError("Unknown MDITSM mu_rule :$rule; known: :scale_over_n_pow, :zero"))
end

@inline function _mditsm_p(rule::Symbol, scale::Float64, exp::Float64, n::Int)
    rule === :scale_over_n_pow && return scale / (n^exp)
    rule === :zero             && return 0.0
    throw(ArgumentError("Unknown MDITSM p_rule :$rule; known: :scale_over_n_pow, :zero"))
end

function solve(alg::AEFBFP, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    # Parameter validation (admissible parameter ranges).
    (0 < alg.mu < 0.5) ||
        throw(ArgumentError("AEFBFP requires μ ∈ (0, 1/2), got μ = $(alg.mu)."))
    alg.tau_0 > 0 ||
        throw(ArgumentError("AEFBFP: τ_0 must be > 0, got $(alg.tau_0)"))
    if alg.sigma_rule === :power
        (0 < alg.sigma_exp <= 1) ||
            throw(ArgumentError("AEFBFP: sigma_exp must be in (0, 1] for Σσ_k = ∞, got $(alg.sigma_exp)"))
        alg.sigma_scale > 0 ||
            throw(ArgumentError("AEFBFP: sigma_scale must be > 0, got $(alg.sigma_scale)"))
        σ0 = alg.sigma_scale / 2.0^alg.sigma_exp
        σ0 < 1 ||
            throw(ArgumentError("AEFBFP: require σ_0 = sigma_scale/2^sigma_exp < 1, got σ_0 = $σ0"))
    elseif alg.sigma_rule === :log_power
        alg.sigma_exp > 0 ||
            throw(ArgumentError("AEFBFP: sigma_exp must be > 0 for the :log_power rule, got $(alg.sigma_exp)"))
        (0 < alg.sigma_scale < 1) ||
            throw(ArgumentError("AEFBFP: require 0 < sigma_scale < 1 for the :log_power rule, got $(alg.sigma_scale)"))
    end
    if alg.xi_rule === :power
        alg.xi_exp > 1 ||
            throw(ArgumentError("AEFBFP: xi_exp must be > 1 for Σξ_k < ∞, got $(alg.xi_exp)"))
    end

    state   = SolverState(:AEFBFP, x0)
    t0      = time()
    x_0     = copy(x0)
    z_prev  = copy(x0)              # z_{-1} = x_0
    state.f_evals = 0
    Bz_prev = algorithm_B!(state, prob.B, z_prev) # B(z_{-1}) — first f_eval
    τ_curr  = alg.tau_0
    state.step_size = τ_curr
    for cb in observers
        on_event!(cb, state, :init)
    end

    while true
        state.x_prev = copy(state.x)

        # Extrapolation.
        σ_k = _anchoring_weight(alg.sigma_rule, alg.sigma_scale, alg.sigma_exp, state.k)
        w_k = σ_k .* x_0 .+ (1 - σ_k) .* state.x

        # Resolvent evaluation using cached Bz_prev = B(z_{k-1}).
        z_k = prob.resolvent_A(w_k .- τ_curr .* Bz_prev, τ_curr)
        Bz_k = algorithm_B!(state, prob.B, z_k)

        # Forward correction and iterate update.
        x_next = z_k .+ τ_curr .* (Bz_prev .- Bz_k)

        # Min-rule stepsize update (ξ_k = 1/(k+1)^xi_exp, summable, additive).
        Δz       = z_prev .- z_k
        ΔBz      = Bz_prev .- Bz_k
        norm_Δz  = norm(Δz)
        norm_ΔBz = norm(ΔBz)
        ξ_k      = _adaptive_increment(alg.xi_rule, alg.xi_exp, state.k)
        τ_next = norm_ΔBz > 0 ?
            min(alg.mu * norm_Δz / norm_ΔBz, τ_curr + ξ_k) :
            τ_curr + ξ_k

        state.x         = x_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = τ_next

        if monitor_residual
            # This B(x_next) is monitoring only, not an algorithm evaluation.
            Bxnext        = prob.B(x_next)
            rho           = τ_next
            prox_val      = prob.resolvent_A(x_next .- rho .* Bxnext, rho)
            Rn            = norm(x_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        state.k += 1
        for cb in observers
            on_event!(cb, state, :iter)
        end
        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        z_prev  = z_k
        Bz_prev = Bz_k
        τ_curr  = τ_next
    end

    for cb in observers
        on_event!(cb, state, :terminate)
    end
    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end
    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end

# ============================================================================

function solve(alg::VAFBS, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    alg.delta > 0 ||
        throw(ArgumentError("VAFBS: delta must be > 0, got $(alg.delta)"))
    (0 < alg.ell < 1) ||
        throw(ArgumentError("VAFBS: require 0 < ell < 1, got ell = $(alg.ell)"))
    (0 < alg.mu < 1) ||
        throw(ArgumentError("VAFBS: require 0 < mu < 1, got mu = $(alg.mu)"))
    (0 < alg.gamma < 2) ||
        throw(ArgumentError("VAFBS: require 0 < gamma < 2, got gamma = $(alg.gamma)"))
    if alg.alpha_rule === :c_over_n
        (0 < alg.alpha_scale < 1) ||
            throw(ArgumentError("VAFBS: alpha_scale must be in (0,1) for alpha_rule=:c_over_n, got $(alg.alpha_scale)"))
    end
    (0 <= alg.f_scale < 1) ||
        throw(ArgumentError("VAFBS: f_scale must be in [0,1), got $(alg.f_scale)"))

    state = SolverState(:VAFBS, x0)
    t0    = time()

    state.f_evals = 0
    Ax_curr = algorithm_B!(state, prob.B, state.x) # paper A(x_n); cached across iterations
    state.step_size = alg.delta

    for cb in observers
        on_event!(cb, state, :init)
    end

    while true
        x_n = state.x
        state.x_prev = copy(x_n)

        λ_n    = alg.delta
        y_n    = similar(x_n)
        Ay_n   = similar(x_n)
        lsiter = 0
        while true
            y_trial = prob.resolvent_A(x_n .- λ_n .* Ax_curr, λ_n)
            Ay_trial = algorithm_B!(state, prob.B, y_trial)

            diff_xy = x_n .- y_trial
            lhs = λ_n * dot(Ax_curr .- Ay_trial, diff_xy)
            rhs = alg.mu * sum(abs2, diff_xy)
            if lhs <= rhs + 1.0e-12 * max(1.0, rhs)
                y_n  = y_trial
                Ay_n = Ay_trial
                break
            end

            λ_n *= alg.ell
            lsiter += 1
            lsiter <= 200 ||
                error("VAFBS: line search did not accept within 200 reductions at iteration $(state.k + 1)")
        end

        diff_xy    = x_n .- y_n
        norm_xy_sq = sum(abs2, diff_xy)
        if norm_xy_sq == 0.0
            state.x               = copy(y_n)
            record_elapsed && (state.elapsed = time() - t0)
            state.step_size       = λ_n
            state.residual        = 0.0
            state.scaled_residual = 0.0
            state.k += 1
            for cb in observers
                on_event!(cb, state, :iter)
            end
            state.flag = :converged
            break
        end

        d_n       = diff_xy .- λ_n .* (Ax_curr .- Ay_n)
        norm_d_sq = sum(abs2, d_n)
        if norm_d_sq == 0.0
            state.x               = copy(x_n)
            record_elapsed && (state.elapsed = time() - t0)
            state.step_size       = λ_n
            state.residual        = 0.0
            state.scaled_residual = 0.0
            state.k += 1
            for cb in observers
                on_event!(cb, state, :iter)
            end
            state.flag = :converged
            break
        end

        η_n = (1 - alg.mu) * norm_xy_sq / norm_d_sq
        z_n = x_n .- (alg.gamma * η_n) .* d_n

        n   = state.k + 1
        α_n = _vafbs_alpha(alg.alpha_rule, alg.alpha_scale, n)
        x_next = (α_n * alg.f_scale) .* x_n .+ (1 - α_n) .* z_n

        state.x         = x_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = λ_n

        # This value is cached as A(x_n) for the next iteration, so it counts.
        Bxnext = algorithm_B!(state, prob.B, x_next)
        if monitor_residual
            rho           = λ_n
            prox_val      = prob.resolvent_A(x_next .- rho .* Bxnext, rho)
            Rn            = norm(x_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        state.k += 1
        for cb in observers
            on_event!(cb, state, :iter)
        end

        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        Ax_curr = Bxnext
    end

    for cb in observers
        on_event!(cb, state, :terminate)
    end

    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end

    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end

# ============================================================================
# MDITSM — Modified Tseng Splitting Method with Double Inertial Steps
#           (Wang2023 Algorithm 3.1)

function solve(alg::MDITSM, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    alg.lambda_1 > 0 ||
        throw(ArgumentError("MDITSM: lambda_1 must be > 0, got $(alg.lambda_1)"))
    (0 < alg.mu < 1) ||
        throw(ArgumentError("MDITSM: mu must be in (0, 1), got $(alg.mu)"))
    alg.alpha_base > 1 ||
        throw(ArgumentError("MDITSM: alpha_base must be > 1, got $(alg.alpha_base)"))
    (0 < alg.alpha_scale <= alg.alpha_base) ||
        throw(ArgumentError("MDITSM: require 0 < alpha_scale <= alpha_base; got alpha_scale=$(alg.alpha_scale), alpha_base=$(alg.alpha_base)"))
    (0 <= alg.beta_cap < 1) ||
        throw(ArgumentError("MDITSM: require 0 <= beta_cap < 1, got $(alg.beta_cap)"))
    alg.beta_shift > -1 ||
        throw(ArgumentError("MDITSM: beta_shift must satisfy shift > -1, got $(alg.beta_shift)"))
    (0 < alg.theta_cap <= 1) ||
        throw(ArgumentError("MDITSM: require 0 < theta_cap <= 1, got $(alg.theta_cap)"))
    alg.theta_shift > -1 ||
        throw(ArgumentError("MDITSM: theta_shift must satisfy shift > -1, got $(alg.theta_shift)"))
    if alg.mu_rule === :scale_over_n_pow
        alg.mu_scale >= 0 ||
            throw(ArgumentError("MDITSM: mu_scale must be >= 0, got $(alg.mu_scale)"))
        alg.mu_exp > 0 ||
            throw(ArgumentError("MDITSM: mu_exp must be > 0 for mu_rule=:scale_over_n_pow, got $(alg.mu_exp)"))
    end
    if alg.p_rule === :scale_over_n_pow
        alg.p_scale >= 0 ||
            throw(ArgumentError("MDITSM: p_scale must be >= 0, got $(alg.p_scale)"))
        alg.p_exp > 1 ||
            throw(ArgumentError("MDITSM: p_exp must be > 1 for p_rule=:scale_over_n_pow, got $(alg.p_exp)"))
    end
    α1 = _mditsm_alpha(alg.alpha_rule, alg.alpha_scale, alg.alpha_base, 1)
    β1 = _mditsm_beta(alg.beta_rule, alg.beta_cap, alg.beta_shift, 1)
    θ1 = _mditsm_theta(alg.theta_rule, alg.theta_cap, alg.theta_shift, 1)
    (0 <= α1 <= 1) ||
        throw(ArgumentError("MDITSM: alpha_1 must lie in [0, 1], got $(α1)"))
    (0 <= β1 < 1) ||
        throw(ArgumentError("MDITSM: beta_1 must lie in [0, 1), got $(β1)"))
    (0 < θ1 <= 1) ||
        throw(ArgumentError("MDITSM: theta_1 must lie in (0, 1], got $(θ1)"))

    state = SolverState(:MDITSM, x0)
    state.f_evals = 0
    t0    = time()

    x_older = copy(x0)       # x_0; state.x starts at x_1 = x0
    λ_curr  = alg.lambda_1
    state.step_size = λ_curr

    for cb in observers
        on_event!(cb, state, :init)
    end

    while true
        x_curr = state.x
        state.x_prev = copy(x_curr)

        n   = state.k + 1
        α_n = _mditsm_alpha(alg.alpha_rule, alg.alpha_scale, alg.alpha_base, n)
        β_n = _mditsm_beta(alg.beta_rule, alg.beta_cap, alg.beta_shift, n)
        θ_n = _mditsm_theta(alg.theta_rule, alg.theta_cap, alg.theta_shift, n)
        μ_n = _mditsm_mu_aux(alg.mu_rule, alg.mu_scale, alg.mu_exp, n)
        p_n = _mditsm_p(alg.p_rule, alg.p_scale, alg.p_exp, n)

        inertial = x_curr .- x_older
        w_n      = x_curr .+ α_n .* inertial
        z_n      = x_curr .+ β_n .* inertial

        Bw_n = algorithm_B!(state, prob.B, w_n)
        y_n  = prob.resolvent_A(w_n .- λ_curr .* Bw_n, λ_curr)
        By_n = algorithm_B!(state, prob.B, y_n)

        Δw      = w_n .- y_n
        norm_Δw = norm(Δw)
        if norm_Δw == 0.0
            state.x               = copy(y_n)
            record_elapsed && (state.elapsed = time() - t0)
            state.step_size       = λ_curr
            state.residual        = 0.0
            state.scaled_residual = 0.0
            state.k += 1
            for cb in observers
                on_event!(cb, state, :iter)
            end
            state.flag = :converged
            break
        end

        ΔB      = Bw_n .- By_n
        norm_ΔB = norm(ΔB)
        λ_next  = norm_ΔB > 0 ? min((alg.mu + μ_n) * norm_Δw / norm_ΔB, λ_curr + p_n) :
                                (λ_curr + p_n)

        correction = y_n .- λ_curr .* (By_n .- Bw_n)
        x_next     = (1 - θ_n) .* z_n .+ θ_n .* correction

        state.x         = x_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = λ_next

        if monitor_residual
            # Diagnostic only: this is intentionally NOT part of F-evals.
            Bxnext        = prob.B(x_next)
            rho           = λ_next
            prox_val      = prob.resolvent_A(x_next .- rho .* Bxnext, rho)
            Rn            = norm(x_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        state.k += 1
        for cb in observers
            on_event!(cb, state, :iter)
        end

        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        x_older = x_curr
        λ_curr  = λ_next
    end

    for cb in observers
        on_event!(cb, state, :terminate)
    end

    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end

    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end

# ============================================================================
#          (Hieu-Anh-Muu 2021 Algorithm 3.1)

function solve(alg::RFBSM, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    alg.lambda_0 > 0 ||
        throw(ArgumentError("RFBSM: lambda_0 must be > 0, got $(alg.lambda_0)"))
    (0 < alg.theta <= 1) ||
        throw(ArgumentError("RFBSM: theta must be in (0, 1], got $(alg.theta)"))
    (0 < alg.mu < 1) ||
        throw(ArgumentError("RFBSM: mu must be in (0, 1), got $(alg.mu)"))

    state = SolverState(:RFBSM, x0)
    t0    = time()

    state.f_evals = 0
    Bx_curr       = algorithm_B!(state, prob.B, state.x)
    λ_curr          = alg.lambda_0
    state.step_size = λ_curr

    for cb in observers
        on_event!(cb, state, :init)
    end

    while true
        x_curr = state.x
        state.x_prev = copy(x_curr)

        y_n  = prob.resolvent_A(x_curr .- λ_curr .* Bx_curr, λ_curr)
        By_n = algorithm_B!(state, prob.B, y_n)

        x_next = (1 - alg.theta) .* x_curr .+ alg.theta .* y_n .+
                 (alg.theta * λ_curr) .* (Bx_curr .- By_n)

        ΔB      = Bx_curr .- By_n
        norm_ΔB = norm(ΔB)
        λ_next  = norm_ΔB > 0 ? min(λ_curr, alg.mu * norm(x_curr .- y_n) / norm_ΔB) : λ_curr

        state.x         = x_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = λ_next

        Bxnext = algorithm_B!(state, prob.B, x_next)
        if monitor_residual
            rho           = λ_next
            prox_val      = prob.resolvent_A(x_next .- rho .* Bxnext, rho)
            Rn            = norm(x_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        state.k += 1
        for cb in observers
            on_event!(cb, state, :iter)
        end

        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        Bx_curr = Bxnext
        λ_curr  = λ_next
    end

    for cb in observers
        on_event!(cb, state, :terminate)
    end

    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end

    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end

# ============================================================================
# IRFBSM — Inertial Relaxed Forward–Backward Splitting Method
#           (Cholamjiak2021 Algorithm 2)

function solve(alg::IRFBSM, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    alg.lambda_0 > 0 ||
        throw(ArgumentError("IRFBSM: lambda_0 must be > 0, got $(alg.lambda_0)"))
    (0 < alg.theta <= 1) ||
        throw(ArgumentError("IRFBSM: theta must be in (0, 1], got $(alg.theta)"))
    (0 < alg.mu < 1) ||
        throw(ArgumentError("IRFBSM: mu must be in (0, 1), got $(alg.mu)"))
    (0 <= alg.alpha < 1) ||
        throw(ArgumentError("IRFBSM: alpha must be in [0, 1), got $(alg.alpha)"))
    K = alg.theta * (1 - alg.mu^2) / (2 - alg.theta + alg.mu * alg.theta)^2 + (1 - alg.theta) / alg.theta
    lhs_alpha = alg.alpha * (1 + alg.alpha) / (1 - alg.alpha)^2
    lhs_alpha < K ||
        throw(ArgumentError("IRFBSM: require alpha(1+alpha)/(1-alpha)^2 < K = $K, got lhs = $(lhs_alpha)"))

    state = SolverState(:IRFBSM, x0)
    state.f_evals = 0
    t0    = time()

    x_older = copy(x0)    # x_{-1} = x_0 = x0
    λ_curr  = alg.lambda_0
    state.step_size = λ_curr

    for cb in observers
        on_event!(cb, state, :init)
    end

    while true
        x_curr = state.x
        state.x_prev = copy(x_curr)

        w_n  = x_curr .+ alg.alpha .* (x_curr .- x_older)
        Bw_n = algorithm_B!(state, prob.B, w_n)
        y_n  = prob.resolvent_A(w_n .- λ_curr .* Bw_n, λ_curr)
        By_n = algorithm_B!(state, prob.B, y_n)

        x_next = (1 - alg.theta) .* w_n .+ alg.theta .* y_n .+
                 (alg.theta * λ_curr) .* (Bw_n .- By_n)

        ΔB      = Bw_n .- By_n
        norm_ΔB = norm(ΔB)
        λ_next  = norm_ΔB > 0 ? min(λ_curr, alg.mu * norm(w_n .- y_n) / norm_ΔB) : λ_curr

        state.x         = x_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = λ_next

        if monitor_residual
            # Diagnostic only: this is intentionally NOT part of F-evals.
            Bxnext        = prob.B(x_next)
            rho           = λ_next
            prox_val      = prob.resolvent_A(x_next .- rho .* Bxnext, rho)
            Rn            = norm(x_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        state.k += 1
        for cb in observers
            on_event!(cb, state, :iter)
        end

        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        x_older = x_curr
        λ_curr  = λ_next
    end

    for cb in observers
        on_event!(cb, state, :terminate)
    end

    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end

    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end


# ============================================================================

function solve(alg::IFRAB, prob::TestProblem, x0::Vector{Float64};
               stopping::Tuple,
               observers::Tuple = (),
               monitor_residual::Bool = true,
               record_elapsed::Bool = true)

    # ── Parameter validation (Izuchukwu2023 Alg 4.5 + Thm 4.4) ────────────
    alg.delta_0 > 0 ||
        throw(ArgumentError("IFRAB: δ_0 must be > 0, got $(alg.delta_0)"))
    alg.delta_1 > 0 ||
        throw(ArgumentError("IFRAB: δ_1 must be > 0, got $(alg.delta_1)"))
    (0 < alg.rbar < 0.5) ||
        throw(ArgumentError("IFRAB: require 0 < r̄ < 1/2 (r̄ ∈ (β̄,(1−2β̄)/2) ⊂ (0,1/2)), got r̄ = $(alg.rbar)"))
    bound_vartheta = (0.5 - alg.rbar) / 2
    (0 <= alg.vartheta_bar < bound_vartheta) ||
        throw(ArgumentError("IFRAB: require 0 ≤ ϑ̄ < (1/2 − r̄)/2 = $bound_vartheta (Izuchukwu2023 Thm 4.4), " *
                            "got ϑ̄ = $(alg.vartheta_bar)"))

    # ── State setup ───────────────────────────────────────────────────────
    state = SolverState(:IFRAB, x0)
    t0    = time()

    # Anchor x̂ and w_0; given one point, x̂ = w_0 = w_1 = x0.
    w_anchor = copy(x0)               # x̂ (constant)
    w_older  = copy(x0)               # w_{n−1}, starts as w_0

    # Cached B-values: Bw_n preloaded as B(w_1) = B(x0); Bw_{n−1} := Bw_0 = Bw_1.
    state.f_evals = 0
    Bw_curr       = algorithm_B!(state, prob.B, state.x)
    Bw_prev       = Bw_curr           # alias safe (never mutated in place)

    # Steps: δ_n starts at δ_1; δ_{n−1} starts at δ_0.
    δ_curr          = alg.delta_1
    δ_prev          = alg.delta_0
    state.step_size = δ_curr

    # Fire :init observers (k=0, state.x = w_1, residuals = NaN, step = δ_1).
    for cb in observers
        on_event!(cb, state, :init)
    end

    # ── Main loop ─────────────────────────────────────────────────────────
    while true
        # w_n; its array is never mutated in place, so aliasing is safe.
        w_n = state.x

        # Snapshot w_n as the previous principal iterate.
        state.x_prev = copy(w_n)

        # 1-based index (Izuchukwu Alg 4.5 n ≥ 1; σ_n, c_n, ϑ_n indexed by n).
        n   = state.k + 1
        σ_n = _ifrab_sigma(alg.sigma_rule, n)
        c_n = _ifrab_c(alg.c_rule, n)
        ϑ_n = _ifrab_vartheta(alg.vartheta_rule, alg.vartheta_bar, n)

        # ── Anchored + variable-inertial forward-reflected resolvent step ─
        # arg = σ_n x̂ + (1−σ_n)(w_n + ϑ_n(w_n − w_{n−1}))
        #       − δ_n B w_n − δ_{n−1}(1−σ_n)(B w_n − B w_{n−1})
        inertial = w_n .+ ϑ_n .* (w_n .- w_older)
        arg      = σ_n .* w_anchor .+ (1 - σ_n) .* inertial .-
                   δ_curr .* Bw_curr .-
                   (δ_prev * (1 - σ_n)) .* (Bw_curr .- Bw_prev)
        w_next   = prob.resolvent_A(arg, δ_curr)

        # ── One fresh B-eval: B(w_{n+1}) (stepsize + residual + next cache) ─
        Bw_next       = algorithm_B!(state, prob.B, w_next)

        # ── Adaptive (non-monotone) stepsize update (Izuchukwu eq 3.2) ───
        Δw      = w_n .- w_next
        ΔB      = Bw_curr .- Bw_next
        norm_ΔB = norm(ΔB)
        cap     = δ_curr + c_n     # growth cap δ_n + c_n
        δ_next  = norm_ΔB > 0 ? min(alg.rbar * norm(Δw) / norm_ΔB, cap) : cap

        # ── Update SolverState per the "Solver responsibility" contract ──
        state.x         = w_next
        record_elapsed && (state.elapsed = time() - t0)
        state.step_size = δ_next

        if monitor_residual
            # Universal residual at w_{n+1}, reusing Bw_next.
            rho           = δ_next
            prox_val      = prob.resolvent_A(w_next .- rho .* Bw_next, rho)
            Rn            = norm(w_next .- prox_val)
            state.residual        = Rn
            state.scaled_residual = rho > 0 ? Rn / rho : NaN
        else
            state.residual = 0.0
            state.scaled_residual = 0.0
        end

        # Increment k after the residual block.
        state.k += 1

        # Notify :iter observers.
        for cb in observers
            on_event!(cb, state, :iter)
        end

        # Check stopping callbacks; first-halt wins.
        halted = false
        for cb in stopping
            should_stop, reason = check_stop(cb, state)
            if should_stop
                state.flag = reason
                halted     = true
                break
            end
        end
        halted && break

        # ── Rotate iteration state for the next loop ─────────────────────
        w_older = w_n          # w_{n−1} ← w_n (array never mutated; alias safe)
        Bw_prev = Bw_curr      # B w_{n−1} ← B w_n
        Bw_curr = Bw_next      # B w_n ← B w_{n+1} (cached; no re-eval)
        δ_prev  = δ_curr       # δ_{n−1} ← δ_n
        δ_curr  = δ_next       # δ_n ← δ_{n+1}
    end

    # Fire :terminate observers.
    for cb in observers
        on_event!(cb, state, :terminate)
    end

    # ── Build SolverResult ───────────────────────────────────────────────
    history = IterRecord[]
    for cb in observers
        if cb isa HistoryCallback
            history = cb.history
            break
        end
    end

    return make_result(
        converged       = state.flag === :converged,
        iterations      = state.k,
        f_evals         = state.f_evals,
        cpu_time        = state.elapsed,
        x               = state.x,
        flag            = state.flag,
        history         = history,
        residual        = state.residual,
        scaled_residual = state.scaled_residual,
    )
end
