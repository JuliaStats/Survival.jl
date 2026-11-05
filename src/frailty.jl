# Cox regression with a shared log-normal frailty: the hazard of row i in group
# g(i) is λ₀(t) exp(xᵢ'β + b_g(i)), with the b_g independent N(0, σ²). (β, b)
# maximise the penalised partial likelihood
#
#     PPL(β, b) = log PL(β, b) − b'b / 2σ²
#
# for a given σ², and σ² maximises the Laplace approximation of Ripatti and
# Palmgren (2000, eq. 7)
#
#     ℓ(σ²) = PPL(β̂, b̂) − ½ log det(I + σ² I_bb),
#
# where I_bb is the b block of the partial-likelihood information. Ripatti and
# Palmgren solve its score equation with (β̂, b̂) held fixed; here ℓ itself is
# maximised, refitting (β̂, b̂) at each σ², as coxme does.

# Event-time-sorted data and the workspace of `_frailty_loglik!`
struct FrailtyAux{T}
    X::Matrix{T}
    group::Vector{Int}
    # as in `CoxAux`
    fs::Vector{Int}
    ls::Vector{Int}
    η::Vector{T}
    w::Vector{T}
    # risk-set (S) and tied-event (D) sums of w x, w xx', w and w x by group
    S_x::Vector{T}
    S_xx::Matrix{T}
    S_g::Vector{T}
    S_xg::Matrix{T}
    D_x::Vector{T}
    D_xx::Matrix{T}
    D_g::Vector{T}
    D_xg::Matrix{T}
    # the vectors z, one column per event
    Z::Matrix{T}
end

function FrailtyAux(X::Matrix{T}, s::AbstractVector, group::Vector{Int}, G::Int) where {T}
    n, p = size(X)
    fs, ls = _event_sets(s)
    return FrailtyAux{T}(X, group, fs, ls, zeros(T, n), zeros(T, n),
                         zeros(T, p), zeros(T, p, p), zeros(T, G), zeros(T, p, G),
                         zeros(T, p), zeros(T, p, p), zeros(T, G), zeros(T, p, G),
                         zeros(T, p + G, count(isevent, s)))
end

# Log partial likelihood, with its gradient and information (negative Hessian)
# in (β, b) order written into `grad` and `info`.
#
# Each event adds E[uu']/ϕ − zz' to the information, with u = (x, group
# indicators) and z = E[u]/ϕ over its risk set. The first part is diagonal in
# the group block, O(p² + pG) per event; the dense zz' part is subtracted in one
# matrix product at the end.
function _frailty_loglik!(grad, info, c::FrailtyAux{T}, β, b) where {T}
    (; X, group, η, w, S_x, S_xx, S_g, S_xg, D_x, D_xx, D_g, D_xg, Z) = c
    n, p = size(X)
    G = length(S_g)
    mul!(η, X, β)
    @inbounds for i in 1:n
        η[i] += b[group[i]]
    end
    # weights relative to the largest linear predictor, to avoid overflow
    η_max = maximum(η)
    @. w = exp(η - η_max)

    S = zero(T)
    for A in (S_x, S_xx, S_g, S_xg)
        fill!(A, 0)
    end
    ll = zero(T)
    fill!(grad, 0)
    fill!(info, 0)
    next_row = n
    column = 0
    @inbounds for i in length(c.fs):-1:1
        first_event, last_event = c.fs[i], c.ls[i]
        while next_row >= first_event
            S += _add_row!(S_x, S_xx, S_g, S_xg, X, group, w, next_row)
            next_row -= 1
        end
        D = zero(T)
        fill!(D_x, 0)
        fill!(D_xx, 0)
        fill!(D_g, 0)
        fill!(D_xg, 0)
        for j in first_event:last_event
            D += _add_row!(D_x, D_xx, D_g, D_xg, X, group, w, j)
        end
        d = last_event - first_event + 1
        for j in first_event:last_event
            ρ = T(j - first_event) / d
            ϕ = S - ρ * D
            ll += η[j] - η_max - log(ϕ)
            column += 1
            for k in 1:p
                Z[k, column] = (S_x[k] - ρ * D_x[k]) / ϕ
                grad[k] += X[j, k] - Z[k, column]
            end
            for k2 in 1:p, k1 in 1:k2
                info[k1, k2] += (S_xx[k1, k2] - ρ * D_xx[k1, k2]) / ϕ
            end
            for g in 1:G
                for k in 1:p
                    info[k, p + g] += (S_xg[k, g] - ρ * D_xg[k, g]) / ϕ
                end
                Z[p + g, column] = (S_g[g] - ρ * D_g[g]) / ϕ
                grad[p + g] -= Z[p + g, column]
                info[p + g, p + g] += Z[p + g, column]
            end
            grad[p + group[j]] += 1
        end
    end
    @inbounds for k2 in 1:(p + G), k1 in 1:(k2 - 1)
        info[k2, k1] = info[k1, k2]
    end
    mul!(info, Z, Z', -one(T), one(T))
    return ll
end

# Adds row `row` to the sums, keeping only the upper triangle of `S_xx`.
function _add_row!(S_x, S_xx, S_g, S_xg, X, group, w, row)
    g = group[row]
    wr = w[row]
    S_g[g] += wr
    @inbounds for k2 in axes(X, 2)
        S_x[k2] += wr * X[row, k2]
        S_xg[k2, g] += wr * X[row, k2]
        for k1 in 1:k2
            S_xx[k1, k2] += wr * X[row, k1] * X[row, k2]
        end
    end
    return wr
end

function _penalised_information(info, σ², p)
    H = copy(info)
    for k in (p + 1):size(H, 1)
        H[k, k] += 1 / σ²
    end
    return H
end

# Fits (β, b) by maximising the penalised partial likelihood with Optim's Newton
# method, starting from `βb` and updating it in place. Returns the maximum, the
# partial-likelihood information there and whether the optimisation converged.
function _penalised_fit!(βb, c::FrailtyAux{T}, σ²; tol, maxiter) where {T}
    p = size(c.X, 2)
    grad = zeros(T, length(βb))
    info = zeros(T, length(βb), length(βb))
    function fgh!(F, G, H, θ)
        b = @view θ[(p + 1):end]
        objective = sum(abs2, b) / (2σ²) - _frailty_loglik!(grad, info, c, @view(θ[1:p]), b)
        if G !== nothing
            G .= .-grad
            @views G[(p + 1):end] .+= b ./ σ²
        end
        H === nothing || (H .= _penalised_information(info, σ², p))
        return objective
    end
    res = Optim.optimize(NLSolversBase.only_fgh!(fgh!), βb, Optim.Newton(),
                         Optim.Options(; g_tol = tol, f_reltol = 10eps(T), iterations = maxiter))
    βb .= Optim.minimizer(res)
    ppl = -fgh!(nothing, nothing, nothing, βb)
    # With a small variance the large penalty can keep the gradient above `tol`
    # through rounding alone, so a change in the objective at rounding level also
    # counts as converged.
    code = Optim.termination_code(res)
    converged = code in (Optim.TerminationCode.GradientNorm, Optim.TerminationCode.NoXChange,
                         Optim.TerminationCode.NoObjectiveChange,
                         Optim.TerminationCode.SmallObjectiveChange)
    return ppl, info, converged
end

function _laplace(ppl, info, σ², p)
    A = σ² .* @view(info[(p + 1):end, (p + 1):end]) + I
    return ppl - logdet(Symmetric(A)) / 2
end

# Minus the Laplace approximation at variance exp(log_σ²), refitting `βb` in place.
function _negative_laplace(log_σ², βb, c::FrailtyAux; tol, maxiter)
    σ² = exp(log_σ²)
    ppl, info, converged = _penalised_fit!(βb, c, σ²; tol, maxiter)
    converged || error(LazyString("Calculation of the frailty Cox model failed: the Newton iterations for the coefficients did not converge at variance ", σ², "."))
    return -_laplace(ppl, info, σ², size(c.X, 2))
end

"""
    CoxFrailtyModel{T<:Real,G} <: RegressionModel

A Cox proportional hazards model with a shared log-normal frailty: a normally
distributed random intercept on the log hazard of each group. Fit it with
[`coxph`](@ref) and a `(1 | group)` formula term. `loglikelihood` is the Laplace
approximation of the integrated log partial likelihood. The frailty is in the
fields:

* `σ²::T`: the variance of the random intercepts;
* `b::Vector{T}`: the predicted random intercepts, in the order of `groups`;
* `groups::Vector{G}`: the sorted group labels;
* `group_name::String`: the name of the grouping in printed output;
* `penalised_loglik::T`: the penalised log partial likelihood at the estimates.
"""
struct CoxFrailtyModel{T<:Real,G} <: RegressionModel
    X::Matrix{T}
    β::Vector{T}
    b::Vector{T}
    groups::Vector{G}
    group_name::String
    σ²::T
    loglik::T
    penalised_loglik::T
    vcov::Matrix{T}
end

StatsAPI.coef(obj::CoxFrailtyModel) = obj.β

StatsAPI.modelmatrix(obj::CoxFrailtyModel) = obj.X

StatsAPI.loglikelihood(obj::CoxFrailtyModel) = obj.loglik

StatsAPI.nobs(obj::CoxFrailtyModel) = size(modelmatrix(obj), 1)

# the coefficients and the frailty variance
StatsAPI.dof(obj::CoxFrailtyModel) = length(coef(obj)) + 1

StatsAPI.dof_residual(obj::CoxFrailtyModel) = nobs(obj) - dof(obj)

StatsAPI.vcov(obj::CoxFrailtyModel) = obj.vcov

function StatsAPI.confint(obj::CoxFrailtyModel; level::Real=0.95)
    β = coef(obj)
    se = stderror(obj)
    q = quantile(Normal(), (1 - level) / 2)
    return hcat(β .+ se .* q, β .- se .* q)
end

function StatsAPI.coeftable(obj::CoxFrailtyModel)
    β = coef(obj)
    se = stderror(obj)
    z_score = β ./ se
    pvalues = 2 .* cdf.(Normal(), -abs.(z_score))
    CoefTable(hcat(β, se, z_score, pvalues),
              ["Estimate", "Std.Error", "z value", "Pr(>|z|)"],
              map(i->string("x", i), 1:length(β)), 4)
end

function Base.show(io::IO, ::MIME"text/plain", model::CoxFrailtyModel)
    println(io, typeof(model))
    _show_frailty_fit(io, coeftable(model), model)
end

function _show_frailty_fit(io, ct, model)
    if !isempty(coef(model))
        println(io)
        println(io, "Coefficients:")
        show(io, MIME"text/plain"(), ct)
        println(io)
    end
    println(io)
    print(io, "Frailty variance for ", model.group_name, ": ", model.σ², " (",
          length(model.groups), " groups)")
end

StatsModels.drop_intercept(::Type{CoxFrailtyModel}) = true

"""
    fit(::Type{CoxFrailtyModel}, M::AbstractMatrix, y::AbstractVector{<:EventTime},
        group::AbstractVector; kwargs...) -> CoxFrailtyModel

Fit a Cox proportional hazards model with predictors `M`, event times `y` and a
log-normal frailty shared by the rows with the same `group`. `M` may have no
columns.

Keyword arguments:

* `tol::Real=1e-6`: the gradient-norm tolerance of the fit of the coefficients and
  random intercepts at each variance; tighter than `CoxModel`'s default because the
  search for the variance relies on these fits being accurate;
* `maxiter::Integer=100`: the most Newton iterations at each variance;
* `variance_bounds=(1e-6, 100)`: the interval searched for the frailty variance;
* `group_name="group"`: the name of the grouping in printed output.
"""
function StatsAPI.fit(::Type{CoxFrailtyModel}, M::AbstractMatrix, y::AbstractVector{<:EventTime},
                      group::AbstractVector; tol::Real=1e-6,
                      maxiter::Integer=100, variance_bounds=(1e-6, 100),
                      group_name="group")
    length(group) == size(M, 1) == length(y) ||
        throw(DimensionMismatch("the predictors, event times and groups must have the same number of rows"))
    T = promote_nonmissing(eltype(M))
    order = sortperm(y)
    groups = sort!(unique(group))
    group_index = [searchsortedfirst(groups, l) for l in group[order]]
    X = convert(Matrix{T}, M[order, :])
    c = FrailtyAux(X, y[order], group_index, length(groups))
    p = size(X, 2)

    βb = zeros(T, p + length(groups))
    # tolerances on log σ², well below the precision of σ²
    res = Optim.optimize(log_σ² -> _negative_laplace(log_σ², βb, c; tol, maxiter),
                         log.(T.(variance_bounds))..., Optim.Brent();
                         abs_tol = T(1e-6), rel_tol = T(1e-6))
    Optim.converged(res) ||
        error("Calculation of the frailty Cox model failed: the search for the frailty variance did not converge.")
    σ² = exp(T(Optim.minimizer(res)))
    ppl, info, _ = _penalised_fit!(βb, c, σ²; tol, maxiter)
    V = inv(Symmetric(_penalised_information(info, σ², p)))
    return CoxFrailtyModel(X, βb[1:p], βb[(p + 1):end], groups, string(group_name), σ²,
                           _laplace(ppl, info, σ², p), ppl, V[1:p, 1:p])
end

# Formula interface: the `(1 | group)` term is taken out and the rest goes
# through StatsModels as for `CoxModel`.

_rhs_terms(f::FormulaTerm) = f.rhs isa Tuple ? f.rhs : (f.rhs,)

_isfrailty(t) = false
_isfrailty(t::FunctionTerm{typeof(|)}) = true

function _frailty_group(t::FunctionTerm{typeof(|)})
    # StatsModels 0.6 keeps the parsed arguments in `args_parsed`, 0.7 in `args`
    intercept, group = hasfield(typeof(t), :args) ? t.args : t.args_parsed
    (intercept isa ConstantTerm && intercept.n == 1 && group isa Term) ||
        throw(ArgumentError(LazyString("only a random intercept, `(1 | group)`, is supported in a Cox model, got ", t)))
    return group.sym
end

"""
    fit(::Type{CoxFrailtyModel}, f::FormulaTerm, data; contrasts, kwargs...)

Fit a [`CoxFrailtyModel`](@ref) from a formula with one `(1 | group)` term, such
as `@formula(event ~ x + (1 | group))`. Rows with a missing value in any variable
of the formula, the group included, are dropped. The keyword arguments are those
of the matrix method.
"""
function StatsAPI.fit(::Type{CoxFrailtyModel}, f::FormulaTerm, data;
                      contrasts::Dict{Symbol,<:Any}=Dict{Symbol,Any}(), kwargs...)
    rhs = _rhs_terms(f)
    frailty = filter(_isfrailty, rhs)
    fixed = filter(!_isfrailty, rhs)
    length(frailty) == 1 ||
        throw(ArgumentError(LazyString("a frailty Cox model needs exactly one `(1 | group)` term, got ", length(frailty))))
    group_sym = _frailty_group(only(frailty))
    columns, _ = StatsModels.missing_omit(Tables.columntable(data), f)
    # `0` keeps an empty model matrix when there are no predictors
    f_fixed = FormulaTerm(f.lhs, isempty(fixed) ? ConstantTerm(0) : fixed)
    mf = ModelFrame(f_fixed, columns; model=CoxFrailtyModel, contrasts=contrasts)
    mm = ModelMatrix(mf)
    model = fit(CoxFrailtyModel, mm.m, response(mf), Tables.getcolumn(columns, group_sym);
                group_name=string(group_sym), kwargs...)
    return StatsModels.TableRegressionModel(model, mf, mm)
end

function Base.show(io::IO, ::MIME"text/plain",
                   model::StatsModels.TableRegressionModel{<:CoxFrailtyModel})
    m = model.model
    f = model.mf.f
    println(io, typeof(model))
    println(io)
    rhs = isempty(coef(m)) ? "" : string(f.rhs, " + ")
    println(io, f.lhs, " ~ ", rhs, "(1 | ", m.group_name, ")")
    _show_frailty_fit(io, coeftable(model), m)
end

"""
    coxph(formula::FormulaTerm, data; kwargs...)

Fit a [`CoxFrailtyModel`](@ref) if the formula has a `(1 | group)` term and a
`CoxModel` otherwise.
"""
function coxph(f::FormulaTerm, data; kwargs...)
    model = any(_isfrailty, _rhs_terms(f)) ? CoxFrailtyModel : CoxModel
    return fit(model, f, data; kwargs...)
end
