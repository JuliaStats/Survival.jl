module Survival

using Compat
using Distributions
using LinearAlgebra
using StatsAPI
using StatsBase
using StatsModels
using Tables

using NLSolversBase: NLSolversBase
using Optim: Optim

export
    EventTime,
    EventTable,
    isevent,
    iscensored,

    NonparametricEstimator,
    KaplanMeier,
    NelsonAalen,
    fit,
    confint,

    CoxModel,
    CoxFrailtyModel,
    coxph,
    coef,
    modelmatrix,
    loglikelihood,
    nullloglikelihood,
    nobs,
    dof,
    dof_residual,
    vcov,
    stderror,
    confint


abstract type AbstractEstimator end
abstract type NonparametricEstimator <: AbstractEstimator end

include("eventtimes.jl")
include("estimator.jl")
include("kaplanmeier.jl")
include("nelsonaalen.jl")
include("cox.jl")
include("frailty.jl")

## Deprecations

@noinline function StatsAPI.confint(estimator::NonparametricEstimator, alpha::Float64)
    Base.depwarn("`confint(estimator, alpha)` is deprecated, use " *
                 "`confint(estimator; level=alpha)` instead.", :confint)
    return confint(estimator; level=alpha)
end

end # module
