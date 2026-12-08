# Cox Proportional Hazards Model

The [Cox proportional hazards model](https://en.wikipedia.org/wiki/Proportional_hazards_model)
is a semiparametric regression model used to fit survival models without knowing the
distribution. It is based on the assumption that covariates affect the hazard function
multiplicatively. That is,

```math
\lambda(t | X_i) = \lambda_0(t) \exp(X_i \cdot \beta)
```

where ``\lambda(t|X_i)`` is the estimated hazard for sample ``i``, ``\lambda_0`` is the
baseline hazard, ``X_i`` is the vector of covariates for sample ``i``, and ``\beta`` is
the vector of coefficients in the model.

## API

```@docs
StatsAPI.fit(::Type{CoxModel}, M::AbstractMatrix, y::AbstractVector; kwargs...)
```

## Shared frailty

When the rows fall into groups, such as households or clinics, whose members
share unmeasured risk, a random intercept on the log hazard of each group can be added
with a `(1 | group)` term in the formula:

```math
\lambda(t | X_i) = \lambda_0(t) \exp(X_i \cdot \beta + b_{g(i)}), \quad b_g \sim N(0, \sigma^2)
```

The group effects ``\exp(b_g)`` are then log-normal frailties. For example,
`coxph(@formula(event ~ fin + (1 | age)), rossi)` returns a fit whose model is a
[`CoxFrailtyModel`](@ref), with ``\sigma^2`` estimated by maximising the Laplace
approximation of Ripatti and Palmgren (2000), as R's coxme does. The standard errors of
the coefficients are somewhat too small, because they treat ``\sigma^2`` as known
(Ripatti and Palmgren, 2000). A formula with only the `(1 | group)` term estimates the
frailty variance alone.

```@docs
CoxFrailtyModel
coxph(::Survival.StatsModels.FormulaTerm, ::Any)
StatsAPI.fit(::Type{CoxFrailtyModel}, ::Survival.StatsModels.FormulaTerm, ::Any)
StatsAPI.fit(::Type{CoxFrailtyModel}, ::AbstractMatrix, ::AbstractVector{<:EventTime}, ::AbstractVector)
```

## References

* Cox, D. R. (1972). *Regression models and life tables (with discussion)*.
  Journal of the Royal Statistical Society, Series B, 34:187–220.
* Ripatti, S. and Palmgren, J. (2000). *Estimation of multivariate frailty models using
  penalized partial likelihood*. Biometrics, 56:1016–1022.
