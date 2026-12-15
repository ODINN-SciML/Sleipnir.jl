export ThicknessData

"""
Simple time series of ice thickness data to test transient inversion

# Fields

  - `t::Union{Vector{F}, Nothing}`: Date of each observation, in decimal years. The constructors also accept `Date`s and `DateTime`s.
  - `H::Union{Vector{Matrix{F}}, Nothing}`: Observed ice thickness, 0 where it is not observed.
  - `σ::Union{Vector{Matrix{F}}, Nothing}`: Uncertainty of each observed cell, in m, 0 where it
    is not observed. `nothing` if the data has none.
"""
mutable struct ThicknessData{F <: AbstractFloat} <: AbstractData
    t::Union{Vector{F}, Nothing}
    H::Union{Vector{Matrix{F}}, Nothing}
    σ::Union{Vector{Matrix{F}}, Nothing}
end

function ThicknessData(;
        t::Union{Vector{<:Union{Real, Date, DateTime}}, Nothing} = nothing,
        H::Union{Vector{Matrix{F}}, Nothing} = nothing,
        σ::Union{Vector{Matrix{F}}, Nothing} = nothing
) where {F <: AbstractFloat}
    return ThicknessData{Sleipnir.Float}(isnothing(t) ? nothing : to_floatyear.(t), H, σ)
end
function ThicknessData(t::Vector{<:Union{Real, Date, DateTime}},
        H::Vector{Matrix{F}}) where {F <: AbstractFloat}
    return ThicknessData{Sleipnir.Float}(to_floatyear.(t), H, nothing)
end

function Base.:(==)(a::ThicknessData, b::ThicknessData)
    # The dates are the mean of many measurements, so their last bits depend on
    # the order of the summation, which the compiler changes with the platform.
    # Compare them with a small tolerance, like the projection-derived coordinates.
    safe_approx(a.t, b.t; rtol = 1e-12) && a.H == b.H && a.σ == b.σ
end

function Base.:(≈)(a::ThicknessData, b::ThicknessData)
    safe_approx(a.t, b.t) && safe_approx(a.H, b.H) && safe_approx(a.σ, b.σ)
end

"""
    merge(a::ThicknessData, b::ThicknessData)

Concatenate two ice thickness series, sorted by date. Both need uncertainty, or neither.
A warning is issued if two dates are less than a day apart: the losses resolve a date
with its first match. A series without observations is skipped.
"""
function Base.merge(a::ThicknessData, b::ThicknessData)
    isnothing(a.t) && isnothing(a.H) && return ThicknessData(t = b.t, H = b.H, σ = b.σ)
    isnothing(b.t) && isnothing(b.H) && return ThicknessData(t = a.t, H = a.H, σ = a.σ)
    for series in (a, b)
        (isnothing(series.t) || isnothing(series.H)) &&
            throw(ArgumentError("Cannot merge a ThicknessData with dates and no thickness maps, or the reverse."))
        length(series.t) == length(series.H) ||
            throw(ArgumentError("A ThicknessData has $(length(series.t)) dates and $(length(series.H)) thickness maps."))
    end
    if !isnothing(a.σ) ⊻ !isnothing(b.σ)
        throw(ArgumentError("Cannot merge a ThicknessData with uncertainty and one without."))
    end
    t = to_floatyear.(vcat(a.t, b.t))
    H = vcat(a.H, b.H)
    σ = isnothing(a.σ) ? nothing : vcat(a.σ, b.σ)
    order = sortperm(t)
    t, H = t[order], H[order]
    isnothing(σ) || (σ = σ[order])
    k = findfirst(<(Sleipnir.Float(1 / 365.25)), diff(t))
    if !isnothing(k)
        @warn "Two ice thickness observations share the date $(round(t[k + 1]; digits = 3)): the losses resolve a date with its first match."
    end
    return ThicknessData(t = t, H = H, σ = σ)
end

# The series of a glacier from GlaThiDa, `thickness_obs/`, both or none
_merge_thickness(a::ThicknessData, ::Nothing) = a
_merge_thickness(::Nothing, b::ThicknessData) = b
_merge_thickness(a::ThicknessData, b::ThicknessData) = merge(a, b)
_merge_thickness(::Nothing, ::Nothing) = nothing
