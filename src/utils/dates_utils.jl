# Time utils shared across the package: conversions between the calendar (Date, DateTime,
# Period) and decimal years, in both directions.

export partial_year

function datetime_to_floatyear(dt::DateTime)
    y = Dates.year(dt)
    start_of_year = DateTime(y, 1, 1)
    start_next_year = DateTime(y + 1, 1, 1)
    # Compute total seconds in the year and seconds since start of year
    seconds_in_year = convert(Int, Dates.value(Day((start_next_year - start_of_year)))) *
                      24 * 60 * 60
    seconds_since_start = convert(Int, floor((dt - start_of_year)/Day(1))) * 24 * 60 * 60 +
                          Dates.value(Hour(dt)) * 3600 + Dates.value(Minute(dt)) * 60 +
                          Dates.value(Second(dt))
    return y + seconds_since_start / seconds_in_year
end

"""
    to_floatyear(t)

A time in decimal years. A number is kept, and a `Date` or a `DateTime` is converted with
`datetime_to_floatyear`. The times of the parameters and of the observations accept all
three; they are decimal years inside.
"""
to_floatyear(t::Real) = Sleipnir.Float(t)
to_floatyear(t::DateTime) = Sleipnir.Float(datetime_to_floatyear(t))
to_floatyear(t::Date) = to_floatyear(DateTime(t))

"""
    yearfrac(p)

A time span `p` (a `Day` or a `Month` count) as a number of years: `Day(n)` is `n/365.25`
and `Month(n)` is `n/12`. This is a duration, not a point in time: for a `Date` or a
`DateTime` use [`to_floatyear`](@ref), which follows the real calendar, leap years included.
Durations are used for example for `callback_freq` ([`Law`](@ref)).
"""
function yearfrac(p::Period)
    # Convert the period to days
    days = Dates.value(convert(Day, p))
    return days / 365.25
end
function yearfrac(p::Month)
    return Dates.value(p)/12
end

"""
    partial_year(period::Type{<:Period}, float)

Calculate a partial year date based on a floating-point year value.

# Arguments

  - `period::Type{<:Period}`: The type of period to use (e.g., `Month`, `Day`).
  - `float::Sleipnir.Float`: The floating-point year value.

# Returns

  - `Date`: The calculated date corresponding to the partial year.
"""
function partial_year(period::Type{<:Period}, float::Sleipnir.Float)
    _year, Δ = divrem(float, 1)
    year_start = Date(convert(Int, _year))
    year = period((year_start + Year(1)) - year_start)
    partial = period(round(Dates.value(year) * Δ))
    year_start + partial
end
function partial_year(period::Type{<:Period}, floats::Vector{Sleipnir.Float})
    map(f -> partial_year(period, f), floats)
end

"""
    partial_year(float::Sleipnir.Float) -> Sleipnir.Float

Calculate the partial year value based on the given floating-point number.

# Arguments

  - `float::Sleipnir.Float`: A floating-point number representing the fraction of the year.

# Returns

  - `Sleipnir.Float`: The calculated partial year value.
"""
partial_year(float) = partial_year(Day, float)
