# Closed-form resolvents used by the retained problem families.

function clipping_box(x::AbstractVector{Float64}, lo::Real, hi::Real)
    lo <= hi || throw(ArgumentError("clipping_box requires lo <= hi, got lo=$lo, hi=$hi"))
    clamp.(x, convert(Float64, lo), convert(Float64, hi))
end

function soft_thresholding(x::AbstractVector{Float64}, threshold::Real)
    threshold >= 0 ||
        throw(ArgumentError("soft_thresholding requires threshold >= 0, got $threshold"))
    t = convert(Float64, threshold)
    sign.(x) .* max.(abs.(x) .- t, 0.0)
end
