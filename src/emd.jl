# Empirical mode decomposition (EMD) in pure Julia, without a spline library.

# Natural cubic spline through (xs, ys), evaluated at x_eval.
# Solves the tridiagonal system for the second derivatives M (M[1] = M[end] = 0).
function _natural_cubic_spline(xs::Vector{Float64},
                                ys::Vector{Float64},
                                x_eval::Vector{Float64})
    n = length(xs)
    @assert n == length(ys)
    @assert issorted(xs) "Spline knots must be sorted"

    # Degenerate cases
    n == 1 && return fill(ys[1], length(x_eval))
    n == 2 && return ys[1] .+ (x_eval .- xs[1]) .* (ys[2] - ys[1]) / (xs[2] - xs[1])

    h = diff(xs)          # h[i] = xs[i+1] - xs[i],  length n-1
    m = n - 2             # number of interior knots

    # Right-hand side: 6 * divided difference of order 2
    rhs = [6.0 * ((ys[i+2] - ys[i+1]) / h[i+1] - (ys[i+1] - ys[i]) / h[i])
           for i in 1:m]

    # Thomas algorithm for tridiagonal system
    diag = [2.0 * (h[i] + h[i+1]) for i in 1:m]
    sup  = [h[i+1] for i in 1:m-1]   # super-diagonal
    sub  = [h[i+1] for i in 1:m-1]   # sub-diagonal (same values for this system)

    c = copy(diag)
    r = copy(rhs)
    for i in 2:m
        factor = sub[i-1] / c[i-1]
        c[i] -= factor * sup[i-1]
        r[i] -= factor * r[i-1]
    end

    Mi = zeros(m)
    Mi[end] = r[end] / c[end]
    for i in m-1:-1:1
        Mi[i] = (r[i] - sup[i] * Mi[i+1]) / c[i]
    end
    M = vcat(0.0, Mi, 0.0)   # pad with natural-BC zeros

    # Evaluate spline at each requested point
    result = Vector{Float64}(undef, length(x_eval))
    for (k, x) in enumerate(x_eval)
        # Clamp to the knot range to avoid out-of-bounds extrapolation
        i = clamp(searchsortedlast(xs, x), 1, n - 1)
        hi = h[i]
        u  = xs[i+1] - x
        v  = x - xs[i]
        result[k] = (M[i] * u^3 + M[i+1] * v^3) / (6hi) +
                    (ys[i] / hi - M[i] * hi / 6) * u +
                    (ys[i+1] / hi - M[i+1] * hi / 6) * v
    end
    return result
end

# Indices of local maxima and minima.  A plateau counts as one extremum at its
# midpoint; a strict `>` test drops plateaus and ruins the envelopes of
# quantised or clipped data.
function _find_extrema(signal::AbstractVector{<:Real})
    n = length(signal)
    max_idx = Int[]
    min_idx = Int[]
    n < 3 && return max_idx, min_idx

    i = 2
    while i <= n - 1
        prev = signal[i-1]
        j = i                                   # extend over a plateau
        while j < n && signal[j+1] == signal[i]
            j += 1
        end
        j >= n && break                         # plateau reaches the boundary
        nxt = signal[j+1]
        mid = (i + j) ÷ 2
        if signal[i] > prev && signal[i] > nxt
            push!(max_idx, mid)
        elseif signal[i] < prev && signal[i] < nxt
            push!(min_idx, mid)
        end
        i = j + 1
    end
    return max_idx, min_idx
end

# Spline envelope through the extrema, mirroring the outermost ones across each
# boundary to limit the end effect.
function _build_envelope(signal::Vector{Float64},
                         extrema_idx::Vector{Int},
                         t::Vector{Float64})
    isempty(extrema_idx) && return fill(sum(signal) / length(signal), length(t))

    ext_t = t[extrema_idx]
    ext_v = signal[extrema_idx]

    # Reflect leftmost extremum past the left boundary
    if ext_t[1] > t[1]
        ext_t = vcat(2t[1] - ext_t[1], ext_t)
        ext_v = vcat(ext_v[1],          ext_v)
    end
    # Reflect rightmost extremum past the right boundary
    if ext_t[end] < t[end]
        ext_t = vcat(ext_t, 2t[end] - ext_t[end])
        ext_v = vcat(ext_v, ext_v[end])
    end

    return _natural_cubic_spline(ext_t, ext_v, t)
end

# Upper and lower envelopes of `h`, or `nothing` if it has too few extrema.
function _envelopes(h::Vector{Float64}, t::Vector{Float64})
    max_idx, min_idx = _find_extrema(h)
    (length(max_idx) < 2 || length(min_idx) < 2) && return nothing
    return _build_envelope(h, max_idx, t), _build_envelope(h, min_idx, t)
end

# Rilling stopping test.  With m = (upper + lower)/2, a = (upper − lower)/2 and
# σ = |m/a|, `h` is an IMF when σ < θ₂ everywhere and σ < θ₁ on a fraction 1 − α
# of the samples.  It is checked before subtracting m, so a signal that already
# is an IMF is returned untouched; extra sifts flatten the amplitude modulation
# that HHSA measures.
function _is_imf(upper::Vector{Float64}, lower::Vector{Float64},
                 θ1::Float64, θ2::Float64, α::Float64)
    n = length(upper)
    n_over = 0
    @inbounds for i in 1:n
        a = (upper[i] - lower[i]) / 2
        a > 0 || continue
        σ = abs((upper[i] + lower[i]) / 2 / a)
        σ >= θ2 && return false
        σ > θ1 && (n_over += 1)
    end
    return n_over <= α * n
end

# Sift one IMF out of `x`; shared by plain and masked sifting.
function _sift_imf(x::Vector{Float64}, t::Vector{Float64};
                   max_sift::Int, stop_criterion::Symbol,
                   θ1::Float64, θ2::Float64, α::Float64, sd_threshold::Float64)
    h = copy(x)
    for _ in 1:max_sift
        env = _envelopes(h, t)
        env === nothing && break              # too few extrema to sift
        upper, lower = env

        if stop_criterion === :rilling
            _is_imf(upper, lower, θ1, θ2, α) && break
            h = h .- (upper .+ lower) ./ 2
        else
            h_new = h .- (upper .+ lower) ./ 2
            # Normalised SD criterion
            sd = sum((h .- h_new) .^ 2) / (sum(h .^ 2) + eps())
            h = h_new
            sd < sd_threshold && break
        end
    end
    return h
end

# Zero-crossing rate of `x` about its mean, in cycles per sample.  Demeaning is
# needed: an amplitude envelope is positive, so its raw crossing count is zero.
function _zc_rate(x::AbstractVector{<:Real})
    n = length(x)
    n < 2 && return 0.0
    m = sum(x) / n
    nz = count(i -> signbit(x[i] - m) != signbit(x[i+1] - m), 1:n-1)
    return (nz / 2) / n
end

# Sift one IMF with a sinusoidal mask at `f_mask` (cycles/sample), averaged over
# `n_phase` evenly spaced phases.  For even `n_phase` the mask sums to zero, so
# it needs no explicit subtraction.  The phases are independent.
function _masked_sift(x::Vector{Float64}, t::Vector{Float64},
                      f_mask::Float64, n_phase::Int, amp_ratio::Float64;
                      max_sift::Int, stop_criterion::Symbol,
                      θ1::Float64, θ2::Float64, α::Float64, sd_threshold::Float64)
    n = length(x)
    m = sum(x) / n
    a_mask = amp_ratio * sqrt(sum(abs2, x .- m) / n)
    acc = zeros(n)
    s = Vector{Float64}(undef, n)
    for i in 0:n_phase-1
        φ = 2π * i / n_phase
        @. s = a_mask * cos(2π * f_mask * (t - 1) + φ)
        acc .+= _sift_imf(x .+ s, t; max_sift, stop_criterion,
                          θ1, θ2, α, sd_threshold)
    end
    return acc ./ n_phase
end

"""
    emd(signal; max_imfs, max_sift, stop_criterion, θ1, θ2, α, sd_threshold,
        mask_freq, mask_ratio, n_phase, mask_amp_ratio) -> Vector{Vector{Float64}}

Decompose `signal` into intrinsic mode functions (IMFs) plus a trend residue,
which is the last element of the result.

# Keyword arguments
- `max_imfs`: maximum number of IMFs (default 10)
- `max_sift`: maximum sifting iterations per IMF (default 200)
- `stop_criterion`: `:rilling` (default) or `:sd`; `:sd` always sifts at least
  once and tends to over-sift, so use it only to reproduce legacy results
- `θ1`, `θ2`, `α`: Rilling thresholds (defaults 0.05, 0.5, 0.05)
- `sd_threshold`: threshold used only by `:sd` (default 0.1)
- `mask_freq`: `nothing` (default, plain sifting), `:auto`, or a start frequency
  in cycles per sample (0 < f < 0.5).  Enables masked sifting, which cures mode
  mixing; the mask halves with each IMF.
- `mask_ratio`: with `:auto`, mask frequency as a multiple of the signal's
  zero-crossing rate (default 3.0)
- `n_phase`: number of mask phases to average, even (default 4)
- `mask_amp_ratio`: mask amplitude as a multiple of the signal's std (default 2.0)
"""
function emd(signal::Vector{Float64};
             max_imfs      ::Int     = 10,
             max_sift      ::Int     = 200,
             stop_criterion::Symbol  = :rilling,
             θ1            ::Float64 = 0.05,
             θ2            ::Float64 = 0.5,
             α             ::Float64 = 0.05,
             sd_threshold  ::Float64 = 0.1,
             mask_freq                = nothing,
             mask_ratio    ::Float64 = 3.0,
             n_phase       ::Int     = 4,
             mask_amp_ratio::Float64 = 2.0)

    stop_criterion in (:rilling, :sd) ||
        throw(ArgumentError("stop_criterion must be :rilling or :sd, got $stop_criterion"))

    n  = length(signal)
    t  = Float64.(1:n)
    x  = copy(signal)
    imfs = Vector{Vector{Float64}}()

    # Mask start frequency (cycles/sample).  `:auto` scales the signal's own
    # crossing rate: the mask must sit above the component being extracted.
    # Capped below Nyquist.
    f_mask = if mask_freq === nothing
        nothing
    elseif mask_freq === :auto
        min(0.4, mask_ratio * _zc_rate(signal))
    else
        Float64(mask_freq)
    end

    for _ in 1:max_imfs
        h = if f_mask === nothing
            _sift_imf(x, t; max_sift, stop_criterion, θ1, θ2, α, sd_threshold)
        else
            f_mask <= 0 && break
            _masked_sift(x, t, f_mask, n_phase, mask_amp_ratio;
                         max_sift, stop_criterion, θ1, θ2, α, sd_threshold)
        end

        push!(imfs, h)
        x = x .- h
        f_mask === nothing || (f_mask /= 2)   # one octave down per IMF

        # Stop when the residue is monotonic (< 3 total extrema)
        max_r, min_r = _find_extrema(x)
        (length(max_r) + length(min_r)) < 3 && break
    end

    push!(imfs, x)   # residue / trend
    return imfs
end

# Amplitude envelope of IMF `c` by iterative normalisation: divide `c` by the
# spline envelope through the maxima of |c| until the FM part has unit
# amplitude; the product of the envelopes is the AM part.  Not the default: the
# envelope is sampled only at the extrema, so its resolution is set by the
# carrier period and it cannot follow fast modulation once fs/ω is small.
function _nht_amplitude(c::Vector{Float64}, t::Vector{Float64};
                        n_iter::Int = 8, tol::Float64 = 1e-6)
    A = ones(length(c))
    f = copy(c)
    for _ in 1:n_iter
        af = abs.(f)
        idx, _ = _find_extrema(af)
        length(idx) < 2 && break
        env = _build_envelope(af, idx, t)
        minimum(env) > tol || break        # a zero envelope would blow up
        f = f ./ env
        A = A .* env
        abs(maximum(abs, f) - 1) < tol && break   # FM part is normalised
    end
    return A
end

# Accept any real vector by converting once at the entry point.
emd(signal::AbstractVector{<:Real}; kw...) = emd(collect(Float64, signal); kw...)
