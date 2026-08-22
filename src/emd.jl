# ─────────────────────────────────────────────────────────────────────────────
# emd.jl  –  Empirical Mode Decomposition (pure Julia, no external spline libs)
#
# Reference: Huang et al. (1998) Proc. R. Soc. Lond. A 454, 903-995
# ─────────────────────────────────────────────────────────────────────────────

# ── Natural cubic spline ────────────────────────────────────────────────────
# Solves the tridiagonal system that gives second-derivative coefficients M_i
# (natural BCs: M_0 = M_{n-1} = 0), then evaluates at arbitrary x_eval.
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

# ── Extrema detection ───────────────────────────────────────────────────────
# Plateaus count as a single extremum, indexed at their midpoint.  A strict
# `signal[i] > signal[i±1]` test silently drops them, which is catastrophic for
# quantised or clipped data: an 8-bit signal loses ~7% of its extrema and a
# clipped one over half, wrecking the spline envelopes and hence the whole
# decomposition.
function _find_extrema(signal::AbstractVector{<:Real})
#function _find_extrema(signal::Vector{Float64})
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

# ── Envelope via boundary-reflected spline ──────────────────────────────────
# Uses mirror reflection of the innermost extrema to reduce the end effect
# (Rilling et al., 2003 – IEEE-EURASIP NSIP).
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

# ── Envelopes and stopping criteria ──────────────────────────────────────────
# Upper/lower spline envelopes of `h`, or `nothing` if it has too few extrema.
function _envelopes(h::Vector{Float64}, t::Vector{Float64})
    max_idx, min_idx = _find_extrema(h)
    (length(max_idx) < 2 || length(min_idx) < 2) && return nothing
    return _build_envelope(h, max_idx, t), _build_envelope(h, min_idx, t)
end

# Rilling et al. (2003) stopping criterion.  With
#     m(t) = (upper + lower)/2,  a(t) = (upper − lower)/2,  σ(t) = |m(t)/a(t)|
# `h` counts as an IMF when σ(t) < θ₂ everywhere and σ(t) < θ₁ on a fraction
# (1 − α) of the samples.
#
# The decisive difference from the Huang SD criterion is that this is evaluated
# BEFORE subtracting m(t), so a signal that already is an IMF is returned
# untouched.  That matters for HHSA: every superfluous sift flattens the
# amplitude modulation that the second layer exists to measure, and the damage
# is monotonic in the number of sifts.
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

# ── EMD ──────────────────────────────────────────────────────────────────────
"""
    emd(signal; max_imfs, max_sift, stop_criterion, θ1, θ2, α, sd_threshold)
        → Vector{Vector{Float64}}

Decompose `signal` into Intrinsic Mode Functions (IMFs) plus a trend residue.
The last element of the returned vector is always the residue (trend).

# Keyword arguments
- `max_imfs`       : maximum number of IMFs to extract  (default 10)
- `max_sift`       : maximum sifting iterations per IMF (default 200)
- `stop_criterion` : `:rilling` (default) or `:sd`
- `θ1`, `θ2`, `α`  : Rilling thresholds (defaults 0.05, 0.5, 0.05)
- `sd_threshold`   : Huang Cauchy-style threshold, used only by `:sd` (default 0.1)

# Choosing a criterion
`:rilling` tests whether `h` is already an IMF *before* subtracting the mean
envelope, so a mono-component AM signal survives untouched.  `:sd` (Huang 1998,
eq. 5.5) always sifts at least once and is prone to over-sifting, which erodes
amplitude modulation — use it only to reproduce legacy results.

# References
Huang et al. (1998), Proc. R. Soc. Lond. A 454, 903-995.
Rilling, Flandrin & Gonçalves (2003), IEEE-EURASIP NSIP-03.
"""
function emd(signal::Vector{Float64};
             max_imfs      ::Int     = 10,
             max_sift      ::Int     = 200,
             stop_criterion::Symbol  = :rilling,
             θ1            ::Float64 = 0.05,
             θ2            ::Float64 = 0.5,
             α             ::Float64 = 0.05,
             sd_threshold  ::Float64 = 0.1)

    stop_criterion in (:rilling, :sd) ||
        throw(ArgumentError("stop_criterion must be :rilling or :sd, got $stop_criterion"))

    n  = length(signal)
    t  = Float64.(1:n)
    x  = copy(signal)
    imfs = Vector{Vector{Float64}}()

    for _ in 1:max_imfs
        h = copy(x)

        for _ in 1:max_sift
            env = _envelopes(h, t)
            env === nothing && break          # too few extrema to sift
            upper, lower = env

            if stop_criterion === :rilling
                _is_imf(upper, lower, θ1, θ2, α) && break
                h = h .- (upper .+ lower) ./ 2
            else
                h_new = h .- (upper .+ lower) ./ 2
                # Normalised SD criterion (Huang 1998, eq. 5.5)
                sd = sum((h .- h_new) .^ 2) / (sum(h .^ 2) + eps())
                h = h_new
                sd < sd_threshold && break
            end
        end

        push!(imfs, h)
        x = x .- h

        # Stop when the residue is monotonic (< 3 total extrema)
        max_r, min_r = _find_extrema(x)
        (length(max_r) + length(min_r)) < 3 && break
    end

    push!(imfs, x)   # residue / trend
    return imfs
end

# ── Empirical AM extraction by iterative normalisation ───────────────────────
"""
    _nht_amplitude(c, t; n_iter, tol) → A

Amplitude envelope of IMF `c` by iterative normalisation (Huang et al. 2009,
the "normalised Hilbert transform" pre-step).  Repeatedly divide `c` by the
spline envelope through the maxima of `|c|`; the FM part converges to unit
amplitude and the product of the dividing envelopes is the AM part.

Why this exists alongside `|hilbert(c)|`: the Hilbert envelope of an imperfect
IMF carries spurious ripples — on the (60 Hz, 6 Hz) benchmark it has 64 extrema
where the true envelope has 48 — and the second-layer EMD can mistake them for a
modulation mode.  The normalisation route builds the envelope from the extrema
directly, so it has the right count by construction.

**It is not the default, and measurement is the reason.**  Over a 12-point sweep
(f_c ∈ {40, 60, 80} Hz × f_m ∈ {2, 4, 6, 10} Hz) the direct Hilbert envelope wins
on both metrics:

| envelope   | mean Ω error | max Ω error | mean spurious energy |
|------------|--------------|-------------|----------------------|
| `:hilbert` | 0.146 Hz     | 0.315 Hz    | 0.17 %               |
| `:nht`     | 0.178 Hz     | 0.394 Hz    | 0.37 %               |

(errors are absolute values)

The one case where `:nht` looks better (60 Hz / 6 Hz, where it removes 2.07% of
spurious energy) is an outlier: in 11 of the 12 cases `:nht` *introduces*
spurious energy in bins where `:hilbert` has none.  Kept as `envelope = :nht`
for robustness checks, not as an improvement.
"""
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

# Accept any real vector (ranges, views, Float32, Int) by converting once at the
# entry point; the internals stay monomorphic Float64.
emd(signal::AbstractVector{<:Real}; kw...) = emd(collect(Float64, signal); kw...)
