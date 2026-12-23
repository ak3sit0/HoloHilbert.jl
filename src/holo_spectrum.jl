# Hilbert-based instantaneous parameters and the two-layer HHSA pipeline.

"""
    instantaneous_params(signal, fs) -> (amplitude, frequency)

Return the instantaneous amplitude |z(t)| and frequency (Hz) of `signal`, from
the analytic signal z = signal + i·H[signal].

The frequency is signed.  Negative samples flag an input that is not a
well-formed IMF there (riding waves, broadband content); they are not folded
onto |ω|, which would fabricate high-frequency energy.  `holo_spectrum` and
`plot_hilbert_spectrum` discard them.
"""
function instantaneous_params(signal::Vector{Float64}, fs::Float64)
    z    = DSP.hilbert(signal)
    amp  = abs.(z)
    φ    = angle.(z)
    dφ   = diff(DSP.unwrap(φ))
    push!(dφ, dφ[end])              # pad to original length (repeat last)
    freq = dφ .* (fs / (2π))        # signed — see docstring
    return amp, freq
end

instantaneous_params(signal::AbstractVector{<:Real}, fs::Real) =
    instantaneous_params(collect(Float64, signal), Float64(fs))

"""
    HoloResult

Products of a two-layer HHSA.

# Fields
- `imfs`: Stage-1 IMFs (the last is the residue)
- `carrier_amp`: instantaneous amplitude Aⱼ(t) of each Stage-1 IMF
- `carrier_freq`: instantaneous carrier frequency ωⱼ(t) (Hz)
- `mod_imfs`: Stage-2 IMFs of each Aⱼ(t), indexed `mod_imfs[j][k]`
- `mod_amp`: instantaneous amplitude of each Stage-2 IMF
- `mod_freq`: instantaneous modulation frequency Ωⱼₖ(t) (Hz)
- `fs`: sampling rate (Hz)
"""
struct HoloResult
    imfs        ::Vector{Vector{Float64}}
    carrier_amp ::Vector{Vector{Float64}}
    carrier_freq::Vector{Vector{Float64}}
    mod_imfs    ::Vector{Vector{Vector{Float64}}}
    mod_amp     ::Vector{Vector{Vector{Float64}}}
    mod_freq    ::Vector{Vector{Vector{Float64}}}
    fs          ::Float64
end

"""
    hhsa(signal, fs; envelope, mask, emd_kw...) -> HoloResult

Run Holo-Hilbert spectral analysis on `signal` sampled at `fs` Hz.

1. Stage 1: EMD of `signal` gives IMFs cⱼ(t); the Hilbert transform gives the
   amplitude Aⱼ(t) and carrier frequency ωⱼ(t) of each.
2. Stage 2: EMD of each Aⱼ(t) gives modulation IMFs; the Hilbert transform gives
   their modulation frequency Ωⱼₖ(t).

Pass the result to `holo_spectrum` to build the 2-D energy map.

# Keyword arguments
- `envelope`: `:hilbert` (default) or `:nht`.  Prefer `:hilbert`; the `:nht`
  envelope has a resolution set by the carrier period and aliases fast
  modulation once fs/ω is small.
- `mask`: `nothing` (default), `:auto`, or a Stage-1 mask frequency in cycles per
  sample.  Enables masked sifting in both layers.  Without it, a carrier that
  shares an IMF with another component has a wandering ω(t) and its modulation
  energy smears across the ω axis.
- remaining keywords are passed to `emd`
"""
function hhsa(signal::Vector{Float64}, fs::Float64;
              envelope::Symbol = :hilbert, mask = nothing, emd_kw...)

    envelope in (:hilbert, :nht) ||
        throw(ArgumentError("envelope must be :hilbert or :nht, got $envelope"))

    # Stage 2 always auto-estimates its own mask: the frequency content of an
    # amplitude envelope is data-dependent and unrelated to the Stage-1 mask.
    mask2 = mask === nothing ? nothing : :auto

    imfs = emd(signal; mask_freq = mask, emd_kw...)
    t_idx = Float64.(1:length(signal))

    carrier_amp  = Vector{Vector{Float64}}()
    carrier_freq = Vector{Vector{Float64}}()
    mod_imfs     = Vector{Vector{Vector{Float64}}}()
    mod_amp      = Vector{Vector{Vector{Float64}}}()
    mod_freq     = Vector{Vector{Vector{Float64}}}()

    for imf in imfs
        amp_j, freq_j = instantaneous_params(imf, fs)
        envelope === :nht && (amp_j = _nht_amplitude(imf, t_idx))
        push!(carrier_amp,  amp_j)
        push!(carrier_freq, freq_j)

        # Holo step: EMD the amplitude envelope of this IMF
        amp_imfs_j = emd(amp_j; mask_freq = mask2, emd_kw...)

        mod_imfs_j = Vector{Vector{Float64}}()
        mod_amp_j  = Vector{Vector{Float64}}()
        mod_freq_j = Vector{Vector{Float64}}()

        for amp_imf in amp_imfs_j
            a_jk, f_jk = instantaneous_params(amp_imf, fs)
            push!(mod_imfs_j, amp_imf)
            push!(mod_amp_j,  a_jk)
            push!(mod_freq_j, f_jk)
        end

        push!(mod_imfs, mod_imfs_j)
        push!(mod_amp,  mod_amp_j)
        push!(mod_freq, mod_freq_j)
    end

    return HoloResult(imfs, carrier_amp, carrier_freq,
                      mod_imfs, mod_amp, mod_freq, fs)
end

hhsa(signal::AbstractVector{<:Real}, fs::Real; kw...) =
    hhsa(collect(Float64, signal), Float64(fs); kw...)

# A Stage-2 mode enters H(ω, Ω) only if it satisfies the zero-local-mean IMF
# condition.  Since Aⱼ(t) > 0, the EMD of an envelope always yields one
# non-oscillatory component carrying its DC level; its energy would swamp the
# spectrum at Ω ≈ 0.
function _is_oscillatory(m::AbstractVector{<:Real}, dc_tol::Real)
    n = length(m)
    n == 0 && return false
    rms = sqrt(sum(abs2, m) / n)
    rms > 0 || return false
    return abs(sum(m) / n) < dc_tol * rms
end

# Bin j spans [axis[j], axis[j+1]), the last one running to fmax, so that
# `searchsortedlast` indexes correctly for linear and geometric axes alike.
function _freq_axis(spacing::Symbol, fmin::Float64, fmax::Float64, n::Int)
    spacing === :linear && return collect(range(0.0, fmax, length = n))
    spacing === :log || throw(ArgumentError("spacing must be :linear or :log, got $spacing"))
    fmin > 0 || throw(ArgumentError("log spacing needs a positive minimum, got $fmin"))
    fmin < fmax || throw(ArgumentError("need fmin < fmax, got $fmin ≥ $fmax"))
    return exp.(collect(range(log(fmin), log(fmax), length = n)))
end

# Bin widths for the density normalisation: raw sums over bins of unequal width
# are not comparable.
function _bin_widths(axis::Vector{Float64}, fmax::Float64)
    n = length(axis)
    w = Vector{Float64}(undef, n)
    @inbounds for i in 1:n-1
        w[i] = axis[i+1] - axis[i]
    end
    w[n] = max(fmax - axis[n], eps())
    return w
end

"""
    holo_spectrum(result; n_carrier, n_mod, f_carrier_max, f_mod_max,
                  enforce_constraint, dc_tol, density, spacing,
                  f_carrier_min, f_mod_min) -> (carrier_axis, mod_axis, H)

Bin the energy A²(t) of each Stage-2 IMF into a 2-D histogram over carrier
frequency ω and modulation frequency Ω.

Excluded from the sum: the Stage-1 residue, the Stage-2 residue of every
envelope, and any Stage-2 mode that fails the zero-local-mean IMF condition
(the DC level of the envelope, controlled by `dc_tol`).  Energy outside
`f_carrier_max` or `f_mod_max` is discarded, not clamped onto the edge bin.

# Keyword arguments
- `n_carrier`, `n_mod`: number of bins along ω and Ω (defaults 128, 64)
- `f_carrier_max`, `f_mod_max`: axis maxima in Hz (defaults fs/2, fs/4)
- `enforce_constraint`: discard pairs with ω ≤ Ω (default `true`).  An envelope
  cannot oscillate faster than its carrier.  Set `false` for signals without a
  genuine carrier, such as fully modulated noise; the energy admitted into
  Ω ≥ ω is unphysical, so interpret it with care.
- `dc_tol`: tolerance of the zero-local-mean test (default 0.5)
- `density`: if `true`, divide by bin area and sample interval so that
  `sum(H) * Δω * ΔΩ` equals the total energy at any grid resolution; the default
  `false` returns raw bin sums, whose total is grid-independent but whose
  individual bins are not
- `spacing`: `:linear` (default) or `:log`, with minima `f_carrier_min` and
  `f_mod_min`.  `:log` concentrates resolution at low frequency and biases the
  density toward slow carriers; use it to compare with published log-axis
  figures, together with `density = true`.

# Returns
- `carrier_axis`: ω axis (Hz), length `n_carrier`
- `mod_axis`: Ω axis (Hz), length `n_mod`
- `H`: energy matrix of size `n_mod × n_carrier`, in units of A²
"""
function holo_spectrum(result::HoloResult;
                       n_carrier         ::Int     = 128,
                       n_mod             ::Int     = 64,
                       f_carrier_max     ::Float64 = result.fs / 2,
                       f_mod_max         ::Float64 = result.fs / 4,
                       enforce_constraint::Bool    = true,
                       dc_tol            ::Float64 = 0.5,
                       density           ::Bool    = false,
                       spacing           ::Symbol  = :linear,
                       f_carrier_min     ::Float64 = 1.0,
                       f_mod_min         ::Float64 = 0.01)

    carrier_axis = _freq_axis(spacing, f_carrier_min, f_carrier_max, n_carrier)
    mod_axis     = _freq_axis(spacing, f_mod_min,     f_mod_max,     n_mod)
    ω_lo = spacing === :log ? f_carrier_min : 0.0
    Ω_lo = spacing === :log ? f_mod_min     : 0.0

    H = zeros(n_mod, n_carrier)

    n_imfs = length(result.imfs)
    for j in 1:n_imfs-1                       # skip Stage-1 residue (trend)
        ω_j   = result.carrier_freq[j]
        modes = result.mod_imfs[j]
        for k in 1:length(modes)-1            # skip Stage-2 residue
            _is_oscillatory(modes[k], dc_tol) || continue

            Ω_jk = result.mod_freq[j][k]
            A_jk = result.mod_amp[j][k]
            for t in eachindex(ω_j)
                ω = ω_j[t]
                Ω = Ω_jk[t]

                # Discard out-of-grid energy rather than clamping it to an edge
                (ω_lo <= ω <= f_carrier_max) || continue
                (Ω_lo <= Ω <= f_mod_max)     || continue
                enforce_constraint && ω <= Ω && continue

                ci = clamp(searchsortedlast(carrier_axis, ω), 1, n_carrier)
                mi = clamp(searchsortedlast(mod_axis,     Ω), 1, n_mod)
                H[mi, ci] += A_jk[t]^2
            end
        end
    end

    if density
        # Energy density: sum(H[i,j] * Δω[j] * ΔΩ[i]) = Σ A²(t) Δt
        Δω = _bin_widths(carrier_axis, f_carrier_max)
        ΔΩ = _bin_widths(mod_axis,     f_mod_max)
        @inbounds for j in 1:n_carrier, i in 1:n_mod
            H[i, j] /= result.fs * Δω[j] * ΔΩ[i]
        end
    end

    return carrier_axis, mod_axis, H
end
