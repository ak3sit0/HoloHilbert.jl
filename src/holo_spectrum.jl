# ─────────────────────────────────────────────────────────────────────────────
# holo_spectrum.jl  –  Hilbert-based instantaneous parameters + two-layer HHSA
#
# Reference: Huang et al. (2016) Phil. Trans. R. Soc. A 374, 20150206
#            "On Holo-Hilbert spectral analysis: a full informational spectral
#             representation for nonlinear and non-stationary data"
# ─────────────────────────────────────────────────────────────────────────────

# ── Instantaneous amplitude and frequency ────────────────────────────────────
"""
    instantaneous_params(signal, fs) → (amplitude, frequency)

Return the instantaneous amplitude and frequency (in Hz) of `signal`
via the Hilbert analytic signal.

`DSP.hilbert` returns the analytic signal z = signal + i·H[signal].
Amplitude  A(t)  = |z(t)|
Frequency  ω(t)  = (1/2π) · dθ/dt  where θ = arg(z)

Paper eq. 1.3: x(t) = Σ aⱼ(t)·cos θⱼ(t)

The returned frequency is **signed**.  A negative instantaneous frequency is the
standard diagnostic that the input is not a well-formed IMF at that instant
(riding waves, broadband content).  Do not take its absolute value: folding
ω < 0 onto |ω| fabricates high-frequency energy that is not in the signal.  For
a clean tonal IMF no sample is negative; for an IMF of broadband noise ~10% are,
reaching −fs/2.  Consumers (`holo_spectrum`, `plot_hilbert_spectrum`) discard
those samples instead.
"""
function instantaneous_params(signal::Vector{Float64}, fs::Float64)
    z    = DSP.hilbert(signal)
    amp  = abs.(z)
    φ    = angle.(z)
    dφ   = diff(DSP.unwrap(φ))
    push!(dφ, dφ[end])              # pad to original length (repeat last)
    freq = dφ .* (fs / (2π))        # signed — see note above
    return amp, freq
end

instantaneous_params(signal::AbstractVector{<:Real}, fs::Real) =
    instantaneous_params(collect(Float64, signal), Float64(fs))

# ── Result container ──────────────────────────────────────────────────────────
"""
    HoloResult

Holds all intermediate and final products of a two-layer HHSA.

Fields
──────
- `imfs`        : Stage-1 IMFs  (one vector per IMF, last is residue)
- `carrier_amp` : Aⱼ(t) – instantaneous amplitude of each Stage-1 IMF
- `carrier_freq`: ωⱼ(t) – instantaneous carrier frequency (Hz)
- `mod_imfs`    : Stage-2 IMFs of each Aⱼ(t); mod_imfs[j][k]
- `mod_amp`     : instantaneous amplitude of each Stage-2 IMF
- `mod_freq`    : Ω_{j,k}(t) – instantaneous modulation frequency (Hz)
- `fs`          : sample rate used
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

# ── Two-layer HHSA ─────────────────────────────────────────────────────────────
"""
    hhsa(signal, fs; emd_kw...) → HoloResult

Perform Holo-Hilbert Spectral Analysis on `signal` sampled at `fs` Hz.

Algorithm (paper Section 3, eq. 3.1)
─────────────────────────────────────
1. **Stage 1** – EMD of `signal` → IMFs {cⱼ(t)}
2.  For each cⱼ: Hilbert transform → amplitude Aⱼ(t), carrier freq ωⱼ(t)
3. **Stage 2 (the Holo step)** – EMD of Aⱼ(t) → modulation IMFs {a_{jk}(t)}
4.  For each a_{jk}: Hilbert transform → modulation freq Ω_{jk}(t)

The nested structure implements eq. 3.2:
    aⱼ(t) = Σₖ [ Re Σₗ a_{jkl}(t)·e^{i∫Ωₗdτ} … ] · e^{i∫Ωₖdτ}

The output is fed to `holo_spectrum` to build the 2D energy map H(ω, Ω).

# Keyword arguments
- `envelope` : `:hilbert` (default) or `:nht`.  Prefer `:hilbert`; a peak-
  interpolation envelope has a temporal resolution set by the carrier period,
  so it aliases the modulation once fs/ω is modest (see `_nht_amplitude`).
- `mask`     : `nothing` (default), `:auto`, or a Stage-1 mask frequency in
  cycles per sample.  Enables masked sifting in **both** layers, which is what
  the reference HHSA toolbox does.  Without it, a carrier that shares an IMF
  with another component has a wandering ω(t), and its modulation energy smears
  across the ω axis instead of forming a peak.
- remaining keywords pass through to `emd`.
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

        # Holo step: EMD the amplitude envelope of this IMF (eq. 3.1, left column)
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

# ── Holo Spectrum (2-D energy map) ────────────────────────────────────────────

# A Stage-2 mode contributes to H(ω, Ω) only if it is genuinely oscillatory,
# i.e. it satisfies the zero-local-mean IMF condition.  Because A_j(t) > 0, the
# EMD of an envelope always yields one non-oscillatory component carrying the DC
# level of the envelope.  Its Hilbert amplitude and phase are meaningless, and
# its energy (≈ mean(A_j)²·N) swamps the spectrum at Ω ≈ 0.  Paper eq. 3.1 keeps
# only the oscillatory part of a_j(t); the trend r_j(t) is discarded.
function _is_oscillatory(m::AbstractVector{<:Real}, dc_tol::Real)
    n = length(m)
    n == 0 && return false
    rms = sqrt(sum(abs2, m) / n)
    rms > 0 || return false
    return abs(sum(m) / n) < dc_tol * rms
end

# ── Frequency axes ───────────────────────────────────────────────────────────
# Bin j spans [axis[j], axis[j+1]), the last one running to fmax, so that
# `searchsortedlast` indexes correctly for uniform and geometric axes alike.
function _freq_axis(spacing::Symbol, fmin::Float64, fmax::Float64, n::Int)
    spacing === :linear && return collect(range(0.0, fmax, length = n))
    spacing === :log || throw(ArgumentError("spacing must be :linear or :log, got $spacing"))
    fmin > 0 || throw(ArgumentError("log spacing needs a positive minimum, got $fmin"))
    fmin < fmax || throw(ArgumentError("need fmin < fmax, got $fmin ≥ $fmax"))
    return exp.(collect(range(log(fmin), log(fmax), length = n)))
end

# Width of each bin, needed for the density normalisation.  On a log axis these
# span orders of magnitude, so raw bin sums are not comparable between bins:
# a wide high-frequency bin collects more energy merely by being wide.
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
                  enforce_constraint, dc_tol)
        → (carrier_axis, mod_axis, H)

Bin the energy A²(t) from each Stage-2 IMF into a 2-D histogram indexed by
carrier frequency ω and modulation frequency Ω.

Modes excluded from the sum
───────────────────────────
- the Stage-1 residue (a trend, it has no carrier frequency);
- the Stage-2 residue of every envelope;
- any Stage-2 mode failing the zero-local-mean IMF condition, i.e. the DC level
  of the envelope (`dc_tol`, see `_is_oscillatory`).  Keeping it would place the
  bulk of the energy at Ω ≈ 0 and mask the true modulation.

Physical constraint (paper Section 3), `enforce_constraint = true`
──────────────────────────────────────────────────────────────────
    ω > Ω, because Ω is derived from the slowly varying amplitude of a wave
    whose carrier frequency is ω; an envelope cannot oscillate faster than the
    wave it envelopes.  Any (ω, Ω) pair violating this is discarded.

Set `enforce_constraint = false` for signals with no genuine carrier (e.g. fully
modulated noise, where the "carrier" is a broadband EMD mode and ω(t) is not a
meaningful frequency).  Doing so admits energy into the half-plane Ω ≥ ω, which
the paper regards as unphysical — interpret it with care.

Out-of-range energy (ω > `f_carrier_max` or Ω > `f_mod_max`) is **discarded**,
not clamped onto the edge bin, which would otherwise pile a broad frequency
range onto a single column.

Normalisation
─────────────
By default `H` holds raw bin sums of A², so `sum(H)` is grid-independent but an
individual bin value is not — doubling `n_carrier` roughly halves it.  Pass
`density = true` to divide by the bin area and the sample interval, so that

    sum(H) * Δω * ΔΩ  ==  Σ A²(t) · Δt  ==  total energy

holds exactly at any grid resolution.  Note that this makes the *integral*
grid-independent, not the peak value: for a near-monochromatic signal the energy
concentrates into ever fewer bins as the grid refines, so the peak density grows
— the correct behaviour for the density of a near-singular distribution.

Axis spacing, `spacing = :linear` (default) or `:log`
─────────────────────────────────────────────────────
`:log` builds geometric axes from `f_carrier_min` / `f_mod_min` to the maxima,
matching the convention of the Python `emd` package.  **It is not an
improvement, and the reason is geometric.**  On a 1–100 Hz axis with 128 bins a
bin at 37 Hz is 1.34 Hz wide against 0.787 Hz for the linear grid, while a bin
at 5 Hz is 0.18 Hz wide.  Log spacing therefore concentrates resolution at low
frequency and biases the density towards slow carriers: on the nested test
signal of Quinn et al. (2021) the (37, 5) Hz feature drops from the 2nd-ranked
density bin to the 72nd.  Offered for comparison with published figures that
use log axes, not as a default.

Note also that `density = true` is what makes bins comparable on a log axis at
all — bin widths there span orders of magnitude, so a raw sum rewards a wide
bin merely for being wide.

Returns
───────
- `carrier_axis` : frequency axis for ω (Hz), length n_carrier
- `mod_axis`     : frequency axis for Ω (Hz), length n_mod
- `H`            : energy matrix, shape (n_mod × n_carrier), units A²

H[i, j] = Σ_{t: ω_j(t)≈carrier_axis[j], Ω_{jk}(t)≈mod_axis[i]} A²_{jk}(t)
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
        # Convert the raw bin sums into an energy density, so that
        #     ΣᵢⱼH[i,j]·Δωⱼ·ΔΩᵢ = Σ A²(t)·Δt = total energy,
        # which makes H comparable across grid resolutions — and, on a log
        # axis, between bins of very different width.
        Δω = _bin_widths(carrier_axis, f_carrier_max)
        ΔΩ = _bin_widths(mod_axis,     f_mod_max)
        @inbounds for j in 1:n_carrier, i in 1:n_mod
            H[i, j] /= result.fs * Δω[j] * ΔΩ[i]
        end
    end

    return carrier_axis, mod_axis, H
end

# ── Plotting helpers ──────────────────────────────────────────────────────────
"""
    plot_imfs(result; title)

Stack plot of the Stage-1 IMFs and residue.
"""
function plot_imfs(result::HoloResult; title::String = "Stage-1 IMFs")
    n_imfs = length(result.imfs)
    n      = length(result.imfs[1])
    t      = (0:n-1) ./ result.fs

    plots = []
    for (i, imf) in enumerate(result.imfs)
        label = i < n_imfs ? "IMF $i" : "Residue"
        push!(plots, Plots.plot(t, imf; label, ylabel = label,
                                linewidth = 1.5, legend = :topright))
    end
    return Plots.plot(plots...; layout = (n_imfs, 1),
                      suptitle = title, size = (800, 150 * n_imfs))
end

"""
    plot_holo_spectrum(result; kwargs...)

2-D heatmap of carrier frequency ω (x-axis) vs. modulation frequency Ω (y-axis).
With the default `enforce_constraint = true`, energy in the forbidden half-plane
(Ω ≥ ω) is excluded by `holo_spectrum`.
The diagonal ω = Ω is plotted as a reference line (paper Fig. 6c solid line).
"""
function plot_holo_spectrum(result::HoloResult;
                            n_carrier         ::Int     = 128,
                            n_mod             ::Int     = 64,
                            f_carrier_max     ::Float64 = result.fs / 2,
                            f_mod_max         ::Float64 = result.fs / 4,
                            enforce_constraint::Bool    = true,
                            dc_tol            ::Float64 = 0.5,
                            title             ::String  = "Holo-Hilbert Spectrum")
    ω_ax, Ω_ax, H = holo_spectrum(result;
                                  n_carrier, n_mod,
                                  f_carrier_max, f_mod_max,
                                  enforce_constraint, dc_tol)

    p = Plots.heatmap(ω_ax, Ω_ax, H;
                      xlabel         = "Carrier frequency ω (Hz)",
                      ylabel         = "Modulation frequency Ω (Hz)",
                      title,
                      color          = :viridis,
                      colorbar_title = "Energy (A²)",
                      size           = (800, 400))

    # Overlay the ω = Ω boundary line (paper Fig. 6c solid line)
    diag_max = min(f_carrier_max, f_mod_max)
    Plots.plot!(p, [0.0, diag_max], [0.0, diag_max];
                label     = "ω = Ω boundary",
                color     = :white,
                linestyle = :dash,
                linewidth = 1.5)
    return p
end

"""
    plot_hilbert_spectrum(result; n_freq, f_max, title)

Classic Hilbert spectrum: time (x) × carrier frequency (y), coloured by amplitude.
"""
function plot_hilbert_spectrum(result::HoloResult;
                               n_freq ::Int     = 128,
                               f_max  ::Float64 = result.fs / 2,
                               title  ::String  = "Hilbert Spectrum")
    n      = length(result.imfs[1])
    fs     = result.fs
    t      = (0:n-1) ./ fs
    f_axis = range(0.0, f_max, length = n_freq)
    Δf     = step(f_axis)

    H2 = zeros(n_freq, n)
    for j in 1:length(result.imfs)-1    # skip residue
        amp_j  = result.carrier_amp[j]
        freq_j = result.carrier_freq[j]
        for ti in 1:n
            # Discard out-of-range and negative instantaneous frequencies rather
            # than clamping them onto the edge bins (see `instantaneous_params`)
            (0.0 <= freq_j[ti] <= f_max) || continue
            fi = clamp(round(Int, freq_j[ti] / Δf) + 1, 1, n_freq)
            H2[fi, ti] += amp_j[ti]
        end
    end

    return Plots.heatmap(t, collect(f_axis), H2;
                         xlabel         = "Time (s)",
                         ylabel         = "Frequency (Hz)",
                         title,
                         color          = :hot,
                         colorbar_title = "Amplitude",
                         size           = (900, 400))
end
