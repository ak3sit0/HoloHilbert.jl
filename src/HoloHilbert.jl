# ─────────────────────────────────────────────────────────────────────────────
# HoloHilbert.jl  –  Holo-Hilbert Spectral Analysis in pure Julia
#
# Two external dependencies only:
#   • DSP.jl   – Hilbert transform + phase unwrapping (well-maintained, stable)
#   • Plots.jl – visualisation, loaded as a package extension (ext/)
#
# No EmpiricalModeDecomposition.jl: the EMD sifting is implemented here in
# pure Julia (no Dierckx, no BinaryProvider, works on Julia ≥ 1.6).
# ─────────────────────────────────────────────────────────────────────────────
module HoloHilbert

using DSP

include("emd.jl")
include("holo_spectrum.jl")

# Plotting methods are defined in ext/HoloHilbertPlotsExt.jl; `using Plots` activates them.
"""
    plot_imfs(result; title)

Stack plot of the Stage-1 IMFs and residue.
"""
function plot_imfs end

"""
    plot_holo_spectrum(result; kwargs...)

2-D heatmap of carrier frequency ω (x-axis) vs. modulation frequency Ω (y-axis).
With the default `enforce_constraint = true`, energy in the forbidden half-plane
(Ω ≥ ω) is excluded by `holo_spectrum`.
The diagonal ω = Ω is plotted as a reference line (paper Fig. 6c solid line).
"""
function plot_holo_spectrum end

"""
    plot_hilbert_spectrum(result; n_freq, f_max, title)

Classic Hilbert spectrum: time (x) × carrier frequency (y), coloured by amplitude.
"""
function plot_hilbert_spectrum end

export emd,
       instantaneous_params,
       hhsa, HoloResult,
       holo_spectrum,
       plot_imfs,
       plot_holo_spectrum,
       plot_hilbert_spectrum

end # module
