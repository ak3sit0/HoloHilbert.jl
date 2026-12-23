module HoloHilbert

using DSP

include("emd.jl")
include("holo_spectrum.jl")

# Methods are defined in ext/HoloHilbertPlotsExt.jl and load with `using Plots`.
"""
    plot_imfs(result; title)

Stack plot of the Stage-1 IMFs and residue.
"""
function plot_imfs end

"""
    plot_holo_spectrum(result; kwargs...)

2-D heatmap of carrier frequency ω (x-axis) vs. modulation frequency Ω (y-axis).
The diagonal ω = Ω is drawn as a reference line; with the default
`enforce_constraint = true`, `holo_spectrum` excludes the half-plane Ω ≥ ω.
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
