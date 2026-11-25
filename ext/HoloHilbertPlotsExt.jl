module HoloHilbertPlotsExt

using HoloHilbert: HoloHilbert, HoloResult, holo_spectrum
import Plots

function HoloHilbert.plot_imfs(result::HoloResult; title::String = "Stage-1 IMFs")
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

function HoloHilbert.plot_holo_spectrum(result::HoloResult;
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

function HoloHilbert.plot_hilbert_spectrum(result::HoloResult;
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

end # module
