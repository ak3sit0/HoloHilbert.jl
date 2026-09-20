# HoloHilbert.jl

Holo-Hilbert Spectral Analysis in pure Julia, following Huang et al. (2016).

Fourier analysis cannot detect *multiplicative* interactions in a signal. When a slow
modulation multiplies a carrier rather than adding to it, the modulation frequency never
appears as a spectral line — it is scattered into sidebands, or smeared across the noise
floor. HHSA applies a second Hilbert transform to the EMD amplitude envelope and
measures that modulation frequency directly.

## Installation

```julia
using Pkg
Pkg.add("HoloHilbert")
```

## Quickstart

```@example
using HoloHilbert

fs = 512.0
t  = (0:2047) ./ fs
x  = @. (1 + 0.8sin(2π * 6 * t)) * sin(2π * 60 * t)

result = hhsa(x, fs; max_imfs = 8)

ω_ax, Ω_ax, H = holo_spectrum(result; n_carrier = 256, n_mod = 128,
                              f_carrier_max = 150.0, f_mod_max = 30.0)
idx = argmax(H)
(carrier = ω_ax[idx[2]], modulation = Ω_ax[idx[1]])
```

With `Plots` loaded, `plot_holo_spectrum(result)` renders the 2-D spectrum.

## Contents

```@contents
Pages = ["theory.md", "guide.md", "benchmarks.md", "api.md"]
Depth = 2
```
