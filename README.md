# HoloHilbert.jl

[![CI](https://github.com/ak3sit0/HoloHilbert.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ak3sit0/HoloHilbert.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://ak3sit0.github.io/HoloHilbert.jl/dev/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Julia](https://img.shields.io/badge/Julia-%E2%89%A5%201.10-purple.svg)](https://julialang.org/)

Holo-Hilbert Spectral Analysis in pure Julia, following Huang et al. (2016).

Fourier analysis cannot detect *multiplicative* interactions in a signal. When a slow
modulation multiplies a carrier rather than adding to it, the modulation frequency never
appears as a spectral line — it scatters into sidebands, or smears across the noise
floor. HHSA applies a second Hilbert transform to the EMD amplitude envelope and
measures that modulation frequency directly, resolving energy in
(carrier $\omega$ × modulation $\Omega$) space.

![Fourier (panel b) shows only sidebands; the holo-spectrum (panel c) resolves the modulation](output/paper_multiplicative_fig.png)

> A hybrid signal: multiplicative noise plus an additive AM carrier, both driven at
> $\Omega = 0.3$ Hz. Panel (b): the Fourier spectrum shows the carrier and its sidebands,
> but the noise floor at $\Omega$ is flat — the modulation frequency itself never
> appears. Panel (c): the holo-spectrum resolves it. The triangular support is the
> physical constraint $\omega > \Omega$.

## Installation

```julia
using Pkg
Pkg.add("HoloHilbert")
```

## Quickstart

```julia
using HoloHilbert

fs = 512.0
t  = (0:2047) ./ fs
x  = @. (1 + 0.8sin(2π * 6 * t)) * sin(2π * 60 * t)   # 60 Hz carrier, 6 Hz modulation

result = hhsa(x, fs; max_imfs = 8)

# Match the grid to the frequency scales you care about; the defaults span fs/2 × fs/4
ω_ax, Ω_ax, H = holo_spectrum(result; n_carrier = 256, n_mod = 128,
                              f_carrier_max = 150.0, f_mod_max = 30.0)
idx = argmax(H)
(carrier = ω_ax[idx[2]], modulation = Ω_ax[idx[1]])   # ≈ (59.4, 5.9) Hz
```

With `Plots` loaded, `plot_holo_spectrum(result)` renders the spectrum, and
`plot_imfs` / `plot_hilbert_spectrum` cover the Stage-1 decomposition.

## Features

- **Pure Julia EMD** — cubic-spline envelopes, plateau-aware extrema detection, mirror
  boundary extension, and the Rilling et al. (2003) stopping criterion by default.
- **Two-layer pipeline** — carrier $\omega(t)$ and modulation $\Omega(t)$ from one call.
- **Masked sifting** (opt in with `mask = :auto`) — the Deering & Kaiser (2005)
  mode-mixing cure, applied in both layers.
- **Physically constrained** — the $\omega > \Omega$ condition of the paper is enforced
  by default, and the non-oscillatory DC level of the envelope is excluded.
- **Light dependencies** — only `DSP.jl` is required. The plotting helpers load as a
  package extension when you run `using Plots`.

## Documentation

- [Theory](https://ak3sit0.github.io/HoloHilbert.jl/dev/theory/) — what HHSA is, why Fourier fails, the $\omega > \Omega$ constraint
- [User guide](https://ak3sit0.github.io/HoloHilbert.jl/dev/guide/) — stopping criteria, masked sifting, envelope choice, caveats
- [Benchmarks](https://ak3sit0.github.io/HoloHilbert.jl/dev/benchmarks/) — accuracy against known ground truth
- [API reference](https://ak3sit0.github.io/HoloHilbert.jl/dev/api/) — full parameter documentation

All exported functions are documented; `?hhsa` at the REPL works too.

## Examples

```bash
julia --project=examples examples/demo.jl
julia --project=examples examples/paper_test_multiplicative.jl
```

An interactive walkthrough of the paper benchmarks lives in
`notebooks/hhsa_paper_demo.ipynb`.

## Citation

This package implements the algorithm of Huang et al.; please cite the original work:

> Huang, N. E., Hu, K., Yang, A. C. C., Chang, H.-C., Jia, D., Liang, W.-K., Yeh, J.-R.,
> Kao, C.-L., & Liu, C. (2016). *On Holo-Hilbert spectral analysis: a full informational
> spectral representation for nonlinear and non-stationary data.*
> Phil. Trans. R. Soc. A **374**, 20150196.
> [doi:10.1098/rsta.2015.0196](https://doi.org/10.1098/rsta.2015.0196)

Further references are listed in the [theory page](https://ak3sit0.github.io/HoloHilbert.jl/dev/theory/#references).

## Feedback

Open an issue on [GitHub](https://github.com/ak3sit0/HoloHilbert.jl), or contact the
maintainer at [akejja@estudiantes.fisica.unam.mx](mailto:akejja@estudiantes.fisica.unam.mx).
