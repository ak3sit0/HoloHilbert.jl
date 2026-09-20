# Benchmarks

Every number on this page is computed when the documentation is built. Nothing here is
a hand-written claim, so these figures cannot drift out of step with the code.

## Clean AM signal

The cleanest possible test: no noise, known ground truth, modulation index below 1 so
the envelope never rectifies.

$$x(t) = \left[1 + 0.8\sin(2\pi \cdot 6 t)\right]\sin(2\pi \cdot 60 t)$$

The holo-spectrum peak should land near $(\omega, \Omega) = (60, 6)$ Hz.

```@example clean
using HoloHilbert

fs  = 512.0
t   = (0:round(Int, 4fs)-1) ./ fs
x   = @. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t)

result        = hhsa(x, fs; max_imfs = 6)
ω_ax, Ω_ax, H = holo_spectrum(result; n_carrier = 256, n_mod = 128,
                              f_carrier_max = 150.0, f_mod_max = 30.0)

idx = argmax(H)
(carrier = ω_ax[idx[2]], modulation = Ω_ax[idx[1]])
```

Ground truth is `(carrier = 60.0, modulation = 6.0)`.

## Cost of the legacy stopping criterion

The Huang SD criterion always sifts at least once. On a signal that already satisfies
the IMF condition, that single superfluous sift biases the recovered $\Omega$ low.

```@example clean
function peak_Ω(criterion)
    r = hhsa(x, fs; max_imfs = 6, stop_criterion = criterion)
    ω, Ω, H = holo_spectrum(r; n_carrier = 256, n_mod = 128,
                            f_carrier_max = 150.0, f_mod_max = 30.0)
    Ω[argmax(H)[1]]
end

(rilling = peak_Ω(:rilling), sd = peak_Ω(:sd), truth = 6.0)
```

## Envelope method comparison

`:hilbert` is the default; `:nht` is offered for robustness checks.

```@example clean
function peak(env)
    r = hhsa(x, fs; max_imfs = 6, envelope = env)
    ω, Ω, H = holo_spectrum(r; n_carrier = 256, n_mod = 128,
                            f_carrier_max = 150.0, f_mod_max = 30.0)
    idx = argmax(H)
    (ω[idx[2]], Ω[idx[1]])
end

(hilbert = peak(:hilbert), nht = peak(:nht))
```

## Density normalisation is grid-invariant

With `density = true`, $\iint H \, d\omega \, d\Omega$ equals the total energy at any
grid resolution. Note this makes the *integral* grid-invariant, not the peak: a
near-monochromatic feature concentrates into fewer bins as the grid refines, so its peak
density grows — the correct behaviour for a density.

```@example clean
map((128, 256, 512)) do nc
    ω, Ω, H = holo_spectrum(result; n_carrier = nc, n_mod = nc ÷ 2,
                            f_carrier_max = 150.0, f_mod_max = 30.0,
                            density = true)
    sum(H) * (ω[2] - ω[1]) * (Ω[2] - Ω[1])
end
```

## Masked sifting on a nested cross-scale signal

A 37 Hz carrier amplitude-modulated at 5 Hz, itself riding a 5 Hz carrier modulated at
0.5 Hz, plus noise. Ground truth: features at $(\omega, \Omega) = (5, 0.5)$ and
$(37, 5)$ Hz.

Peak ranking is the wrong instrument here — a single feature can occupy several adjacent
bins. What the mask actually buys is measured as the fraction of total holo-spectrum
energy landing inside each ground-truth band.

```@example nested
using HoloHilbert, Random

fs   = 200.0
N    = 4000
tt   = (0:N-1) ./ fs
slow = @. sin(2π * 5 * tt) * (0.5 + cos(2π * 0.5 * tt) / 2)
fast = @. 0.5 * sin(2π * 37 * tt) * (slow + (0.5 + cos(2π * 0.5 * tt) / 2))
x    = collect(Float64, slow .+ fast .+ 0.1 .* randn(MersenneTwister(7), N))

"Percentage of total energy inside a (ω, Ω) band."
function band(r, ωlo, ωhi, Ωlo, Ωhi)
    ω, Ω, H = holo_spectrum(r; n_carrier = 128, n_mod = 64,
                            f_carrier_max = 100.0, f_mod_max = 32.0)
    sum(H[findall(v -> Ωlo <= v <= Ωhi, Ω),
          findall(v -> ωlo <= v <= ωhi, ω)]) / sum(H) * 100
end

plain  = hhsa(x, fs; max_imfs = 7)
masked = hhsa(x, fs; max_imfs = 7, mask = :auto)

(fast_feature = (plain = band(plain,  30, 45, 4.0,  6.0),
                 masked = band(masked, 30, 45, 4.0,  6.0)),
 slow_feature = (plain = band(plain,   3,  7, 0.25, 0.75),
                 masked = band(masked,  3,  7, 0.25, 0.75)))
```

Both percentages are expected to rise with the mask; the same comparison is asserted in
the test suite (`test/runtests.jl`, "masked sifting").
