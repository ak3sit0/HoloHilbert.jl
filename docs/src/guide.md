# User Guide

## Choosing a stopping criterion

`emd` defaults to `stop_criterion = :rilling` (Rilling et al., 2003). Unlike Huang's
standard-deviation criterion, it tests the IMF condition *before* subtracting the mean
envelope, so a mono-component AM signal — which already satisfies the IMF condition —
is not over-sifted.

This matters more than it sounds. Over-sifting erodes the amplitude modulation that the
second HHSA layer exists to measure, and the damage is monotonic in the number of sifts.
On a mono-component AM signal, a single superfluous sift injects spurious extrema into
the Hilbert envelope and splits the modulation across several Stage-2 modes, biasing the
recovered $\Omega$ low.

The legacy criterion remains available as `stop_criterion = :sd`, controlled by
`sd_threshold`. Use it to reproduce older results, not for new work.

## Masked sifting

`mask = :auto` enables the mode-mixing cure of Deering & Kaiser (2005) in both layers.
Stage 2 always auto-estimates its own mask frequency, since the frequency content of an
envelope is unrelated to the Stage-1 mask.

Without a mask, a carrier that shares an IMF with another component has a wandering
$\omega(t)$, and its modulation energy smears along the $\omega$ axis instead of forming
a peak. On a nested cross-scale signal, masking roughly triples the fraction of total
energy landing in the faster feature's ground-truth band — see [Benchmarks](benchmarks.md)
for the measured percentages.

There is a trade-off. On a signal that plain sifting already resolves cleanly, masking
can fragment a mode across several low-energy IMFs. Use it when mode mixing is the
diagnosed problem, not by reflex.

## Envelope extraction

`envelope` selects how the Stage-1 amplitude $A_j(t)$ is obtained:

- `:hilbert` (default) — $|z_j(t)|$ from the analytic signal.
- `:nht` — iterative normalisation (Huang et al., 2009).

`:hilbert` is the default. `:nht` is offered so that a result can be checked against an
independent envelope estimator, not as an improvement; on the clean AM benchmark the two
place the peak in slightly different bins. See [Benchmarks](benchmarks.md) for the
current numbers.

## Instantaneous frequency is signed

`instantaneous_params` returns a **signed** frequency. A negative value flags a sample
where the input is not a well-formed IMF. Taking `abs` of it would fold that onto a high
positive frequency and fabricate energy that is not in the signal, so consumers should
discard those samples instead.

## Notes and caveats

**Performance.** This implementation prioritises clarity over optimisation. For very
large signals (>100k samples), consider parallelising the inner EMD loop or using a
compiled spline library.

**Parameter tuning.** EMD is sensitive to `sd_threshold` and `max_sift`. A lower
`sd_threshold` extracts finer modes at higher cost.

**End effects.** The code reflects the outermost extremum past each boundary to reduce
end artefacts. This is simpler than the multi-extremum extension of Rilling et al.
(2003); for periodic signals, consider wrapping or extending the signal before analysis.

**Bin resolution.** The holo-spectrum is computed on a fixed 2-D grid. Adjust
`n_carrier`, `n_mod`, `f_carrier_max` and `f_mod_max` to match the frequency scales of
interest. Energy outside the grid is discarded, not clamped onto the edge bins.

**Input types.** All entry points (`emd`, `hhsa`, `instantaneous_params`) accept any real
vector — ranges, views, `Float32`, `Int` — and convert once at the boundary.

## The multiplicative / additive test

```bash
julia --project=examples examples/paper_test_multiplicative.jl
```

This builds a hybrid signal (multiplicative noise plus an additive AM carrier, both
driven at the same $\Omega$) and produces a three-panel figure. It follows the argument
of Section 2 of Huang et al. (2016) rather than reproducing their Figure 2b numerically:
the paper's own example uses $f_s = 1$ Hz with a 0.01 Hz sine, which is exercised in the
test suite instead (`test/runtests.jl`, "Paper core demonstration").
