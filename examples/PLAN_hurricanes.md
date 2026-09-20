<title>Plan — Atlantic Hurricane HHSA Demo</title>

# Plan: HHSA on Atlantic hurricane activity (1878–2023)

Target output: **one figure** for LinkedIn/Reddit + one reproducible script
`examples/hurricanes_ace.jl`. Not a paper. But every number in the figure must
survive the first meteorologist who reads it.

---

## 0. The claim

Standard spectral analysis of Atlantic hurricane activity finds two things:
an **interannual** band (~3–7 yr, ENSO-driven) and a **multidecadal** band
(~60–70 yr, AMO). Fourier reports them as two independent peaks and *cannot
distinguish* between:

```
additive:        x(t) = ENSO(t) + AMO(t)
multiplicative:  x(t) = [1 + AMO(t)] · ENSO(t)
```

Both give the same power spectrum. They are completely different physics.

**Hypothesis to test:** the record is multiplicative — the AMO sets the
*amplitude* of interannual swings, it does not merely add to them. Quiet AMO
phases have small ENSO swings; active phases have large ones.

In HHSA coordinates: carrier `ω` in the interannual band, modulation `Ω` in
the multidecadal band. The `ω > Ω` constraint holds naturally.

**Headline if it works:** *"ENSO and the AMO are not two independent knobs.
One is the volume dial on the other."*

---

## 1. Data

| Item | Choice | Why |
|---|---|---|
| Source | NOAA HURDAT2 (`nhc.noaa.gov/data/hurdat2.txt`) | Single file, public, no key, 1851–present |
| Primary series | Seasonal **ACE** = `1e-4 · Σ Vmax²` over 6-hourly fixes with Vmax ≥ 34 kt | Standard integrated metric; smooth, one value per year |
| Window | **1878–2023** (146 points) | See §4 |
| Robustness series | US **landfalling** hurricane count | Homogeneous back to 1851 — immune to the at-sea undercount |

Sampling: `fs = 1` yr⁻¹. Detrend linearly and standardize before HHSA (we care
about modulation structure, not the warming trend or absolute amplitude).

---

## 2. Resolution budget — do this arithmetic *before* running anything

`T = 146 yr`. Usable modulation floor is `Ω_min ≈ 3/T ≈ 0.021 yr⁻¹`, i.e.
**modulation periods above ~48 yr are not resolvable.**

The AMO at ~65 yr is **past that edge**. This is the single biggest threat to
the demo and must be handled honestly:

- **Do not** claim to have detected "the AMO cycle." We have <3 cycles of it.
- **Do** claim modulation in the resolvable band `Ω ∈ [1/48, 1/15] yr⁻¹`
  (15–48 yr), which is the low-frequency-modulation regime that *includes*
  the rising/falling limbs of AMO-like variability.
- Report the floor explicitly on the figure as a shaded "not resolvable" zone.

Everything below `3/T` gets masked out of the plot, not clamped into it.

---

## 3. Pipeline

```
HURDAT2 → parse → seasonal ACE (1878–2023)
        → detrend + standardize
        → hhsa(x, 1.0; mask = :auto)
        → holo_spectrum(..., spacing = :linear, density = true)
        → marginal over ω  →  E(Ω)
```

Two knobs to sweep (small grid, report what was used):
- `mask_ratio ∈ {2, 3, 4}` — 146 points is short, mode mixing is likely
- `max_imfs` — cap at 5; `log2(146) ≈ 7` is the theoretical max and the last
  two are pure edge artifact

Edge handling: mirror-extend, discard the outer 5% of the time axis before
accumulating the spectrum. At `N = 146` this matters a lot.

---

## 4. The undercount problem (pre-empt it or get destroyed in comments)

Before aircraft reconnaissance (1944) and satellites (1966), storms that never
approached land were simply missed. Raw HURDAT2 counts have a **spurious
upward ramp** that is an observing-system artifact, not climate.

Decisions:
1. Start at **1878** (start of the reasonably-sampled ship-track era; this is
   the Vecchi–Knutson convention), not 1851.
2. Detrend linearly — removes the bulk of the ramp *and* the warming trend.
   State that this is deliberate and that we are analysing **modulation, not
   trend**.
3. Cross-check with **US landfall counts**, which have no undercount bias. If
   the modulation band survives there too, the result is real. If it only
   appears in ACE, it is probably the observing system.

This cross-check is the cheapest credibility we can buy. Do not skip it.

---

## 5. Validation (light — this is a post, not a paper)

One null, not two hundred:

- **20 phase-randomized surrogates** of the ACE series. These preserve the
  Fourier spectrum exactly and destroy amplitude modulation.
- Metric: `Φ` = fraction of holo-spectrum energy in the box
  `ω ∈ [1/7, 1/3] yr⁻¹` × `Ω ∈ [1/48, 1/15] yr⁻¹`.
- Report `Φ_real` against the surrogate spread. With 20 surrogates we can
  honestly say "outside the range of 20 surrogates," nothing stronger.

**Go / no-go:** if `Φ_real` sits inside the surrogate spread, the demo does not
exist. Stop and say so rather than dressing it up.

---

## 6. Figure (10-second test)

```
┌───────────────────────────────┬───────────────────────────────┐
│ A  Seasonal ACE 1878–2023     │ B  Fourier PSD                │
│    + envelope overlay         │    two peaks — but additive   │
│    (the "volume dial" visual) │    or multiplicative? mute.   │
├───────────────────────────────┼───────────────────────────────┤
│ C  Holo-spectrum H(ω,Ω)       │ D  Φ: real vs 20 surrogates   │
│    blob at interannual ω,     │    strip plot, one line       │
│    multidecadal Ω             │                               │
│    + shaded unresolvable zone │                               │
└───────────────────────────────┴───────────────────────────────┘
```

Panel A carries the post on its own: the raw series with its HHSA-extracted
amplitude envelope drawn over it. If the envelope visibly breathes on a
multidecadal timescale, the argument is made before anyone reads panel C.

Caption angle: not "Fourier is blind" (false here) but "Fourier can't tell
*added* from *multiplied* — and that difference is the whole physics."

---

## 7. Steps

1. `examples/hurricanes_ace.jl` — download + parse HURDAT2, cache to
   `examples/data/hurdat2.txt`, write `ace_seasonal.csv`. **Checkpoint:** plot
   the raw series, sanity-check 2005 and 2020 as record years.
2. Run HHSA, inspect IMFs. **Checkpoint:** are IMFs 1–3 physically sensible
   (interannual), or is it all edge artifact?
3. Surrogates + `Φ`. **Go / no-go gate.**
4. Landfall cross-check.
5. Figure + caption.

Adds `Downloads` (stdlib) to `Project.toml`. Nothing else new.

---

## 8. Caveats to state in the post itself

- 146 years is ~2 AMO cycles. This is suggestive, not conclusive.
- Pre-1944 storms at sea were undercounted; series is detrended for this.
- Modulation timescale is reported as a *characteristic scale*, not a
  predictable periodic cycle. Nothing here forecasts next season.

Saying these out loud is what turns "that's wrong" into "cool, and here's
what else you could try."
