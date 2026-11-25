# ─────────────────────────────────────────────────────────────────────────────
# test/runtests.jl  –  HoloHilbert.jl test suite
#
# Every @testset is annotated with the paper section / equation / figure
# that motivates it, so failures point directly to a theoretical claim.
#
# Reference: Huang et al. (2016) Phil. Trans. R. Soc. A 374, 20150206
# ─────────────────────────────────────────────────────────────────────────────

using Test
using Statistics
using Random
using DSP
using FFTW
using HoloHilbert
using Plots

# ── Test utilities ─────────────────────────────────────────────────────────────

"""
    peak_coords(H, ω_ax, Ω_ax) → (peak_ω, peak_Ω)

Return the (carrier, modulation) frequency pair at the global energy maximum
of the Holo-Hilbert spectrum H.
"""
function peak_coords(H::Matrix, ω_ax::Vector, Ω_ax::Vector)
    idx = argmax(H)
    return ω_ax[idx[2]], Ω_ax[idx[1]]
end

"""
    forbidden_fraction(H, ω_ax, Ω_ax) → Float64

Fraction of total HHS energy in the physically forbidden half-plane Ω ≥ ω.
Should be ≈ 0 after the constraint fix.  Paper Section 3: 'ω > Ω always valid'.
"""
function forbidden_fraction(H::Matrix, ω_ax::Vector, Ω_ax::Vector)
    total = sum(H)
    iszero(total) && return 0.0
    bad = 0.0
    for (mi, Ω) in enumerate(Ω_ax), (ci, ω) in enumerate(ω_ax)
        Ω >= ω && (bad += H[mi, ci])
    end
    return bad / total
end

"""
    window_energy(H, ω_ax, Ω_ax, ω_lo, ω_hi, Ω_lo, Ω_hi) → Float64

Sum of HHS energy inside a rectangular frequency window.
Used to verify that a known AM component deposits energy in the right region.
"""
function window_energy(H, ω_ax, Ω_ax, ω_lo, ω_hi, Ω_lo, Ω_hi)
    ω_mask = (ω_ax .>= ω_lo) .& (ω_ax .<= ω_hi)
    Ω_mask = (Ω_ax .>= Ω_lo) .& (Ω_ax .<= Ω_hi)
    return sum(H[Ω_mask, ω_mask])
end

# ══════════════════════════════════════════════════════════════════════════════
@testset "HoloHilbert.jl" begin
# ══════════════════════════════════════════════════════════════════════════════

# ── Group 1: EMD correctness ──────────────────────────────────────────────────
@testset "EMD" begin

    @testset "perfect reconstruction  [paper eq. 1.3: x(t) = Σcⱼ(t) + residue]" begin
        # The defining property of EMD: the sum of all returned vectors
        # (IMFs + residue) must equal the original signal to machine precision.
        # This is not approximate — it must be exact.
        rng = MersenneTwister(42)
        fs  = 512.0
        N   = round(Int, 2 * fs)
        t   = (0:N-1) ./ fs
        x   = sin.(2π * 30 .* t) .+ 0.5 .* sin.(2π * 8 .* t) .+
              0.1 .* randn(rng, N)

        imfs = emd(Float64.(x))
        reconstructed = sum(imfs)          # Vector + Vector = element-wise sum

        @test maximum(abs.(reconstructed .- x)) < 1e-10   # machine precision
    end

    @testset "monotonic residue  [stopping rule: < 3 total extrema in residue]" begin
        # EMD stops extracting IMFs when the residue has fewer than 3 extrema,
        # meaning it is monotonic (a trend with no oscillation to extract).
        rng  = MersenneTwister(17)
        x    = randn(rng, 600)
        imfs = emd(x)
        res  = imfs[end]
        # Count extrema manually (avoid calling private _find_extrema)
        n_ext = count(i -> (res[i] > res[i-1] && res[i] > res[i+1]) ||
                           (res[i] < res[i-1] && res[i] < res[i+1]),
                      2:length(res)-1)
        @test n_ext < 3
    end

    @testset "constant signal  [degenerate: no oscillation, returns as residue]" begin
        x    = fill(3.14, 200)
        imfs = emd(x)
        @test sum(imfs) ≈ x  atol=1e-10
    end

    @testset "monotonic signal  [degenerate: EMD returns immediately]" begin
        x    = Float64.(1:150)          # linearly increasing — nothing to sift
        imfs = emd(x)
        @test sum(imfs) ≈ x  atol=1e-10
    end

    @testset "single sinusoid yields ≥ 2 vectors (1 IMF + residue)" begin
        t    = (0:511) ./ 512.0
        x    = sin.(2π * 40.0 .* t)
        imfs = emd(Float64.(x))
        @test length(imfs) >= 2
    end

    @testset "multi-component: EMD separates two well-separated tones" begin
        # Counting returned vectors is NOT a measure of separation: EMD keeps
        # emitting negligible boundary-artefact modes (E ~ 1e-3) in both the
        # one-tone and two-tone cases, so the counts do not order as expected.
        # The meaningful claim is that the *energetic* modes match the inputs.
        fs   = 512.0
        t    = (0:1023) ./ fs
        x    = sin.(2π * 60.0 .* t) .+ sin.(2π * 10.0 .* t)
        imfs = emd(Float64.(x))

        total  = sum(sum(abs2, c) for c in imfs)
        strong = [c for c in imfs if sum(abs2, c) > 0.01 * total]
        @test length(strong) == 2

        # Trim the edges: the FFT-based Hilbert transform is unreliable there.
        trim = 100:length(t)-100
        f_dom = sort([median(instantaneous_params(c, fs)[2][trim]) for c in strong])
        @test f_dom[1] ≈ 10.0  rtol=0.05
        @test f_dom[2] ≈ 60.0  rtol=0.05
    end

    @testset "plateaus count as extrema  [quantised / clipped data]" begin
        # A strict signal[i] > signal[i±1] test drops flat-topped extrema.
        # That is catastrophic for real data: clipping halves the extrema count
        # and wrecks the spline envelopes.  Plateaus must register once, at
        # their midpoint.
        fs = 512.0
        t  = (0:1023) ./ fs
        x  = Float64.(@. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t))

        # emd must reconstruct exactly for all three, and produce a comparable
        # decomposition rather than collapsing on the degenerate ones.
        for y in (x, round.(x .* 127) ./ 127, clamp.(x, -0.7, 0.7))
            imfs = emd(y)
            @test maximum(abs.(sum(imfs) .- y)) < 1e-10
            @test length(imfs) >= 2
        end
    end

    @testset "accepts any real vector  [ranges, views, Float32, Int]" begin
        t = (0:1023) ./ 512.0
        x = @. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t)
        @test length(emd(Float32.(x)))            >= 2
        @test length(emd(0.0:0.01:5.0))           >= 2
        @test length(emd(collect(1:100)))         >= 1
        @test length(emd(@view collect(x)[1:512])) >= 2
        @test hhsa(x, 512) isa HoloResult          # integer fs
    end

end  # EMD

# ── Group 2: Hilbert transform / instantaneous parameters ─────────────────────
@testset "Instantaneous parameters" begin

    @testset "amplitude of pure sinusoid  [analytic signal: |z(t)| = A]" begin
        # For x(t) = A·sin(2πft), the analytic signal is z(t) = A·e^{iωt}.
        # Therefore |z(t)| = A at every point (Bedrosian, 1963; paper Section 5).
        # We exclude 5% at each edge because the FFT-based Hilbert transform
        # has boundary artefacts for non-periodic signals.
        fs   = 1024.0
        f    = 50.0
        A    = 2.5
        t    = (0:round(Int, 2fs)-1) ./ fs
        x    = A .* sin.(2π * f .* t)
        amp, _ = instantaneous_params(Float64.(x), fs)

        trim = round(Int, 0.05 * length(x))
        @test mean(amp[trim:end-trim]) ≈ A  rtol=0.02    # within 2%
        @test  std(amp[trim:end-trim])     < 0.05 * A    # low variance too
    end

    @testset "frequency of pure sinusoid  [ω(t) = dθ/dt = 2πf]" begin
        # For x(t) = sin(2πft), the unwrapped phase grows linearly,
        # so its derivative is constant: ω(t) = f (Hz) everywhere.
        fs = 1024.0
        f  = 30.0
        t  = (0:round(Int, 2fs)-1) ./ fs
        x  = sin.(2π * f .* t)
        _, freq = instantaneous_params(Float64.(x), fs)

        trim = round(Int, 0.05 * length(x))
        @test mean(freq[trim:end-trim]) ≈ f  rtol=0.02   # within 2%
    end

    @testset "frequency is signed, not folded  [ω < 0 flags a non-IMF]" begin
        # A negative instantaneous frequency means the input is not a valid IMF
        # at that instant.  Taking |ω| would fold it onto a high positive
        # frequency and fabricate energy that is not in the signal, so
        # instantaneous_params returns the SIGNED derivative.

        # A clean tonal IMF must never go negative...
        fs = 512.0
        t  = (0:round(Int, 4fs)-1) ./ fs
        x  = @. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t)
        _, f_am = instantaneous_params(emd(Float64.(x))[1], fs)
        @test all(f_am .> 0.0)

        # ...whereas an IMF of broadband noise does, and the sign is preserved.
        rng = MersenneTwister(99)
        _, f_noise = instantaneous_params(emd(randn(rng, 2048))[1], 512.0)
        @test any(f_noise .< 0.0)
        @test minimum(f_noise) < -1.0          # not silently clamped to zero
    end

end  # Instantaneous parameters

# ── Group 3: Physical constraint ω > Ω ───────────────────────────────────────
@testset "Physical constraint: ω > Ω in HHS" begin

    @testset "no energy in forbidden half-plane  [paper Section 3]" begin
        # Paper Section 3: 'The high-dimensional spectral representation would
        # only fill half of the ω–Ω space, for Ω is derived from the slowly
        # varying amplitude; therefore, the condition ω > Ω is always valid.'
        #
        # Before the fix, numerical noise from EMD boundary effects deposited
        # spurious energy at Ω ≥ ω.  After the fix, this region must be empty.
        t = (0:2047) ./ 512.0
        x = @. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t)

        result        = hhsa(Float64.(x), 512.0; max_imfs=6)
        ω_ax, Ω_ax, H = holo_spectrum(result;
                                       n_carrier     = 128,
                                       n_mod         = 64,
                                       f_carrier_max = 200.0,
                                       f_mod_max     = 60.0)

        @test forbidden_fraction(H, ω_ax, Ω_ax) < 0.01   # < 1% in forbidden zone
    end

    @testset "diagonal boundary in HHS is respected for noisy signal" begin
        rng = MersenneTwister(11)
        t   = (0:2047) ./ 512.0
        x   = @. sin(2π * 40t) + 0.3randn()
        x   = Float64.(x) .+ 0.3 .* randn(rng, length(t))

        result        = hhsa(x, 512.0; max_imfs=6)
        ω_ax, Ω_ax, H = holo_spectrum(result; n_carrier=128, n_mod=64,
                                               f_carrier_max=150.0, f_mod_max=50.0)
        @test forbidden_fraction(H, ω_ax, Ω_ax) < 0.01
    end

end  # Physical constraint

# ── Group 4: HHS peak localization ───────────────────────────────────────────
@testset "HHS peak localization" begin

    @testset "single pure AM — peak at (f_c, f_m)  [paper Fig. 6c concept]" begin
        # x(t) = (1 + 0.8·sin(2π·f_m·t))·sin(2π·f_c·t)
        #
        # This is the cleanest possible test: no noise, known ground truth,
        # modulation index < 1 so the envelope is always positive (no rectification).
        # The HHS global peak must fall near the input frequencies.
        fs  = 512.0
        f_c = 60.0
        f_m = 6.0
        t   = (0:round(Int, 4fs)-1) ./ fs
        x   = @. (1 + 0.8sin(2π * f_m * t)) * sin(2π * f_c * t)

        result        = hhsa(Float64.(x), fs; max_imfs=6, sd_threshold=0.05)
        ω_ax, Ω_ax, H = holo_spectrum(result;
                                       n_carrier     = 256,
                                       n_mod         = 128,
                                       f_carrier_max = 150.0,
                                       f_mod_max     = 30.0)
        peak_ω, peak_Ω = peak_coords(H, ω_ax, Ω_ax)

        @test abs(peak_ω - f_c) < 10.0   # carrier within 10 Hz of f_c = 60 Hz
        @test abs(peak_Ω - f_m) <  1.0   # modulation within 1 Hz of f_m = 6 Hz
    end

    @testset "Rilling stopping criterion removes the Ω bias" begin
        # Regression guard.  The Huang SD criterion always sifts at least once;
        # on a mono-component AM signal (which already IS an IMF) that single
        # superfluous sift injects 16 spurious extrema into the Hilbert
        # envelope, and the second-layer EMD then splits the 6 Hz modulation
        # across three modes.  Rilling tests the IMF condition BEFORE
        # subtracting the mean envelope, so the modulation survives intact.
        fs  = 512.0
        f_c, f_m = 60.0, 6.0
        t   = (0:round(Int, 4fs)-1) ./ fs
        x   = Float64.(@. (1 + 0.8sin(2π * f_m * t)) * sin(2π * f_c * t))

        peak(cr) = begin
            r = hhsa(x, fs; max_imfs = 6, stop_criterion = cr)
            ω_ax, Ω_ax, H = holo_spectrum(r; n_carrier = 256, n_mod = 128,
                                          f_carrier_max = 150.0, f_mod_max = 30.0)
            peak_coords(H, ω_ax, Ω_ax)[2]
        end

        @test abs(peak(:rilling) - f_m) < 0.5      # ≈ 5.9 Hz, within 2%
        @test abs(peak(:sd)      - f_m) > 1.0      # ≈ 4.7 Hz, the legacy bias
    end

    @testset "two AM components — energy in both expected windows" begin
        # x = AM(60 Hz, 6 Hz) + AM(20 Hz, 2 Hz)  (the demo signal, no noise)
        #
        # We don't require exact peak coordinates (two components interact in EMD),
        # but a meaningful fraction of the total energy must appear in windows
        # surrounding each expected (ω, Ω) coordinate.
        rng = MersenneTwister(42)
        fs  = 512.0
        t   = (0:round(Int, 4fs)-1) ./ fs
        N   = length(t)
        x   = @. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t) +
                 (1 + 0.5sin(2π * 2t)) * sin(2π * 20t)
        x   = Float64.(x) .+ 0.05 .* randn(rng, N)

        result        = hhsa(x, fs; max_imfs=8, sd_threshold=0.05)
        ω_ax, Ω_ax, H = holo_spectrum(result;
                                       n_carrier     = 256,
                                       n_mod         = 128,
                                       f_carrier_max = 150.0,
                                       f_mod_max     = 20.0)
        total = sum(H)

        # Window centred on (ω=60, Ω=6) — ±20 Hz carrier, ±4 Hz modulation
        e1 = window_energy(H, ω_ax, Ω_ax, 40.0, 80.0, 2.0, 10.0)
        # Window centred on (ω=20, Ω=2) — ±10 Hz carrier, ±2 Hz modulation
        e2 = window_energy(H, ω_ax, Ω_ax, 10.0, 30.0, 0.5,  4.0)

        @test e1 / total > 0.10   # ≥10% of energy near the 60 Hz component
        @test e2 / total > 0.05   # ≥5%  of energy near the 20 Hz component
    end

    @testset "density normalisation is grid-invariant  [∫∫H dω dΩ = total energy]" begin
        # Raw bin sums are not comparable across grid resolutions; the density
        # form is, in the integral sense.  (The PEAK density is not invariant —
        # it grows as a near-monochromatic feature concentrates into fewer bins,
        # which is the correct behaviour for a density.)
        fs = 512.0
        t  = (0:round(Int, 4fs)-1) ./ fs
        x  = Float64.(@. (1 + 0.8sin(2π * 6t)) * sin(2π * 60t))
        r  = hhsa(x, fs; max_imfs = 6)

        integrals = map((128, 256, 512)) do nc
            ω, Ω, H = holo_spectrum(r; n_carrier = nc, n_mod = nc ÷ 2,
                                    f_carrier_max = 150.0, f_mod_max = 30.0,
                                    density = true)
            sum(H) * (ω[2] - ω[1]) * (Ω[2] - Ω[1])
        end
        @test all(≈(integrals[1], rtol = 1e-9), integrals)

        # Raw sums stay grid-independent too, and relate by the sample interval.
        _, _, H_raw = holo_spectrum(r; n_carrier = 128, n_mod = 64,
                                    f_carrier_max = 150.0, f_mod_max = 30.0)
        @test integrals[1] ≈ sum(H_raw) / fs  rtol=1e-9
    end

    @testset "both envelope methods locate the peak  [:hilbert vs :nht]" begin
        # `:nht` (iterative normalisation, Huang et al. 2009) is offered as an
        # alternative to |hilbert(c)|.  A 12-point sweep showed :hilbert is
        # better on both accuracy and spurious energy, so it stays the default;
        # this test only guards that :nht remains functional and roughly as
        # accurate, so the comparison can be re-run.
        fs  = 512.0
        f_c, f_m = 60.0, 6.0
        t   = (0:round(Int, 4fs)-1) ./ fs
        x   = Float64.(@. (1 + 0.8sin(2π * f_m * t)) * sin(2π * f_c * t))

        for env in (:hilbert, :nht)
            r = hhsa(x, fs; max_imfs = 6, envelope = env)
            ω_ax, Ω_ax, H = holo_spectrum(r; n_carrier = 256, n_mod = 128,
                                          f_carrier_max = 150.0, f_mod_max = 30.0)
            pω, pΩ = peak_coords(H, ω_ax, Ω_ax)
            @test abs(pω - f_c) < 10.0
            @test abs(pΩ - f_m) <  1.0
        end

        @test_throws ArgumentError hhsa(x, fs; envelope = :nonsense)
    end

end  # HHS peak localization

# ── Group 5: Paper Figures 2, 3, 6c core demonstration ───────────────────────
@testset "Paper core demonstration  [Figs 2, 3, 6c]" begin

    # Shared signal construction — matches the paper's Section 2 setup.
    # fs = 1 Hz, N = 1000 samples (= 1000 seconds), f_sine ≈ 0.01 Hz.
    rng    = MersenneTwister(314)
    fs     = 1.0
    N      = 1000
    t      = (0:N-1) ./ fs
    f_sine = 0.01     # period = 100 s, ~10 cycles visible in Fig. 1a

    noise  = randn(rng, N)
    s_wave = sin.(2π * f_sine .* t)

    x_add  = s_wave .+ noise     # paper eq. 2.6, upper:  x₁(t) = cos A + Σ cos θⱼ
    x_mult = s_wave .* noise     # paper eq. 2.6, lower:  x₂(t) = cos A · Σ cos θⱼ

    @testset "Fig 3a: Fourier DOES detect sine in additive signal" begin
        # The Fourier spectrum of the additive signal (x_add) must show a clear
        # peak at f_sine, because the sine wave simply adds to the noise floor.
        # This is the 'control' case — if this fails, something is wrong with
        # the signal construction, not with HHSA.
        P_add  = abs2.(fft(x_add))[1:N÷2+1] ./ N
        freqs  = (0:N÷2) ./ (N * (1/fs))     # Hz

        bin       = argmin(abs.(freqs .- f_sine))
        neighbors = vcat(P_add[max(1, bin-10):bin-1],
                         P_add[bin+1:min(end, bin+10)])

        @test P_add[bin] > 3.0 * mean(neighbors)   # clear peak at f_sine
    end

    @testset "Fig 3b: Fourier CANNOT detect sine in multiplicative signal" begin
        # For x_mult = sin(Ωt)·noise, the trigonometric identity
        # cos(A)·cos(B) = ½[cos(A+B) + cos(A-B)] spreads the sine's energy
        # symmetrically around every noise component.  The original frequency
        # Ω disappears from the spectrum entirely.  Paper eq. 2.3–2.6.
        P_mult = abs2.(fft(x_mult))[1:N÷2+1] ./ N
        freqs  = (0:N÷2) ./ (N * (1/fs))

        bin       = argmin(abs.(freqs .- f_sine))
        neighbors = vcat(P_mult[max(1, bin-10):bin-1],
                         P_mult[bin+1:min(end, bin+10)])

        # The sine peak should NOT stand out — it should be buried in noise.
        # We allow up to 3× the local mean before calling it a visible peak.
        @test P_mult[bin] < 3.0 * mean(neighbors)
    end

    @testset "Fig 6c: HHSA finds modulation frequency in multiplicative signal" begin
        # After Fourier fails (previous test), HHSA recovers the modulation.
        #
        # Mechanism (paper Fig. 6c caption):
        # For full modulation x = cos(Ωt)·noise, the amplitude envelope of each
        # noise IMF oscillates as |cos(Ωt)|, which has frequency 2Ω (rectified
        # cosine).  'Because of the full modulation, this frequency is twice the
        # value of the sine wave.'
        #
        # Target band: Ω_target = 2·f_sine, tolerance ±factor of 2.
        result = hhsa(x_mult, fs;
                      max_imfs     = 8,
                      max_sift     = 80,      # faster for CI
                      sd_threshold = 0.15)

        ω_ax, Ω_ax, H = holo_spectrum(result;
                                       n_carrier     = 128,
                                       n_mod         = 64,
                                       f_carrier_max = 0.5,
                                       f_mod_max     = 0.08)

        Ω_target = 2 * f_sine              # = 0.02 Hz
        Ω_lo     = Ω_target * 0.5          # 0.01 Hz
        Ω_hi     = Ω_target * 3.0          # 0.06 Hz  (generous: EMD is adaptive)
        Ω_mask   = (Ω_ax .>= Ω_lo) .& (Ω_ax .<= Ω_hi)

        frac = sum(H[Ω_mask, :]) / sum(H)
        @test frac > 0.20   # ≥20% of energy in the 2·f_sine band
    end

end  # Paper core demonstration


    # ─────────────────────────────────────────────────────────────────────────────
    # Masked sifting (Deering & Kaiser 2005) — the mode-mixing cure used by the
    # reference HHSA toolbox in both layers.
    # ─────────────────────────────────────────────────────────────────────────────
    @testset "masked sifting" begin
        # _zc_rate must measure crossings about the mean.  A Stage-1 amplitude
        # envelope is strictly positive; without demeaning the rate is 0 and the
        # auto mask frequency collapses, taking the whole second layer with it.
        n = 2000
        env = 2.0 .+ sin.(2π .* 0.05 .* (0:n-1))
        @test all(env .> 0)
        @test HoloHilbert._zc_rate(env) ≈ 0.05 atol = 0.005

    # The claim masking actually has to earn: on a nested cross-scale signal
    # (a 37 Hz carrier amplitude-modulated at 5 Hz, itself riding a 5 Hz carrier
    # modulated at 0.5 Hz), plain sifting lets the 37 Hz carrier share an IMF
    # with the noise.  Its instantaneous frequency then wanders, and the
    # modulation energy smears along the ω axis instead of forming a peak.
    fs = 200.0
    N  = 4000
    tt = (0:N-1) ./ fs
    slow = @. sin(2π * 5 * tt) * (0.5 + cos(2π * 0.5 * tt) / 2)
    fast = @. 0.5 * sin(2π * 37 * tt) * (slow + (0.5 + cos(2π * 0.5 * tt) / 2))
    x    = collect(Float64, slow .+ fast .+ 0.1 .* randn(MersenneTwister(7), N))

    # Fraction of holo-spectrum energy inside a (ω, Ω) band.
    function band(r, ωlo, ωhi, Ωlo, Ωhi)
        ω, Ω, H = holo_spectrum(r; n_carrier = 128, n_mod = 64,
                                f_carrier_max = 100.0, f_mod_max = 32.0)
        sum(H[findall(v -> Ωlo <= v <= Ωhi, Ω),
              findall(v -> ωlo <= v <= ωhi, ω)]) / sum(H) * 100
    end

    plain  = hhsa(x, fs; max_imfs = 7)
    masked = hhsa(x, fs; max_imfs = 7, mask = :auto)

    # Both ground-truth blobs must be better resolved with the mask.
    @test band(masked, 30, 45, 4, 6)      > 2 * band(plain, 30, 45, 4, 6)
    @test band(masked,  3,  7, 0.25, 0.75) > band(plain, 3, 7, 0.25, 0.75)

    # The default path must stay exactly as it was.
    y = sin.(2π .* 5 .* tt) .+ 0.2 .* sin.(2π .* 37 .* tt)
    @test emd(y; max_imfs = 5, mask_freq = nothing) == emd(y; max_imfs = 5)
    end

    @testset "Plots extension" begin
        @test Base.get_extension(HoloHilbert, :HoloHilbertPlotsExt) !== nothing
        t = (0:1023) ./ 512.0
        r = hhsa(@.((1 + 0.8sin(2π * 6t)) * sin(2π * 60t)), 512.0; max_imfs = 4)
        @test plot_imfs(r) isa Plots.Plot
        @test plot_holo_spectrum(r) isa Plots.Plot
        @test plot_hilbert_spectrum(r) isa Plots.Plot
    end

# ══════════════════════════════════════════════════════════════════════════════
end  # @testset "HoloHilbert.jl"
# ══════════════════════════════════════════════════════════════════════════════
