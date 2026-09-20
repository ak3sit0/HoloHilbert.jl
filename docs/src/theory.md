# Theory

## What is HHSA?

Holo-Hilbert Spectral Analysis extends the classical Hilbert-Huang Transform with a
second decomposition layer:

1. **Stage 1 (standard HHT).** Decompose the signal into Intrinsic Mode Functions
   (IMFs) via Empirical Mode Decomposition, then extract the instantaneous amplitude
   $A_j(t)$ and carrier frequency $\omega_j(t)$ of each IMF via the Hilbert transform.

2. **Stage 2 (the "holo" step).** Decompose each amplitude envelope $A_j(t)$ again
   via EMD, and extract the modulation frequency $\Omega_{j,k}(t)$ from the
   second-layer IMFs.

3. **Result.** A 2-D holo-spectrum giving energy density in
   (carrier frequency $\omega$ × modulation frequency $\Omega$) space, rather than in
   (time × frequency) space.

## Why Fourier fails on multiplicative signals

Consider a hybrid signal combining a multiplicative component (noise whose amplitude
is modulated) with an additive one (a carrier with AM), both driven by the same
modulation frequency $\Omega$:

$$x(t) = \underbrace{[1 + \sin(2\pi\Omega t)]\,\varepsilon(t)}_{\text{multiplicative}}
       + \underbrace{[1 + m\sin(2\pi\Omega t)]\sin(2\pi\omega_c t)}_{\text{additive}}$$

Fourier cannot report $\Omega$ as a spectral line. For the additive part, the identity

$$[1 + m\sin\Omega t]\sin\omega t = \sin\omega t
  + \tfrac{m}{2}\left[\cos(\omega-\Omega)t - \cos(\omega+\Omega)t\right]$$

puts the modulation into sidebands at $\omega \pm \Omega$, never at $\Omega$ itself.
For the multiplicative part, the product $\cos A\cos B = \tfrac12[\cos(A+B) + \cos(A-B)]$
smears the modulation across the whole noise floor.

HHSA instead applies a second Hilbert transform to the EMD amplitude envelope, which
measures $\Omega$ directly.

## Mathematical summary

Each Stage-1 IMF $c_j(t)$ is converted to an analytic signal via the Hilbert transform:

$$z_j(t) = c_j(t) + i\,\mathcal{H}[c_j(t)] = A_j(t)\,e^{i\phi_j(t)}$$

The amplitude envelope $A_j(t)$ then undergoes EMD to reveal the modulation:

$$A_j(t) = \sum_k IA_{j,k}(t) + r_j(t)$$

where $IA_{j,k}$ are modulation IMFs. Applying the Hilbert transform again yields
$\Omega_{j,k}(t)$. The holo-spectrum is the 2-D energy map

$$H(\omega, \Omega) = \sum_{j,k} \int A_{j,k}^2(t)\,
  \delta(\omega - \omega_j(t))\,\delta(\Omega - \Omega_{j,k}(t))\,dt$$

## The $\omega > \Omega$ constraint

Huang et al. (2016), Section 3: *"The high-dimensional spectral representation would
only fill half of the $\omega$–$\Omega$ space, for $\Omega$ is derived from the slowly
varying amplitude; therefore, the condition $\omega > \Omega$ is always valid."*

This package enforces the constraint by default. It is the origin of the triangular
support visible in every holo-spectrum figure: the upper-left half-plane is empty.

## References

- Huang, N. E., Shen, Z., Long, S. R., Wu, M. C., Shih, H. H., Zheng, Q., Yen, N.-C.,
  Tung, C. C., & Liu, H. H. (1998). *The empirical mode decomposition and the Hilbert
  spectrum for nonlinear and non-stationary time series analysis.*
  Proc. R. Soc. Lond. A **454**(1971), 903–935.

- Rilling, G., Flandrin, P., & Gonçalves, P. (2003). *On empirical mode decomposition
  and its algorithms.* IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing
  (NSIP-03).

- Deering, R., & Kaiser, J. F. (2005). *The use of a masking signal to improve
  empirical mode decomposition.* ICASSP 2005.

- Huang, N. E., Hu, K., Yang, A. C. C., Chang, H.-C., Jia, D., Liang, W.-K., Yeh,
  J.-R., Kao, C.-L., & Liu, C. (2016). *On Holo-Hilbert spectral analysis: a full
  informational spectral representation for nonlinear and non-stationary data.*
  Phil. Trans. R. Soc. A **374**, 20150196.
  [doi:10.1098/rsta.2015.0196](https://doi.org/10.1098/rsta.2015.0196)
