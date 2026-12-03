# Sharp disorder-ensemble bounds for an overlapping resonance comb

The structure factor, when the scatterer form and slab modes are fixed and a first-order coupling approximation is justified, gives *mean squared coupling amplitudes*. Replacing a random linewidth by its mean inside a resonant response generally changes the broadband absorptance. Here this issue can be solved exactly, without requiring the resonances to be isolated. The geometry is represented by external flux-normalized ports, bulk mode count, and measured cone rates. The physical slab-to-rate map is a further input. [Born angular rates](structure.md)

## Response over an entire band

Take a regular set of resonances with angular-frequency spacing Δ, common intrinsic amplitude decay γ and one shared bright external port direction v, a real unit vector in the space of all escaping channels. The orthogonal channel combinations reflect without absorption. In each sample put t=x+z, where x is the total coupling rate into the incidence cone and z into the rest of the escape cone. The squared projection of v on the incidence cone is x/t. These rates are constant across the band for this model. Write κ=4π/Δ, a=exp(−κγ/2), b=exp(−κt/2). The scalar reflection amplitude in the bright direction is

    r(φ) = (b − a exp(iφ))/(1 − ab exp(iφ)),     φ=2πω/Δ.

This reciprocal, passive scattering system is realized as a lossless port coupler to a delay line with round-trip amplitude a. Indeed the full scattering matrix is I+(r−1)vvᵀ. For t>0 the visible poles repeat at spacing Δ with imaginary part −(γ+t). At zero coupling the internal modes are dark and their poles drop out of the measured reflection. At γ=0 scattering is lossless. For equally weighted incident flux over Nᵢ orthogonal cone channels, average over any integer number of spacings. The mean is

    A = (1/Nᵢ)(x/t) h(t),
    h(t) = (1−exp(−κγ))(1−exp(−κt))/(1−exp(−κ(γ+t))).

At t=0 define A=0. The calculation uses the exact period average of |1−ab exp(iφ)|⁻², namely 1/(1−a²b²). It includes interference between the resonances at arbitrary absorption. For a finite band whose endpoints do not share the same phase, the deviation from the period average is bounded by Δ divided by the band width since 0≤A≤1. Independent blocks add under incoherent flux averaging. Both this channel realization and the specified bulk normalization below concern the modal model. Fabrication of a disordered dielectric surface with a given scattering matrix requires additional information.

## Optimizing over all joint width laws at fixed means

Suppose E[x]=u, E[z]=v₀, and every sample obeys x+z≤C. The conditional bounds below hold for any concave increasing h with h(0)=0. The function above has these properties because, with s=exp(−κγ) and y=exp(−κt), its derivative is κ(1−s)² y/(1−s y)², positive and decreasing. For C>0 and u+v₀≤C set p=1−v₀/C. Then the **sharp interval** is

    (u/C) h(C) ≤ Nᵢ E[A] ≤ p h(u/p).

Use zero at u=p=0. Every intermediate value is attained by mixing endpoint laws. For the lower bound h(t)/t decreases, so x h(t)/t≥x h(C)/C. The endpoint law puts probability u/C at (C,0), v₀/C at (0,C), and the rest at (0,0). For the upper bound split each nonzero sample into (t,0) and (0,t) with probabilities x/t and z/t. This preserves both means and the observable. If the total probability assigned to the first group is p′, Jensen's inequality gives p′h(u/p′); the escape mean demands 1−p′≥v₀/C. The function p′h(u/p′) increases with p′ by concavity. Equality holds for bright samples (u/p,0) of probability p and outer-only samples (0,C) of probability 1−p. With no cap the infimum is u times the limiting slope h(t)/t as t tends to infinity, and the supremum is h(u), by letting C grow. The concrete bounded comb response has limiting slope zero. Limiting values need not be attained.

Full directional second moments can agree even for the extremizers. Choose bright directions uniformly at random in the illuminated subspace or in its complement as appropriate. For the real coupling vector w=√t v, each extremizer then has E[wwᵀ]=(u/Nᵢ)Pᵢ+(v₀/Nₒ)Pₒ, with Nₒ the complementary channel count. These are linewidth-amplitude moments. The delay coupler’s single-pass measured amplitude is proportional to √(1−exp(−κt)) v, which generally has a different second moment. The slab amplitudes' covariance may carry still more restrictions than this modal second moment. In particular these extremizers are not asserted to realize arbitrary prescribed point processes.

The same sharp theorem can instead be applied to the **true single-pass coupling amplitude**. Write y=1−exp(−κt), yᵢ=(x/t)y, yₒ=(z/t)y and s=exp(−κγ). With Cᵧ=1−exp(−κC) and k(y)=(1−s)y/(1−s+sy) the response is (yᵢ/y)k(y)/Nᵢ. Here k is increasing and concave on [0,1]. Consequently the identical interval proof with variables yᵢ,yₒ gives the sharp result for *measured coupler moments*. Even with no linewidth cap the single-pass budget is one. For the mode and cone inventory below, choose E[yᵢ]=0.24, E[yₒ]=0.09 and the same cap C=4. The resulting exact lower and upper absorptances straddle both reference values. The equations for the two different moment conventions need no weak-coupler approximation.

At fixed t, κ→0 gives h(t)=κγt/(γ+t)+O(κ²). The sharp interval for the isolated-line response E[x/(γ+t)] is therefore [u/(γ+C), u/(γ+u/p)]. For a non-infinitesimal κ the exact h above avoids using the isolated-line approximation in the strong-absorption regime.

## Strict comparisons at equal bulk mode count

For any benchmark A₀ the upper endpoint below A₀ excludes an advantage for this class. A lower endpoint above A₀ guarantees one for every allowed rate law. If A₀ is strictly between the endpoints, some laws perform better and some worse with the identical covariance. Convert either absorptance endpoint into the effective exponent F=−ln(1−A)/(αd) for constant αd>0. This exponent may depend on αd. When parameters vary across a solar band use the actual weighted average of A(ω).

For a numerical example take one illuminated and three outer channels in each four-channel group. The projected angular-area ratio is 1/4 at θᵢ=30°, θₑ=90°. Equal bulk mode density and intrinsic loss give the group the log-absorptance budget κγ=4(4n²)αd, the four-channel form of the full-hemisphere sum rule. Equivalently, if ρ and Nₑ are bulk mode density per angular frequency and escape channel count, 4πγρ/Nₑ=4n²αd with a back mirror and both polarizations counted consistently, and ρ=1/Δ per group. Take n=2, αd=0.00625, γ=1 in units of rate, u=v₀=1, C=4 and κγ=0.4. The exact absorptances are

| Ensemble or reference | Broadband absorptance |
|---|---:|
| Lower extremizer | 0.07607536 |
| Isotropic reference bound | 0.09516258 |
| Deterministic equal widths x=z=1 | 0.12989675 |
| Single-channel hexagonal reference bound at the specified cones | 0.14890082 |
| Upper extremizer | 0.16844545 |

The comparison uses identical αd, n and angle cones and uses the distinct hypotheses of each published benchmark. It demonstrates strict crossings in the larger reciprocal modal class. It does not imply a particular fabricated statistically disordered slab outperforms an optimized hexagonal grating. The two extremizers are invariant in distribution under orthogonal basis changes separately within the two angle sectors. Statistical isotropy about the surface normal allows a dependence on polar angle and is weaker than a flat angular response. A repeated direct sum of groups with randomized bases within each cone gives the same per-incident-channel absorption and bulk normalization with arbitrary integer multiples of the channel counts. For θᵢ=0 the projected angular-area continuum normalization is singular; a specified incident plane-wave port or finite angular aperture is needed.

[Published benchmarks, Collin and Giteau](https://doi.org/10.1103/1tzg-hgqx) · [Verification](verify_moments.py) · [Recorded output](moments_output.txt)
