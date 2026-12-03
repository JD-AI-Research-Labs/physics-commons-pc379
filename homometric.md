# Two isotropic surface ensembles with equal diffraction and unequal Maxwell absorption

The example uses a finite planar absorbing film with a patterned surface in vacuum. All protrusions are identical hemispheres of the film material. The ensemble-mean absorbed power differs on a frequency interval and for a cone of incident directions, even when the two surface point processes have the same areal density and **exactly the same complete in-plane structure factor**, with the same height power spectrum. A variant has hyperuniform point patterns and exactly three protrusions per cell. The calculation measures total dissipation in the film material, including its surface protrusions. It gives an obstruction to predicting absorptance from pair data. A common upper bound on the two behaviors, or a conditional supremum over all media with those pair data, remains possible. Homometry as nonuniqueness of autocorrelation is classical. [Grimm & Baake](https://arxiv.org/abs/0808.0094) · [Collin & Giteau](https://arxiv.org/abs/2407.19559)

## The random surfaces

Place independent uniformly oriented linear motifs at stationary isotropic centers in the plane. For example, independently generate a homogeneous Poisson process and retain exactly the points having no other point within \(6\ell\). This gives a stationary, finite-range dependent process of positive intensity with center separation at least \(6\ell\). A motif has three possible sites at \(-\ell,0,+\ell\) on its randomly oriented axis. Use independent motifs under both laws:

* In law A the three occupation bits are independent and fair.
* In law B draw uniformly from \(000,011,101,110\).

Each bit has mean \(1/2\), and every distinct pair has the independent fair joint law, also across motifs. These statements hold conditional on **all** center positions and motif axes. Consequently for every finite window the unnormalized ensemble mean of \(|\sum_j n_j e^{i\mathbf q\cdot x_j}|^2\) agrees for all \(\mathbf q\), as do its mean-count normalization and the thermodynamic autocorrelation/diffraction measures. The height is a sum of translates of one fixed cap profile with disjoint supports. Its full mean and two-position correlation agree as well. This is homometry of the ensembles; individual random samples need not have identical diffraction speckle. The sole difference among joint moments of up to three occupations is on three distinct sites of one motif, where \(E_A(n_1 n_2 n_3)-E_B(n_1 n_2 n_3)=1/8\).

Take a finite circular slab of fixed base thickness \(d>0\) and radius large enough to have a positive mean number \(\bar N\) of included centers. Use all centers far enough inside the edge to admit their entire motif, with the same trimming rule in both laws. The geometric bounds below hold conditionally on the centers and axes. This also permits fixed-size, whole-cell samples in the hyperuniform variant. The mean amount of material, bottom surface, illumination area, exterior medium, and material dispersion agree. For flat base area \(A_0\) and a normalized plane wave of intensity \(I\) at angle \(\theta<\pi/2\), the measured absorption cross section is \(P_{\rm abs}/I\); division by \(A_0\cos\theta\) compares loads per illuminated projected area. This is finite-specimen normalization with possible edge diffraction.

## Full vector Maxwell coefficient

Use time dependence \(e^{-i\omega t}\), permeability one, \(k=\omega/c_0\), and relative permittivity \(1+t\,c(\omega)m(\mathbf r)\), where \(m\) is the material indicator, \(t>0\) sets contrast, and both ensembles use the same passive Lorentz susceptibility
\[
 c(\omega)=\frac{2}{2-u^2-iu},\qquad u=\omega/\omega_0 .
\]
Thus \(c(\omega_0)=1+i\). The flat slab and its caps have the same \(n(\omega)+i\kappa(\omega)=\sqrt{1+tc(\omega)}\) and bulk absorption coefficient \(2k\kappa\). Let \(E^0=e\exp(i\mathbf k\cdot\mathbf r)\) with arbitrary complex unit transverse polarization. Define \(G_k=(k^2 I+\nabla\nabla)e^{ikr}/(4\pi r)\) by distributional differentiation. For the outgoing volume equation \(E=E^0+tc\,G_k*(mE)\), the absorbed power is
\[
 P_{\rm abs}=\frac{\omega\epsilon_0}{2}\,t\,\Im c\int m|E|^2\,d^3r .
\]
This is a reciprocal local Maxwell material. On a bounded enclosure \(D\) of diameter \(H\), the restricted volume operator has norm at most \(K=1+k^2H^2\) on vector \(L^2\). Indeed the static distribution \(G_0\) has Fourier multiplier \(-\hat p\hat p^T\). Off the diagonal, with \(n=\mathbf r/r,\ D_n=3nn^T-I,\ x=kr\),
\[
 4\pi r^3G_k=e^{ix}\{(1-ix)D_n+x^2(I-nn^T)\}.
\]
The static self term cancels in the difference. Since \(|(1-ix)e^{ix}-1|\le x^2/2\), one has \(\|G_k-G_0\|\le k^2/(2\pi r)\) pointwise off the diagonal. Integration over the radius-\(H\) ball and Schur's test give the claimed bound. Small contrast therefore gives a convergent Born expansion, including self fields, uniformly in the random occupancy.

Suppressing the common factor \(\omega\epsilon_0\Im c/2\), the coefficient at order \(t^3\) of the absorbed power is
\[
 \int m\left\{ |c|^2|G_k*(mE^0)|^2+
       2\Re[c^2 E^{0*}\cdot G_k*(m(G_k*(mE^0)))]\right\}.       \tag{1}
\]
Lower coefficients match by homometry. Expanding (1) into the deterministic base and occupied caps gives a polynomial of degree three in their bits. All terms with a base insertion, a repeated cap or multiple motifs agree in the two ensembles. Thus only ordered triples of *distinct caps in one motif* enter the difference. These integrals have disjoint domains, and require no convention about the Green singularity. Both the pair of scattered fields and the twice-rescattered field in (1) matter.

Write \(V=2\pi b^3/3\) for the volume of a radius-\(b\) hemisphere. Temporarily approximate each of the two kernels at the three distinct cap centers by its static value and set the input phase differences to zero. This step will be bounded explicitly. Kernels on collinear sites have the common tensor \(D_n\). In units \(U=V^3/(4\pi\ell^3)^2\) the sum of the six ordered contractions, before multiplying by \(1/8\), is
\[
  C_{\rm near}=\frac52\,(\,|c|^2+2\Re c^2\,)\ e^*D_n^2 e .      \tag{2}
\]
The central-site products contribute \(2\) in distance weights, and each end contributes \(2/8\). Permuting the integration indices converts the chain distance weights to the same sum. Since \(D_n^2=I+3nn^T\), the polarization factor is at least one for **every** direction and polarization. At normal incidence the random-axis mean is \(5/2\). At \(u=1\) the normalized quasistatic coefficient difference per motif, including the bit factor, is therefore \(25/16\).

## Uniform margins and the finite frequency interval

Take \(b/\ell=\delta=10^{-4}\), \(k_0\ell\le0.005\) and \(0.99\le u\le1.01\). Write \(h=1.01k_0\ell,\ v=1-2\delta\). In units \(1/(4\pi\ell^3)\), replacing a near static center kernel by the actual kernel anywhere in its two caps changes it by at most
\[
  \eta=24\delta/v^4+2h^2/v .
\]
In fact the derivative norm of the static tensor is at most \(12/(4\pi r^4)\) in every unit direction, and cap offsets change the displacement by at most \(2b\). The dynamic part is bounded above. Each plane-wave phase difference differs from one by at most \(h(2+2\delta)\). As all static center kernels have norm at most two, the error per ordered product, including complex phase and conjugation when applicable, is at most
\[
    E=(4+\eta)\eta+(2+\eta)^2 h(2+2\delta).
\]
On this band \(1.74<|c|^2+2\Re c^2\) and \(|c|^2<2.1\), directly from the Lorentz denominator. Replacing the whole coefficient incurs an error bounded by \(6\cdot3|c|^2 E\). Hence the exact near-triple sum before its bit factor exceeds \(2.4\) in units \(U\), uniformly over all incidence directions and polarizations. These estimates use the finite caps and the outgoing three-dimensional Maxwell Green tensor.

In particular the true difference at order \(t^3\), after removing the common factor, exceeds \(\bar N U/4\). For any fixed finite specimen a strictly positive interval of actual material contrasts works on the entire band. One explicit sufficient choice, also valid for the hyperuniform example below, is
\[
 0<t<\min\left\{\frac1{2B},\frac{\bar N U}{128|D|B^3}\right\},
 \qquad B=\sqrt{2.1}\,[1+k_{\max}^2H^2].                        \tag{3}
\]
Indeed the total absolute tail in the two absorbed-power series after order three is at most \(32|D|B^3t^4\) after removing \(\omega\epsilon_0\Im c/2\): each single expansion is bounded by \(t|D|\sum_{j\ge3}(j+1)(t B)^j\). This estimate uses no random-phase closure. For every fixed \(t\) satisfying (3), the exact absorbing Maxwell specimens have strictly different ensemble means throughout this 2%-wide band and every incident cone away from grazing, hence for any positive spectral/angular weight there. The small parameter bound is conservative and the proof is not an estimate of practical enhancement.

## Hyperuniform extension with exactly three caps per cell

Take a square lattice of spacing \(10R\), a uniform shift in its fundamental cell and a common uniform rotation, so the center law is stationary and statistically isotropic. The marks and axes are independently randomized from cell to cell. Keep a fixed choice among a near and a far location for each bit: the three near coordinates are \((-\ell,0,\ell)\) and the far alternatives are \((R,2R,3R)\) along the same local random axis, with \(R=50\ell\). A one chooses its near location, a zero its far location. There are always three equal, disjoint caps per center, including when all bits are zero. Different cells also have disjoint supports. This ensemble contains diffuse disorder and randomly oriented lattice Bragg rings. The common lattice orientation is a global random variable.

Conditional on the centers and axes, one- and two-site probabilities still agree. Between reciprocal lattice points the diffuse structure factor is
\[
 S_{\rm diff}(q)=\big(\mathbb E|M(q)|^2-|\mathbb E M(q)|^2\big)/3,
 \qquad M(q)=\sum_{j=1}^3 e^{i q\cdot X_j},
\]
by independence of the finite motifs. With \(|M(q)-3|\le9R|q|\), its diffuse part is \(O(q^2)\). The first nonforward Bragg ring is at \(2\pi/(10R)\). Hence the pattern is hyperuniform, including equality of the full diffraction measures under A and B. Bounded decoration of a lattice provides a standard route to suppressing long-wavelength density fluctuations. [Gabrielli](https://arxiv.org/abs/cond-mat/0409594)

The difference in third moments is \(+1/8\) on the all-near triple and alternates sign with each far replacement. For each of the seven other triples, every two-edge path visiting the three sites contains an edge of length at least \((49-2\delta)\ell\). Its kernel norm in the units used above is at most \(G_f=2/(49-2\delta)^3+2h^2/(49-2\delta)\); the other kernel norm is at most \(2+\eta\) (use the off-diagonal bound at distance \(v\ell\), or the near replacement estimate). All phase factors have modulus one. The total subtraction before the bit factor is bounded by \(7\cdot6\cdot3|c|^2 G_f(2+\eta)<0.011\). The exact signed coefficient still exceeds \(2\) before the \(1/8\) factor, so (3) and its positive-measure conclusion apply unchanged. Taking \(k_0\ell=10^{-4}\) also makes the entire lattice spacing subwavelength.

## One external half-space with a perfect back reflector

For the single-exit geometry put an infinite perfect electric conductor at \(z=-d\), the base film in \(-d<z<0\), and the caps at \(z\ge0\). Both ensembles have the same mirror and base thickness \(d=\pi/(2k_0)=\lambda_0/4\). Only the upper half-space carries escaping power. The field in the reference medium (contrast zero) is the incident wave plus its reflection. Write \(k_z=k\cos\theta>0,\ J={\rm diag}(-1,-1,1)\). For incidence from above and unit transverse polarization \(e\),
\[
 E^0(x,z)=e^{i k_\parallel\cdot x}
    [e\,e^{-ik_z z}+J e\,e^{ik_z(z+2d)}],\qquad
 G_k^M(x,y)=G_k(x-y)+G_k(x-y^*)J,
\]
where \(y^*\) is the reflection of \(y\) through \(z=-d\). These satisfy the perfectly conducting tangential boundary condition and outgoing radiation condition for the scattered field. In (1) use \(G_k^M,E^0\). The algebraic cancellation of all lower and mixed-motif coefficients is unchanged.

At a motif center on \(z=0\) remove its common lateral phase and put \(e_m=e+e^{2ik_z d}Je\). For all polarizations \(|e_z|\le\sin\theta\). Thus \(|e_m|^2\ge4\sin^2(k_zd)\cos^2\theta>3.86\) for the stated frequency band and \(0\le\theta\le10^\circ\). This is an electric-field antinode interval for both TE and TM illumination. The near static contraction is now (2) with \(e_m\) replacing \(e\). Relative to the center field, each nearby cap point has field error at most \(\delta_E=2h(1+\delta)\), since it lies within \(\ell+b\) of the motif center and the two plane waves have unit amplitude. Everywhere \(|E^0|\le2\). The image distance between any two caps is at least \(2d\). Its dimensionless Green norm is at most \(\eta_m=2/(2d/\ell)^3+2h^2/(2d/\ell)\). Put \(\eta'=\eta+\eta_m\). The error in each ordered near product is bounded by
\[
  E_M=4(4+\eta')\eta'+16\delta_E .
\]
Indeed subtract the two kernels at the actual fields (each of norm at most two), then subtract the two fields at the static kernels (each of norm at most two). This proof covers the star and the chain contraction. For a far triple the kernel on its required long edge has norm at most \(G_f+\eta_m\); the other has norm at most \(2+\eta'\). The seven far replacements therefore cost at most \(7\cdot6\cdot3|c|^2\,4(G_f+\eta_m)(2+\eta')\). In units \(U\), before the \(1/8\) bit factor, the near sum is at least \(2.5(1.74)(3.86)-6\cdot3(2.1)E_M\). With the previous dimensions the signed sum after the far subtraction exceeds \(8\). Both the ordinary and hyperuniform surfaces thus have strictly greater mean absorption under law A, now with full escape restricted to one radiative half-space.

The same specimen also separates the two ensembles on a **full octave**, \(1/2\le u\le1\), with the same \(10^\circ\) input cone. Put \(x=u^2\). The identity
\[
 2[3(2-x)^2-x]-[(2-x)^2+x]^2=(1-x)(8+6x-5x^2+x^3)\ge0
\]
gives \(|c|^2+2\Re c^2\ge2\), and \(|c|^2\le2\). The minimum of the standing-wave polarization lower bound on this octave is \(4\sin^2[(\pi/4)\cos(10^\circ)]\cos^2(10^\circ)>1.8934\). Using \(h=0.005\) in the preceding error estimates gives a signed coefficient after the bit factor exceeding \(0.2820\,U\) per center even for the hyperuniform surface. Hence the finite contrast condition below and the positive absorption difference apply to every incident spectral weight across this octave. The earlier, stronger \(2\%\)-band margin is useful near the antinode.

For convergence, extend a polarization in \(D\) to its mirror image with value \(Jf\). The restricted PEC volume operator has norm at most \(\sqrt2[1+k^2 H_M^2]\) by the full-space bound, where \(H_M\) is the diameter of an enclosure of \(D\) and its reflection. Set \(B_M=\sqrt{4.2}[1+k_{\max}^2H_M^2]\). Since \(|E^0|\le2\), the summed absolute higher-order tails are at most \(128|D|B_M^3t^4\) after removing the common factor. For example \(0<t<\min\{1/(2B_M),\bar N U/(512|D|B_M^3)\}\) suffices for a uniform positive true difference throughout the band and cone. The mirror has zero absorption; the load comes entirely from the common Lorentz material.

Finite-input-power absorptance can also be measured without a geometric-area convention. Illuminate by a narrow angular-spectrum wave packet with square-integrable smooth transverse spectrum supported inside the input cone. Choose its center direction strictly inside that cone; prior to power normalization, smooth packets of unit angular integral approximate the incident plane wave and its PEC reflection uniformly on every bounded specimen. Normalize transverse polarizations smoothly on the packet support. At fixed sufficiently small positive \(t\), the volume inverse is bounded uniformly across the band, and the difference of ensemble absorptions is continuous in the incident field on \(D\). The strict uniform margin therefore persists for sufficiently narrow, but finite-width, packets around a smaller closed incidence cone. Their finite incoming power is the same under both ensembles; dividing by it gives different dimensionless absorbed fractions with a single external half-space. The contrast thresholds proved here depend on aperture size.

## Radiative coupling with *lossless* texture elements

There is a second observable when dissipation in the surface elements is excluded. Keep the same absorbing base susceptibility \(tc(\omega)\) and give all caps identical positive real susceptibility \(t\). Measure the complex co-polarized **forward far-field scattering amplitude** relative to the incident plane wave (for example interferometrically), with the usual outgoing \(e^{ikr}/r\) normalization. After the transverse projection its component along \(e\) is \(k^2/(4\pi)\) times the integral of the induced polarization against \(e^*\exp(-i\mathbf k\cdot\mathbf r)\) in relative-permittivity units. The first two ensemble coefficients agree. In its third-order term only insertions at three distinct caps of one cell differ. Each contributes the chain contraction of (1) with input phase at its last cap and output conjugate phase at its first cap. Its material coefficient is one. Before the \(1/8\) bit factor, the real part of the near-sum in units \(U\) is at least \((5/2)e^*D_n^2e-6E\); the seven far replacements in the hyperuniform case cost at most \(42 G_f(2+\eta)\). This remains strictly positive uniformly. The same convergent volume expansion bounds the higher orders for finite apertures and sufficiently small \(t>0\). Thus the complex channel coupling also differs for identical lossless scatterers placed on an absorbing planar film. This field-amplitude comparison does not, by itself, determine the power dissipated specifically inside the flat base.

## What follows for a light-trapping bound

The difference in this example is third order in the contrast of a passive material. Single scattering cannot distinguish the two ensembles by their pair statistics. The free-standing result has two vacuum half-spaces. The quarter-wave PEC-backed result has one escape hemisphere and a finite incidence cone. Both use a finite patterned slab and total absorption in the slab and its same-material relief. If a separate lossless texture is used and absorption is counted only in an underlying active flat layer, its expansion has a different coefficient. The positive difference per cluster also gives a positive difference **per unit area of the third Taylor coefficient** for expanding windows at fixed center density. The elementary convergence bound (3) is size-dependent; it does not establish a uniform thermodynamic limit for the full power at fixed nonzero contrast. Neither comparison establishes a violation of the statistical or periodic ceilings in the catalog or orders optimal designs by their prescribed \(S\). Quantitative QNM linewidths, channel couplings and nonlinear absorption averages need data beyond pair statistics unless an additional closure is imposed.

Run **python3 verify_homometric.py** using the Python standard library. The [recorded run](homometric_output.txt) checks the finite laws, physical tensor contractions and uniform error constants, the hyperuniform expression, and a finite-contrast witness.
