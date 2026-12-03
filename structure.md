# What the surface spectrum predicts in a weak-scattering slab model

## Angularly resolved modal sum

Take a lossless back reflector, one exterior hemisphere, a nondispersive slab of index \(n>1\), and weak bulk absorption \(\alpha\). Write \(k=\omega/c\), \(p=k_{\parallel,\mathrm{out}}/k,\ b=k_{\parallel,\mathrm{slab}}/k\). The projected illumination and escape cones are disks \(D_i,D_e\) with radii \(i=\sin\theta_i,\ e=\sin\theta_e\). Equal occupation of exterior channels uses \(d^2p\), equivalently \(\sin\theta\cos\theta\,d\theta\,d\phi\). A directional result below also covers \(i=0\).

Specify the following additional optical model. Use the independent-resonance cross-section sum, with a spectral averaging interval containing many narrow lines and slowly varying parameters. Each resonance has energy absorption rate \(\gamma_a=\alpha c/n\). For the selected polarizations its exterior energy decay into \(d^2p\) is \(\Gamma w_k(b-p)d^2p\), restricted to \(D_e\). Here \(\Gamma>0\) sets the radiative rate, \(w_k\ge0\) is an isotropic probability density on the momentum-transfer plane, and the same law governs reciprocal incoupling. This is a scalar, mode-independent surface matrix element. Take the rates as deterministic or self-averaged. An ensemble Born calculation gives only their means unless the self-averaging step is justified.

In first-order surface scattering, a continuous height profile contributes its centered power spectral density (PSD). For identical scatterers the Born intensity has the form \(\rho|\widehat f(q)|^2 S(q)\), with number density \(\rho\), single-particle form factor \(\widehat f\), and positional structure factor \(S\). Polarization, interface field amplitudes, flux normalizations and mode overlaps generally multiply this kernel. We hold them fixed in the scalar model. A fixed physical PSD \(w_{\rm phys}\) with integral one gives \(w_k(q)=k^2 w_{\rm phys}(kq)\). Thus a single sample uses the same physical momentum spectrum at all frequencies.

Set

\[
 H_r(b)=\int_{D_r} w_k(b-p)\,d^2p,\qquad
 \delta=\gamma_a/\Gamma,\qquad
 h_n(b)={\mathbf1_{\{|b|<n\}}\over2\pi n\sqrt{n^2-|b|^2}} .
\]

The density \(h_n\) integrates to one. It comes from projecting the uniform internal direction on a hemisphere, for which \(\cos\vartheta\) is uniform on \([0,1]\). Define \(F_{\rm lin}\) as the frequency-smoothed resonant cross-section sum divided by \(\alpha d\). In this model,

\[
\begin{split}
 F_{\rm lin}(p)&=4\pi n^2\int h_n(b)
                   {w_k(b-p)\over\delta+H_e(b)}\,d^2 b,\\
 \overline F_{\rm lin}(D_i)&={4n^2\over i^2}\int h_n(b)
                   {H_i(b)\over\delta+H_e(b)}\,d^2 b\quad(i>0).
                                                               \tag{1}
\end{split}
\]

Zero-rate dark modes contribute zero in the limiting ratio at \(\delta=0\). To check the prefactor, a resonance with energy decay rates has spectral area \(2\pi\gamma_a\gamma_{\rm in}/(\gamma_a+\gamma_e)\) into an occupied incident port. On lateral area \(L^2\), the two-polarization bulk mode density per angular frequency is \(L^2d n^3\omega^2/(\pi^2c^3)\). The number of exterior ports in the incident disk is \(L^2\omega^2 i^2/(2\pi c^2)\). Multiplication by the modal area and division by the occupied port count give (1). Uncoupled polarization copies may equivalently be counted separately. In the overcoupled limit, a flat transfer spectrum over all sampled transfers gives \(H_i/H_e=i^2/e^2\) and \(F_s=4n^2/e^2\). The large-area mode count is a continuum approximation. Equation (1) is a local spectral average in the weak-absorption cross-section theory. It does not imply a strong-absorption exponential. [Yu, Raman and Fan](https://doi.org/10.1073/pnas.1008296107) · [Collin and Giteau, Supplemental §S.7](https://arxiv.org/html/2407.19559v1#A7)

## Exact angular integral and per-mode upper bound

For fixed \(|b|=B\), let \(d\mu_k(Q)=2\pi Q w_k(Q)dQ\) be the radial probability measure, also allowing rings as weak limits. A circular transfer shell at radius \(Q\) meets \(D_r\) in an angular fraction

\[
 a_r(B,Q)=
 \begin{cases}
 1,&B+Q\le r,\\
 0,&|B-Q|\ge r\ \text{and }B+Q>r,\\
 \pi^{-1}\arccos[(B^2+Q^2-r^2)/(2BQ)],& |B-Q|<r<B+Q .
 \end{cases}
\]

For \(B Q=0\) the fraction is simply \(\mathbf1_{\{B+Q\le r\}}\). Direct angular integration yields \(H_r(b)=\int a_r(B,Q)d\mu_k(Q)\). If the transfer spectrum is supported in a radial set \(\mathcal Q\), then

\[
 {H_i(b)\over\delta+H_e(b)}\ \le\
 \sup_{Q\in\mathcal Q}{a_i(B,Q)\over\delta+a_e(B,Q)}.             \tag{2}
\]

The ratio on the left is a weighted mean of the shell ratios. A single optimal ring, or rings approaching the supremum, makes (2) sharp for one mode. Different modes and frequencies must share the physical spectrum. The integral of the per-mode suprema is an upper bound and can exceed what one pattern attains.

For a guided mode \(B>e\) and \(0<i<e\), (2) is at most \(i/e\), whatever the radial spectrum and \(\delta\ge0\). To see this, in the nonzero arc use
\[
 \pi a_r=2\arcsin\!\left({\sqrt{r^2-(B-Q)^2}\over 2\sqrt{BQ}}\right).
\]
The smaller arcsine argument is at most \(i/e\) times the larger one. Convexity of \(\arcsin\) on \([0,1]\) gives \(a_i/a_e\le i/e\). The value approaches \(i/e\) at \(Q=B\) as \(B/e\to\infty\), \(\delta=0\). Compared with the isotropic reference \(i^2/e^2\), a well-placed finite-\(Q\) shell can concentrate significantly more power in the illumination cone. If its support misses \([B-i,B+i]\), incoupling vanishes at this order. A stealth gap \(0<Q<Q_0\) with \(Q_0>B+i\) is one way to make that happen. If \(Q_0<B-e\), changing the spectrum solely below \(Q_0\) leaves both rates of this particular mode invariant at fixed rate normalization. The exponent in a law \(S(Q)\sim Q^\beta\) near zero thus cannot determine trapping of a finite-momentum guided mode.

For any specified \(w_k\), write \(m=\int h_n H_i/(\delta+H_e)\,d^2b\) and \(t=i/e>0\). Equation (1) exceeds the isotropic coefficient if and only if \(m>t^2\). It exceeds the catalog's single-channel periodic coefficient if and only if \(m>(2\pi/\sqrt3)t^2/(1+t)^2\). These comparisons concern smoothed weak absorption of the full mode population. A per-mode branching ratio alone cannot establish either inequality.

## One fixed annular spectrum beats both coefficients inside the scalar model

Give \(w_{\rm phys}\) any normalized isotropic density supported on \([q_-k_0,q_+k_0]\). Choose a band \(k/k_0\in[s_-,s_+]\) and define
\[
 Q_-=q_-/s_+,\quad Q_+=q_+/s_-,\quad
 B_-=Q_- -i,\quad B_+=Q_++i .
\]
Suppose \(e<B_-\le B_+<n\) and \(e<2\sqrt{B_-Q_-}\). Every momentum \(b\) illuminated by an incident \(p\in D_i\) is guided and lies in \([B_-,B_+]\). For each such \(b\),
\[
 h_n(b)\ge{1\over2\pi n\sqrt{n^2-B_-^2}},\qquad
 H_e(b)\le u_e:={2\over\pi}\arcsin{e\over2\sqrt{B_-Q_-}}.
\]
The second bound uses the arc formula, including its zero-arc case. Since \(\int w_k(b-p)d^2b=1\) on the internal modal disk for all these \(p\), the first line of (1) gives
\[
 {F_{\rm lin}(p)\over F_s}
  \ge {e^2\over2n\sqrt{n^2-B_-^2}(\delta+u_e)}.                    \tag{3}
\]

For example, take \(n=1.25,\ e=1,\ i=0.01,\ [q_-,q_+]=[1.220,1.221]\) and \([s_-,s_+]=[0.985,1.015]\). Then \(1.1919704 < |b| < 1.2495940\) on the illuminated support (up to boundary rounding). For \(\delta\le10^{-4}\), (3) gives \(F_{\rm lin}/F_s\ge3.87177\) throughout the 3% band, for **every** direction in the prescribed cone. The periodic coefficient normalized to the same \(F_s\) is \(2\pi/[\sqrt3(1+i/e)^2]=3.55612\) to within \(2\times10^{-5}\). A second case with \(n=1.10,\ i=0.002,\ e=1,\ [q_-,q_+]=[1.064,1.0647]\), \([s_-,s_+]=[0.97,1.03]\) gives \(3.68054\) against \(3.61313\) on a 6% band. These intervals can contain many narrow modes. Positive spectral weights supported within the bands preserve the comparisons. The mechanism is the large projected bulk density near the internal grazing direction, combined with finite angular radiative branching.

An isotropic, disordered, smooth and bounded *continuous height* with the required support exists. Start with a centered unit-variance stationary Gaussian field \(G(x)\) with correlation \(c(x)=\exp[-|x|^2/\ell^2]\). The bounded field \(\sin G(x)\) has covariance \(e^{-1}\sinh(c(x))\), by the Gaussian characteristic function. Its spectral density is strictly positive, since the positive series has a nonzero Gaussian first term. Convolve with a real radial Schwartz filter whose Fourier transform is smooth and supported in the physical annulus. This preserves stationarity, isotropy and ergodicity and yields a bounded smooth height with a continuous stealth gap. Overall scaling can make both the height and slope arbitrarily small. For a prescribed smooth spectral density of the form \(\chi^2\) supported in the annulus, divide the smooth compactly supported \(\chi\) by the square root of the positive input spectrum to obtain the Fourier filter. This construction prescribes the height covariance. A point process with additional pair-correlation realizability conditions is a different design problem.

The scalar assumptions matter to (3). A dielectric boundary can suppress the near-grazing field at the textured interface, radiate through further ports, mix internal modes or acquire angle-dependent coupling phases. A Maxwell solution or calibrated optical matrix elements are needed to turn this coefficient comparison into a device prediction. Conversely, specifying only bulk LDOS and a positional structure factor leaves precisely these quantities free. Equations (1)–(3) give neither optimality over arbitrary periodic textures nor a uniform strong-absorption solution for correlated disorder.

## Experimental scope and prior work

Collin and Giteau treat **angle-independent absorption**, which is stronger than rotational invariance in the surface plane. Their 2024 preprint explicitly identifies correlated disorder as a further direction. The 2026 journal publication establishes the two reference limits used here. Its periodic branch uses an angle-restricted, single-radiative-channel design. [2024 derivation](https://arxiv.org/html/2407.19559v1) · [2026 publication](https://journals.aps.org/prxenergy/abstract/10.1103/1tzg-hgqx)

Tavakoli and coauthors measured 66.5% solar absorption from 400 to 1050 nm in a free-standing, 1 µm crystalline silicon film with an optimized hyperuniform texture. The paper uses the decorated pattern's spectral density to account for the building block as well as positional correlations. The reported gain concerns this textured film and its references. [Tavakoli et al., ACS Photonics 2022](https://doi.org/10.1021/acsphotonics.1c01668)

Lambertz and coauthors compared fabricated hyperuniform and periodic patterns on 4.8 µm crystalline-silicon cells. They report 10% greater mean external quantum efficiency over 750–1000 nm relative to their periodic designs. EQE includes charge collection, while the paper separately simulates absorptance. This is a measured advantage over a specific periodic comparator. [Lambertz et al., ACS Photonics 2026](https://doi.org/10.1021/acsphotonics.6c01224)

Bigourdan, Pierrat and Carminati calculated absorption in absorbing subwavelength scatterers embedded in a transparent medium. Their modeled gain over an uncorrelated distribution at the same density comes from suppressed scattering during penetration. The absorbing constituents and geometry differ from a patterned face on a bulk-absorbing slab. An experimental study of a stealthy photonic crystal slab further observed residual scattering inside the nominal exclusion regime, including effects of multiple scattering and radiative leakage. A leading-order spectral zero does not establish an exact zero for Maxwell waves. [Bigourdan et al., Optics Express 2019](https://arxiv.org/abs/1806.08188) · [Stealthy-Hyperuniform Wave Dynamics, Physical Review X 2026](https://journals.aps.org/prx/abstract/10.1103/8bz9-5g8s)

The [verification script](verify_structure.py) checks (2) against direct angular counting and (3) against independent numerical integration of (1). [Recorded output](structure_output.txt)
