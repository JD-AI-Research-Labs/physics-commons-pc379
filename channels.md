# A channel-resolved bound for a correlated surface

An input cone specifies a mixture of radiation channels. A pole count alone does not determine how much of each resonance is excited by that mixture. This section gives a strong-absorption bound for arbitrary coherent overlap in a finite temporal coupled-mode model, its weak-loss limit, and a reciprocal coupled-mode example exceeding both reference curves.

## Incident ensemble and benchmark

Use a reflecting back surface, one exterior half-space in air, and both transverse polarizations. Quantize on a large lateral area \(A_0\); use power-normalized plane-wave channels. At fixed frequency, uniform incident radiance restricted to a cone is the equal incoherent mixture on its \(K=N_i\) channels. The angular measure is proportional to \(\cos\theta\,d\Omega\). For \(k_0=\omega/c\), writing \(s_j=\sin\theta_j\), the leading large-area count is
\[
 N_j=\frac{2 A_0}{(2\pi)^2}\,\pi k_0^2 s_j^2
     =\frac{A_0\omega^2 s_j^2}{2\pi c^2},\qquad j=i,e.                 \tag{1}
\]
Include every possible outgoing port in the escape space. For another angular spectrum specify its covariance instead. A single incident plane wave has a finite polarization rank and is treated with that rank; inserting \(s_i=0\) into the continuum cone count is invalid.

The published Collin–Giteau paper distinguishes the periodic **single diffraction channel** design from the large-cell equal-rate angular model. Table I gives \(F_h=8\pi n^2/[\sqrt3(s_i+s_e)^2]\), and \(F_s=4n^2/s_e^2\) for matched cones. With unrestricted escape the hexagonal factor exceeds \(4n^2\) for \(\theta_i<64.8^\circ\). Their Lambertian reference is \(F\alpha d/(1+F\alpha d)\); their absorption upper envelope is \(1-e^{-F\alpha d}\). Angularly unequal coupling is outside the equal-rate assumption of their Eq. (20). [Collin and Giteau, Eqs. (19)–(22) and Table I](https://journals.aps.org/prxenergy/pdf/10.1103/1tzg-hgqx) · [Yu, Raman and Fan, statistical coupled modes](https://doi.org/10.1073/pnas.1008296107)

## Projected log-area theorem

Let \(H=H^\dagger\) describe \(m\) resonance coordinates and \(G_a\succeq0\) their material **amplitude** damping. Power-normalized coupling to all escape channels is described by \(W\), with \(G_r=WW^\dagger\). Set
\[
 D(\omega)=i(H-\omega I)+G,\quad G=G_a+G_r,\qquad
 S=I-2W^\dagger D^{-1}W .
\]
This is a finite-dimensional passive frequency-independent TCMT with a lossless direct path. A constant unitary multiplying all outgoing waves has no effect on the following power measurements. Assume the relevant poles lie strictly below the real axis; decoupled unobservable states can be removed. The following finite-band bound uses all modes in this model, and does not require independent or evenly spaced resonances. Frequency-dependent material data can instead be described in locally constant bins with a controlled model error, or by enlarging the realization when available.

Let \(U\) have orthonormal columns spanning the \(K\) incident channels, \(W_i=WU\), \(G_i=W_iW_i^\dagger\). The power surviving a coherent incident superposition is the quadratic form of \(M_i=U^\dagger S^\dagger S U\). Direct multiplication gives
\[
 I-M_i=4W_i^\dagger D^{-\dagger}G_a D^{-1}W_i,\qquad 0\preceq M_i\preceq I .
\]
For uniform frequency averaging over a band \(B\) of angular width \(\Delta\), define \(L_i(B)=\int_B-\log\det M_i\,d\omega\). Then
\[
 \overline A_i=1-\frac{1}{K\Delta}\int_B{\rm tr}\,M_i\,d\omega
 \ \le\ 1-\exp[-L_i(B)/(K\Delta)]
 \ \le\ 1-\exp[-L_i(\mathbb R)/(K\Delta)].                           \tag{2}
\]
This is the arithmetic-geometric mean inequality for all the survival eigenvalues jointly across the band. Equality in the first inequality requires constant survival across these modes and frequencies almost everywhere. Isolated real zeros have integrable logarithms. A nonuniform spectral probability measure can be used in the first inequality with its corresponding weighted log area.

There is an exact small-matrix evaluation of the whole-line budget. The Schur complement and determinant lemma give
\[
 \det M_i=
 \frac{\det\begin{pmatrix}D&2G_i\\2G_a&D^\dagger\end{pmatrix}}
 {|\det D|^2}\quad(\omega\in\mathbb R).
\]
The monic numerator polynomial has \(2m\) roots, the eigenvalues of
\[
 Z_i=\begin{pmatrix} H-iG&-2iG_i\\2iG_a&H+iG\end{pmatrix}.
\]
It is nonnegative on the real axis and its roots occur as conjugate pairs, with even multiplicity at any real zero. The denominator contains the poles of \(H-iG\) and their conjugates. Integration along the real axis yields
\[
 L_i(\mathbb R)
 =2\pi\left[{\rm tr}\,G-\tfrac12\sum_{z\in{\rm spec}(Z_i)}|\operatorname{Im} z|\right]. \tag{3}
\]
Indeed the integrated logarithmic ratio of quadratics \((\omega-x)^2+y^2\) gives \(2\pi\) times the difference of the absolute widths; real center displacements give zero in the symmetric limit. The complete integrand is \(O(\omega^{-2})\). Algebraic multiplicities count and common factors cancel. Equation (3) is a cone-specific strong-loss calculation even for nonnormal resonances; it takes account of escape into *all* other ports.

For illumination of all channels the scalar scattering determinant is
\[
 \det S=\frac{\det[\omega I-H+i(G_a-G_r)]}{\det[\omega I-H+i(G_a+G_r)]}.
\]
Consequently \(L_e(\mathbb R)\le4\pi\min({\rm tr}\,G_a,{\rm tr}\,G_r)\), by the triangle inequality for the imaginary parts of the numerator roots. A useful stronger cone estimate applies when \(G_i\preceq bG_r\), where the least possible \(b\in[0,1]\) is the largest eigenvalue of \(G_r^{-1/2}G_iG_r^{-1/2}\) on the support of \(G_r\). The nonzero absorption eigenvalues of \(I-M_i\) equal those of \(4G_a^{1/2}D^{-1}G_iD^{-\dagger}G_a^{1/2}\). The corresponding matrix for all ports dominates this operator divided by \(b\) when \(b>0\). Eigenvalue monotonicity and \(-\log(1-bx)\le b[-\log(1-x)]\) give
\[
 L_i(B)\le b L_e(B),\qquad L_i(\mathbb R)\le4\pi b\,{\rm tr}\,G_a .    \tag{4}
\]
It suffices to set \(b=1\) if the angular couplings are unknown. Ratios of diagonal radiative rates alone cannot establish the indicated matrix inequality when different modes radiate coherently into the same ports.

## A sharper branching measurement in weak absorption

For \(C=G+iH\), solve \(CX_i+X_i C^\dagger=G_i\). Fourier–Plancherel, or the causal resolvent integral, gives
\[
 \int_{\mathbb R}{\rm tr}(I-M_i)\,d\omega
 =8\pi\,{\rm tr}(G_a X_i),\qquad
 X_i=\int_0^\infty e^{-Ct}G_i e^{-C^\dagger t}\,dt .                 \tag{5}
\]
This identity holds at finite absorption and determines the projected absorption *area* directly. With \(G_a=\eta Q\) and \(C_r=G_r+iH\) already stable on the relevant subspace, define \(B_i\) by \(C_r B_i+B_i C_r^\dagger=2G_i\). Then \(0\preceq B_i\preceq I\), \(\sum_i B_i=I\) for a partition of the escape space, and the leading whole-line area is \(4\pi\eta\,{\rm tr}(QB_i)+O(\eta^2)\). The log area has the same first derivative because \(I-M_i=O(\eta)\) uniformly with integrable quadratic tails. For independent scalar resonance blocks, \((B_i)_{mm}=\beta_m=\gamma_{i,m}/\gamma_{r,m}\), the radiative branching probability into the incident cone by reciprocity. Generally \(B_i\) also contains mode interference.

For a single pole of material width \(a\), total radiative width \(r\), and incident branching \(\beta\), the exact projected log area is
\[
 L_i=2\pi[(a+r)-\sqrt{(a+r)^2-4ar\beta}]
       \le 4\pi\beta\min(a,r).
\]
Its ordinary absorption area is \(4\pi ar\beta/(a+r)\). They agree to leading order in \(a/r\), but substituting a branching-weighted weak area into an exponential does not generally give the actual strong-absorption response.

## Slab normalization and conditions for comparison

In a narrow fractional band containing many slab modes, the stipulated bulk count including both polarizations is \(\rho=A_0d\,n^2 n_g\omega^2/(\pi^2c^3)\) per unit angular frequency. A bulk-filled mode has \(a=\alpha c/(2n_g)\) for intensity absorption coefficient \(\alpha\). In the nondispersive case \(n_g=n\). With these assumptions, the local material budget \(4\pi a\rho/(K\alpha d)\) becomes
\[
 F_{\rm inc}=\frac{4n^2}{s_i^2},\qquad \theta_i>0.                  \tag{6}
\]
The factor 2 between amplitude and intensity linewidths and the polarization factor in both counts are essential. Replacing the complete finite-model trace in (3)–(4) by \(\rho\Delta a\) assumes a representative local resonance density and negligible edge contributions from lines outside the averaging window, or a stationary repeated comb with its budget per unit frequency. The exact finite-cluster inequality itself counts every coupled mode. For strongly varying \(\alpha,n\), take spectral averages of the binwise bounds with the actual illumination weights; the exponential of a sample-center value does not represent that average.

Under these local bulk hypotheses (4) gives \(F\le bF_{\rm inc}\) for the exponential upper bound, understood as a bound on \(-\log(1-\overline A_i)/(\alpha d)\). Thus \(b\le s_i^2/s_e^2\) excludes a strict improvement over the equal-angular benchmark. If every channel is equivalent, equal illumination over a subcone has the same mean response as over the full escape cone, and the full-cone trace bound gives \(F_s\). In weak material loss the actual leading factor, with no separate mode-area deficits in the local window, is \(F_{\rm inc}\,{\rm tr}(Q B_i)/{\rm tr}Q\). A strict gain over both the isotropic and hexagonal coefficients in that limit requires and, under this area hypothesis, follows from
\[
 \frac{{\rm tr}(QB_i)}{{\rm tr}Q}>
 \max\left\{\frac{s_i^2}{s_e^2},
       \frac{2\pi}{\sqrt3}\frac{s_i^2}{(s_i+s_e)^2}\right\}.          \tag{7}
\]
When the two cones coincide the isotropic upper bound already uses the whole material budget, hence strict improvement over it is impossible under the same bulk-count assumptions. For unequal cones \(F_{\rm inc}\) generally leaves room for preferential coupling. Merely exceeding the thresholds with an *upper* estimate such as \(b\) is inconclusive.

## Attainable within reciprocal coupled-mode theory

A family of reciprocal examples makes the distinction quantitative. In each of \(K\) independent channels use a scalar, equally spaced line comb with spacing \(\delta\), real centers \(\omega_j\), external amplitude width \(r\) and homogeneous material width \(a\). The lossless response of a finite comb is \(s_0(z)=\prod_j(z-\omega_j-ir)/(z-\omega_j+ir)\), and \(s_a(\omega)=s_0(\omega+ia)\). This product has a passive reciprocal one-port TCMT realization: the scalar real reactance \(k=(1-s_0)/[i(1+s_0)]\) vanishes at infinity and has simple real poles at \(s_0=-1\), with residues \(2/\varphi'(x)>0\) since the phase derivative of the product is \(\sum_j 2r/[(x-\omega_j)^2+r^2]\). These poles and residues give \(k=w^\mathsf T(z-H)^{-1}w\) for a real diagonal \(H\) and real \(w\). The resulting Cayley transform is the preceding scattering formula with \(G_r=ww^\mathsf T\), and adding \(aI\) yields the claimed lossy shift. The infinite equally spaced family is the central-band limit of finite combs. Its bright-channel survival power over one period is
\[
 R_b(x)=\frac{\sin^2(\pi x/\delta)+\sinh^2[\pi(r-a)/\delta]}
               {\sin^2(\pi x/\delta)+\sinh^2[\pi(r+a)/\delta]}.
\]
This is the single-channel comb of Collin and Giteau extended here by a specified multiport coupling. [Collin and Giteau, Eq. (8)](https://journals.aps.org/prxenergy/pdf/10.1103/1tzg-hgqx)

For \(N_e\ge2K\), couple each comb to the real unit vector \(\sqrt\beta\,u_j+\sqrt{1-\beta}\,v_j\), with orthonormal \(u_j\) in the incident subspace and orthonormal \(v_j\) in its exterior complement. All orthogonal directions reflect losslessly. This real channel rotation preserves reciprocity. The absorptance for the uniform incident ensemble is exactly \(\beta(1-R_b)\). Set the total mode density \(K/\delta=\rho\), so \(4\pi a/\delta=F_{\rm inc}\alpha d\). As \(r/\delta\) grows the realizable absorption approaches \(\beta[1-\exp(-F_{\rm inc}\alpha d)]\); the port projection can thus leave a permanent unabsorbed fraction. At a fixed positive optical depth, a strict gain over both reference envelopes follows for sufficiently large finite \(r/\delta\) if
\[
 \beta>
 \frac{1-\exp[-\max(F_h,F_s)\alpha d]}{1-\exp[-F_{\rm inc}\alpha d]} .
\]
Every fixed \(\beta<1\) in this construction eventually loses its advantage as the reference absorptances approach one deep in strong absorption.

For \(n=2,\alpha d=0.02,\theta_i=30^\circ,\theta_e=90^\circ,\beta=0.8,r/\delta=1\), the calculated cone absorptance is **0.577569**, above the isotropic envelope **0.273851** and hexagonal envelope **0.403052**. An external basis spread over the exterior complement can give nonzero radiative coupling to every nominal outside channel. This is a realizable reciprocal resonant **network** with the bulk modal count and a chosen angular coupling matrix. Realizing those same couplings with a statistically isotropic dielectric surface of specified structure factor requires additional electromagnetic information. No ordering of such surfaces follows from this example or from \(S(q)\) alone.

The verifier independently integrates scattering eigenchannel data for two coherently coupled modes, compares with (3) and (5), and computes the periodic example. [Verification script](verify_channels.py) · [Recorded output](channels_output.txt)
