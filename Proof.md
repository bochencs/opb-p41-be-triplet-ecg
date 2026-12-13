# Triplet dipole response of infinite-mass Be

## Symmetry and normalization

Use atomic units, an immobile point nucleus and the Coulomb Hamiltonian in the problem. Each primitive has a real, positive definite exponent matrix $A$ and a polynomial times

$$
G_A=\exp[-\sum_{ij}A_{ij}\mathbf r_i\cdot\mathbf r_j].
$$

The ten stored coefficients multiply the four squared radii and the six squared pair distances (lower triangle, row order). The last entry is a zero-based angular index. Off-diagonal entries of $A$ are minus the corresponding pair coefficients; the row sums are the radial coefficients. Individual coefficients can be negative after refinement. It is $A$, not each coefficient, that must be positive definite.

In the basis labelled by the position of the one down spin, the spin vector is $v=(-1,1,0,0)/\sqrt2$. Its components sum to zero, so $S_+v=0$. With $M_S=1$, the identity $S^2=S_-S_++S_z(S_z+1)$ gives exactly 2. Antisymmetrization commutes with these operators. The orbit of the spin vector contains every difference of two coordinate vectors and spans the three-dimensional sum-zero subspace. Thus no other spin function is required when the spatial orbit is unrestricted. Matrix elements need just one antisymmetrizer, with weights

$$
w_\pi=\operatorname{sgn}(\pi)\,v^T P_\pi v.
$$

The common normalization cancels. For the singlet calibration use the product of two pair singlets. For helium the two active slots have the antisymmetric spatial projector $1-P_{34}$.

## Ordered Gaussian contractions

In each permutation let $B$ denote the permuted ket exponent, $C=(A+B)^{-1}/2$ and $N=\det(A+B)^{-3/2}$. The common power of $\pi$ is omitted. Completing the square gives the Cartesian covariance $\langle r_{i\mu}r_{j\nu}\rangle=C_{ij}\delta_{\mu\nu}$. The S, polar P, D and axial P polynomials are respectively $1$, $z_a$ and the two signs in

$$
Q_{ab}^{\pm}=(z_a x_b\pm z_b x_a)/2.
$$

Writing $c,d$ for ket indices, the overlap divided by $N$ is respectively

$$
W(C)=1,\qquad C_{ac},\qquad (C_{ac}C_{bd}\pm C_{ad}C_{bc})/2.
$$

For kinetic energy, introduce linear sources $u,v$ on the two Gaussians in one Cartesian direction. The product mean is $C(u+v)$. Integration by parts gives a source-independent contribution $6\operatorname{tr}(ACB)$ in three dimensions. The product of the two mean logarithmic gradients is $-\lVert 2BCu-2ACv\rVert^2/2$. Its mixed term is $u^T K v$ with $K=4CBAC$. Pure same-side terms vanish in the selected Cartesian contractions. Consequently

$$
T/N=6\operatorname{tr}(ACB)W(C)+\left.\frac{d}{dt} W(C+tK)\right|_{t=0}.
$$

The mixed kernel is ordered, not symmetrized over the electron indices. For $1/|q^T\mathbf r|$, use the Gaussian integral representation of the reciprocal distance. With $h=q^TCq$, $b=Cq$, and $t=\sqrt{2h}\,s/\sqrt{1+2hs^2}$ for the auxiliary Gaussian $\exp(-s^2|q^T\mathbf r|^2)$, this gives

$$
V_q/N=\sqrt{2/(\pi h)}\int_0^1 W(C-t^2bb^T/h)\,dt.
$$

Only the moments $1,1/3,1/5$ occur. Sum with charge factors $-Z$ for $q=e_i$ and $+1$ for $q=e_i-e_j$. These expressions also generate analytic energy derivatives via $dC=-2C(dA+dB)C$ and $d\log N=-3\operatorname{tr}[C(dA+dB)]$. For a metric-normalized Ritz vector the derivative is $c^T(dH-E\,dO)c$, where $O$ is overlap. Refinement uses local triangular transformations of Cholesky factors with exponential diagonal entries.

## Dipole and response

The P–S dipole integral divided by $N$ is $\sum_j C_{aj}$. For a transverse dipole and the two quadratic channels it is $\sum_j(C_{ac}C_{jd}\pm C_{ad}C_{jc})/2$. Under rotations the symmetric traceless tensor has projector $(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/2-\delta_{ij}\delta_{kl}/3$. Its $zz,zz$ and $zx,zx$ entries are $2/3$ and $1/2$. Their ratio gives the longitudinal D strength. The antisymmetric tensor has zero longitudinal projection. With $R_L$ denoting the separate contractions in the chosen Cartesian normalization,

$$
\alpha_{zz}=R_S+4R_D/3,\quad \alpha_{xx}=R_D+R_{P^e},\quad
\alpha_0=R_S/3+10R_D/9+2R_{P^e}/3.
$$

For each channel $d=Dc_0$, $M_\pm=H-(E_0\mp\omega)O$. Stationarity of $x^TM_\pm x-2d^Tx$ gives $M_\pm x_\pm=d$ and $R=d^T(x_++x_-)$. The stationary point is a minimum only for positive definite $M_\pm$. In the excited S calculation the lower P pole is retained with negative sign. The Schur complement for a new block $B$ is $G=M_{BB}-M_{BA}M_{AA}^{-1}M_{AB}$; the residual is $r=d_B-M_{BA}x_A$. A single candidate changes the contraction by $r_i^2/G_{ii}$. Greedy elimination updates the other candidates before adding the selected block. For energy selection the driving residual is $(H_{BA}-E O_{BA})c_A$ with a shift below the lowest root in the selection metric.

Diagonalizing the pair $(H,O)$ independently gives $R=\sum_n 2\Delta_n |c_n^Td|^2/(\Delta_n^2-\omega^2)$. The component sum rule follows from $[D_i,[H,D_i]]=N_e$: the potential commutes with the dipole and each electron supplies one kinetic commutator. Thus $2\sum_n\Delta_n |c_n^Td|^2=N_e$ in the complete space. This moment weights the high-energy tail more heavily than the static inverse moment. In the largest odd space it is evaluated without a full spectrum, as $2y^T(H-E_0 O)y$ with $Oy=d$.

For a second static check, the field calculation retains the initial symmetry block and its directly coupled blocks, puts $F D$ in the off-diagonal blocks and follows the appropriate generalized eigenvalue. Other blocks cannot enter the second derivative. Write the initial block vector as $c_0+u$, with $c_0^TOu=0$, and the other blocks as $v_j$. With $M_j=H_j-E_0O_j$, iterate

$$
M_jv_j=\delta E O_jv_j-FD_j(c_0+u),\qquad
b=F\sum_jD_j^Tv_j,\qquad \delta E=c_0^Tb,
$$

$$
(M_0+Oc_0c_0^TO)u=\delta E O(c_0+u)-b.
$$

Reproject $u$ after each step. Solving for the change avoids subtracting two total energies. The two estimates $-2\delta E/F^2$ are combined as $[4\alpha(F/2)-\alpha(F)]/3$.

## Numerical sequence

The initial random bases were enlarged by residual selection and refined by L-BFGS in Cholesky coordinates. Separate searches for the lowest and second polar P roots were combined. The first driven expansions used a shift of 0.045 hartree above the initial energy for Be triplet even channels; later ones used 0.055. These are selection parameters only. All reported contractions use zero or the stated 0.1 hartree. Additional functions used the four possible electron labels in the odd channel and scalar and quadratic radial functions transferred between sectors. In the final scalar response space the two exponent displacements along $U=(e_4\mathbf1^T+\mathbf1e_4^T)/2$ span a centered approximation to $-\partial_t G_{A+tU}|_{t=0}=(\mathbf r_4\cdot\sum_j\mathbf r_j)G_A$. This supplies the trace part of the longitudinal dipole image. The response uses the actual displaced integrals, not a numerical derivative of an energy.

First hold the odd space at 1,160 functions. This isolates the positive-definite even-channel response convergence. $K_D$ counts one radial basis, used in both orientations.

| $K_S$ | $K_D=K_{P^e}$ | $\alpha_{zz}$ | $\alpha_{xx}$ | $\alpha_0(0.1)$ |
|---:|---:|---:|---:|---:|
| 1924 | 400 | 37.714142 | 39.360152 | 57.262765 |
| 2524 | 1000 | 37.910666 | 39.507251 | 57.454550 |
| 3604 | 2080 | 37.948169 | 39.535551 | 57.502457 |
| 4276 | 2752 | 37.966139 | 39.561317 | 57.537586 |
| 4756 | 3232 | 37.968669 | 39.563972 | 57.542989 |
| 4756 | 4384 | 37.971169 | 39.566797 | 57.548678 |

The next sequence improves the initial states too. A variational upper bound for an energy does not imply a bound for the resulting polarizability. In particular the converged longitudinal response is smaller than the last entry of the fixed-state calculation.

| $K_{P^o}$ | $K_S$ | $E(2P)$ | $E(3S)$ | $E(3P)$ | $E(3P)-E(3S)$ | raw $\alpha(3S)$ | corrected |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1160 | 4756 | −14.56720823 | −14.43006391 | −14.39893782 | 0.03112609 | 1169.87684 | 1170.89335 |
| 2100 | 4756 | −14.56721075 | −14.43006391 | −14.39894215 | 0.03112176 | 1171.39001 | 1172.24432 |
| 3464 | 4756 | −14.56721381 | −14.43006391 | −14.39894899 | 0.03111493 | 1172.84135 | 1173.43968 |
| 4424 | 4756 | −14.56721473 | −14.43006391 | −14.39895350 | 0.03111041 | 1173.81912 | 1174.24839 |
| 6624 | 4756 | −14.56723239 | −14.43006391 | −14.39896070 | 0.03110321 | 1174.80181 | 1174.95993 |
| 9524 | 6496 | −14.56723726 | −14.43006524 | −14.39896430 | 0.03110094 | 1175.03690 | 1175.10979 |
| 12424 | 7656 | −14.56723867 | −14.43006562 | −14.39896509 | 0.03110053 | 1175.05062 | 1175.10810 |

The last column changes only the first two denominators in the S response. For the computed residues $m_j=2|c_j^Td|^2$, add $\sum_{j=1}^2 m_j(1/\Delta_j^*-1/\Delta_j)$ with $\Delta^*=(-0.137176,0.031099)$ from the three energies in the problem. No measured levels enter. The last uncorrected interval exceeds the supplied difference by 1.53 microhartree. In the 9,524-function calculation the lower pole contributes −13.0963 and the upper pole 1163.7059 a.u.; the other states together contribute 24.4273 a.u. The corrected value is sensitive to the precision of the supplied energies as well as to the computed residues.

## Independent contractions

At sizes 9524, 6496, 6362 and 5735 in polar P, S, D and axial P order, the spectral and driven results are:

| Channel | Static spectral | Static driven | Dynamic spectral | Dynamic driven | First moment |
|---|---:|---:|---:|---:|---:|
| S | 15.71705844 | 15.71705846 | 31.17657929 | 31.17657936 | 1.17581905 |
| D | 16.67966249 | 16.67966250 | 21.71951860 | 21.71951862 | 2.11837937 |
| Axial P | 22.89127091 | 22.89127095 | 34.51188589 | 34.51188600 | 1.88174833 |

The directional TRK totals are 4.000325 and 4.000128. The S initial state gives 4.000145. The field check uses raw energies throughout:

| Initial state and direction | $F=10^{-4}$ | $F=5\times10^{-5}$ | Extrapolated | Driven |
|---|---:|---:|---:|---:|
| 2P longitudinal | 37.95675104 | 37.95664413 | 37.95660850 | 37.95660846 |
| 2P transverse | 39.57092790 | 39.57093206 | 39.57093344 | 39.57093344 |
| 3S | 1174.903295 | 1175.003487 | 1175.036885 | 1175.036895 |

An independent 4,424-state polar P spectrum with 4,756 S functions gives 1173.81911507 for the raw S response, versus 1173.81911539 driven. Its first moment is only 3.61106. Extending the angular labels of the polar functions accounts for much of the missing high-energy strength. Agreement between two contractions in a small space tests the algebra, not the completeness of that space.

## Calibration and final estimates

| Initial state | $K_S$ | $K_P$ | Energy | Static driven | Static spectral | TRK |
|---|---:|---:|---:|---:|---:|---:|
| He triplet | 412 | 700 | −2.175229371 | 315.63039228 | 315.63039221 | 1.99626 |
| Be singlet | 1924 | 5427 | −14.667347100 | 37.75285087 | 37.75285087 | 4.00006 |
| Be singlet | 1924 | 7747 | −14.667347100 | 37.75487645 | | |
| Be singlet | 1924 | 8907 | −14.667347100 | 37.75518111 | | |

The last two singlet rows add radially scaled functions to the polar sector. At the precision of the calibration examples the results are 315.63 and 37.76.

The final P response uses 12,424 odd functions and 7,656, 8,682 and 6,895 functions in S, D and axial P. The scalar trace functions are used for this response; the S initial state of the separate excited-state calculation uses a different 7,656-function space with diffuse radial dilations. The two share the 6,496-function prefix.

| Quantity | 6,624 odd | 9,524 odd | 12,424 odd | Last relative change | Estimated absolute error |
|---|---:|---:|---:|---:|---:|
| Longitudinal | 37.957550 | 37.956608 | 37.956983 | 0.0000099 | 0.009 |
| Transverse | 39.571975 | 39.570933 | 39.570626 | 0.0000078 | 0.009 |
| S, corrected | 1174.959930 | 1175.109788 | 1175.108095 | 0.0000014 | 0.4 |
| Dynamic scalar | 57.535686 | 57.532916 | 57.533263 | 0.0000060 | 0.018 |

The largest P calculation gives longitudinal and transverse moments of 4.000105 and 4.000082. At 0.1 hartree the corresponding responses are 60.13676231 and 56.23151357. The estimates use the largest spaces directly, with only the signed interval replacement described above. The error allowances exceed the spread of the last three rows. For the S response the allowance also covers the 0.058-unit last interval adjustment and the sensitivity to rounding the input energies. These are empirical estimates: shared radial functions can leave correlated errors across the entire ladder.
