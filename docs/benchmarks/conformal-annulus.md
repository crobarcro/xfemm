# Continuous eccentric interface experiment

[Mode and stress control](conformal_annulus.py) · [coupled linear correction](modal_correction.py) ·
[machine sweep](annular-sweep.md)

A change of pairing in the conforming strip produced an excessive
torque jump. For two **circular**, nested traces there is another way
to span the entire air region between them. Solve Laplace's equation
analytically in a concentric coordinate system and project the boundary
data. This is a research calculation outside the production solver.
It has no angular pairing switch. It does require resolvable trace data,
uniform scalar reluctivity and no sources in the replaced air.

## Mapping and weak form

Use complex physical coordinates $z=x+iy$ relative to the outer trace
centre. Let the inner circle have radius $a$, centre $c$, offset
$d=|c|$ and the outer circle radius $b$. Require $a+d<b$. Write

$$
s=b^2-a^2+d^2,\quad
\beta=\frac{2\bar c}{s+\sqrt{((b-a)^2-d^2)((b+a)^2-d^2)}},\quad
p=b^2\bar\beta,\quad
w=\frac{z-p}{1-\beta z},\quad Z(w)=\frac{w+p}{1+\beta w}.
$$

The two limiting points satisfy $p\overline{(1/\beta)}=b^2$ and
$(p-c)\overline{(1/\beta-c)}=a^2$ when $d>0$. Hence the moduli on
the two boundaries are constant, $r_i=a/(1-\beta c)$ and $r_o=b$.
The formula for $w$ has the identity limit at $c=0$. Set $t=\log(|w|/r_i)$,
$q=\arg w$, $h=\log(b/r_i)$. This gives a periodic rectangle of width
$h$ in log radius. Its physical Jacobian columns are
$E=wZ'(w)$ and $iE$. The area factor $|E|^2$ cancels the inverse
metric in the scalar Dirichlet form

$$
a(A,v)=L\nu_0\int_0^{2\pi}\int_0^h(A_t v_t+A_q v_q)\,dt\,dq .
$$

The physical field and stress still need the scale and rotation of
this Jacobian. The map degenerates at contact. It cannot directly
describe noncircular traces such as oval poles.

Harmonic extension between the two boundary traces minimizes this
energy. Integrating by parts yields the outward log-normal derivatives
$(-A_t(0),A_t(h))$. For Fourier order $n>0$ their matrix is

$$D_n=n\begin{pmatrix}\coth(nh)&-\operatorname{csch}(nh)\\
-\operatorname{csch}(nh)&\coth(nh)\end{pmatrix},\qquad
D_0=\frac1h\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.$$

This includes the constant **difference** of potentials across the gap.
The common constant is a null mode. No gauge or sector condition is
added at the interface. For $N$ equispaced angular samples let $P$
interpolate each physical trace at the inverse-mapped angles. The sampled
boundary form is $L\nu_0(2\pi/N)P^T\mathcal F^{-1}D\mathcal F P$.
Use the exact transpose of interpolation on the return path.
The boundary arc-length weight is already accounted for because
$ds=|E|dq$ and $\partial_n=\pm |E|^{-1}\partial_t$.
The real FFT code removes the single Nyquist bin and checks convergence
with increasing samples. It evaluates the sum and difference eigenvalues
$n\tanh(nh/2)$ and $n\coth(nh/2)$ to avoid cancellation. Cost per
action is $O(N\log N)$ plus interpolation. The physical sample
distribution becomes very uneven near contact.

## Physical stress and independent controls

Evaluate both derivatives of the harmonic extension on an internal
$t=\text{constant}$ contour. In complex notation
$g=A_x+i A_y=(A_t+i A_q)/\bar E$ and $B_x+iB_y=-ig$. The outward
normal times arclength for a contour enclosing the inner body is $E\,dq$.
Consequently the complex force and real moment about any point $z_0$ are

$$dF=-L\nu_0 g^2\bar E\,dq/2,\qquad
dM=\operatorname{Im}(\overline{Z(w)-z_0}\,dF).$$

Do not reuse a circular gap harmonic force formula on the mapped
coefficients. The stress integration uses physical coordinates throughout.

The control checks the exact eccentric capacitor energy and signed
load, the circular sixth harmonic with rotated boundary values, and
virtual work along x, y and angle for a 95% offset in direction
(0.8, −0.6) and a 17.13° rotation. The latter uses two step sizes.
Moving the integration contour from 20% to 80% of log width also
checks recovery. With $a=28.25$, $b=29.25$, $L\nu_0=1$, the combined
test converges from 64 to 256 samples to energy 361.308168, forces
(−3051.462132, 2272.094710) and torque −1709.409667.
The operator tests check symmetry, nonnegative work, the constant
null mode, both circular trace eigenvectors at orders 1, 6 and 36
and a translated pair with 512 and 256 physical nodes.

## Machine experiment

An optional final filename on `--annular-sweep` exports potentials
on the two circular traces for a single conforming pose. Their centres
are at different fractions of the rotor offset. The retained air in the
rotor and stator templates still deforms. The analytical replacement
covers only the connecting strip. The values on the polygons are
interpreted as data on the corresponding circles, interpolated in
physical angle. This is a geometric approximation. For linear materials
the harness also writes a temporary native-double `.p1` file containing
node coordinates, potentials, connectivity, permeability and strip
ownership. It is a local experiment input, with no new user file format.

1. **Prescribed trace diagnostic.** Evaluate the mapping on the
   unchanged trace potentials using linear and periodic cubic interpolation
   and three contours. This detects recovery errors but retains the
   original field's dependence on pairing.
2. **Coupled correction.** Let $B$ be the linear stiffness of the two
   bodies including their collars, $K$ the connecting air strip, $u$
   the converged field and $S$ the new Fourier interface. Reconstruct
   the scalar P1 matrices divided by $L\nu_0$. Remove the old strip
   interior degrees of freedom. On retained nodes solve

   $$(B+S)\,\delta=(Ku)_{ret}-S u_{ret}.$$

   The original permanent magnet and fixed-current sources cancel.
   The correction is zero on the prescribed shaft. It changes both
   body fields and both trace values. It uses the same solved load
   and hence is not an independent redraw. Check the old strip interior
   residual, the correction residual and equality of spectral energy
   and quadratic form. Use the inverse of the original full matrix,
   restricted to retained nodes, as an SPD preconditioner via a sparse
   factorization. This deliberately expensive preconditioner tests
   equivalence. It gives no production speed estimate. The test is
   specific to these linear DC bodies and their zero shaft condition.
