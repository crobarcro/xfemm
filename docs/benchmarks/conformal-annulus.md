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

### Work with moving collars

In this geometry the physical shaft offset is $d_s$. Reference nodes
$X$ move to $X+w(X)d_s$ with the same ramp $w$ used in the C++
experiment. Invert the ramp in each retained collar to obtain $X$.
For a virtual translation, the trace-centre difference changes by
$(b-a)/(r_2-r_1)$ times the translation. The annulus contribution
to virtual work is its stress force times that fraction. For a virtual
spin, rotate only the inner reference coordinates. The annulus
contribution is its torque about the **inner trace centre**. Add
minus the partial derivative of the body stiffness energy at fixed
corrected nodal values. The script uses centred perturbations of
0.1 µm and 1 µrad. The sources are invariant in material coordinates
for this particular radial magnet law and fixed coil currents.
The direct stress comparison is about the **shaft**, so it includes
the moment arm from that shaft to the inner trace centre. These two
calculations share the harmonic extension. Their difference measures
discretisation of the retained bodies and the projection. A separate
test differences the total corrected coenergy of the two fully solved
switch poses at unchanged currents.

## Reproduction

Use the [extended build and environment](annular-sweep.md#reproduction).
Run the following from the repository root with NumPy and SciPy installed.
Keep the trace and body files together. Binary inputs are temporary and
depend on local double representation. Use the same build to produce all
four cases.

```bash
mkdir -p runs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 XFEMM_SOLVER_BACKEND=petsc
export PETSC_OPTIONS='-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000'
base=mfemm/testing/radial_machine/data/radial_machine
export_annular_trace() {
    cfemm/bin/native_machine_g5_5_test "${base}_tiled.json" --annular-sweep \
      "${base}_sliding_full.fem" "$2" "$3" "$4" "$5" "$5" "runs/trace-$1.csv"
}
export_annular_trace minus cold 3 2.74999 45
export_annular_trace plus cold 3 2.75001 45
export_annular_trace coarse cold 3 0 95
export_annular_trace fine fine-warm 5 0 95
python3 docs/benchmarks/conformal_annulus.py runs/trace-{minus,plus,coarse,fine}.csv \
  --out runs/conformal-annulus.csv
python3 docs/benchmarks/modal_correction.py runs/trace-{minus,plus,coarse,fine}.csv \
  --out runs/modal-correction.csv
```

Running the first Python command with no trace inputs still runs the
analytical controls. The second command checks the circular limit
before the coupled corrections. Use a single process per calculation.
The Python factorization and quadrature are reference implementations.

## Crossing the angular switch

At 45% offset the two poses straddle 2.75°. Signed values at the finest
quadrature level follow. Both redraws are exactly at 2.75°. Their angle
differs from either strip pose by 0.00001°. The purpose of the two close
strip poses is to resolve a possible numerical jump.

| Field and recovery | Fx N | Fy N | Shaft Nm |
|---|---:|---:|---:|
| Old strip, weighted stress before | 855.456 | −2.609 | −1.882693 |
| Old strip, weighted stress after | 857.431 | +4.748 | −0.447130 |
| Old field, P1 trace stress before | 861.853 | −2.269 | −1.552316 |
| Old field, P1 trace stress after | 861.928 | +3.384 | −0.801846 |
| Coupled P1 projection before | 864.064 | +0.852 | −1.125109 |
| Coupled P1 projection after | 864.064 | +0.852 | −1.125096 |
| Independent coarse redraw | 867.841 | +0.207 | −1.061953 |
| Independent refined redraw | 867.881 | +0.017 | −1.017852 |

The change in shaft moment falls from 1.436 Nm to 0.0000133 Nm.
The mapped solution still misses the refined moment by 0.107 Nm and
Fy by 0.834 N. This is substantial for a small signal. Cubic interpolation
of the old trace data alone leaves a 0.789 Nm jump. The [fixed-trace
measurements](conformal-annulus.csv) separate interpolation, contour
and sample count. Only changing the coupled equations addresses the
source of the step.

At 16,384, 65,536 and 262,144 samples the independent differences
of **total** corrected coenergy across the switch divided by the
3.49066e−7 rad step give −1.11651, −1.12421 and −1.12667 Nm. The small
denominator magnifies both quadrature and linear solve errors. The
finest value differs from the average stress moment by 0.00157 Nm.
The fixed-field derivative with both collars gives −1.12499 and
−1.12497 Nm. The same check gives Fx = 849.10 N and Fy = 0.051 N
before the switch. The differences from (864.06, 0.852) N by
stress are substantial. The retained air still deforms under
translation, whereas only the inner collar changes during spin.

Across the four prescribed P1 traces at 262,144 samples the largest
change between any checked internal contour and the 75% contour was
below 3e−11 N and 1e−12 Nm. Between 65,536 and 262,144 samples the
mid-contour changes were below 0.0014 N and 0.000015 Nm. Increasing
angular quadrature further cannot fix a poor input field. The
recorded experiments used NumPy 2.5.5 and SciPy 1.18.1.

## At 95% displacement

All entries below use the same linear material law and currents as
the stationary study. The two redraws independently remesh the full
physical gap. The other rows share the two original body meshes at
each resolution. The [coupled results](modal-correction.csv) include
all quadrature levels and timing breakdowns.

| Method | Coarse Fx N | Refined Fx N | Refined Fy N | Refined shaft Nm |
|---|---:|---:|---:|---:|
| Conforming strip, weighted stress | 1764.61 | 1959.23 | +1.0749 | +0.05224 |
| Original P1 traces, harmonic stress | 1854.66 | 1971.67 | −0.0332 | −0.00335 |
| Corrected field, harmonic stress | 1852.96 | 1974.68 | +0.0624 | +0.00251 |
| Corrected field, work with retained collars | 1796.67 | 1952.06 | −0.2902 | +0.00288 |
| Independent redraw, weighted stress | 1969.64 | 1980.73 | −0.2205 | −0.00647 |

The refined harmonic stress agrees with the independent Fx to 0.31%.
The 22.61 N difference between work and stress on that *same* mapped
field is larger than the 6.05 N difference from the independent result.
The corresponding coarse work and stress differ by 56.29 N. This
experiment cannot certify a sub-percent load or the sign of the small
components. In particular, retaining deformable collars means this
calculation still needs acceptable body meshes. A layout that brings
the two traces closer to the solids could reduce that dependency.
Check local clearance and trace resolution before adopting one.

### Computational limits

The old linear fields have 103,902 and 318,792 nodes. Removing the old
strip interiors eliminates 1,440 and 11,520 unknowns. Excluding 360
fixed nodes gives correction systems of size 102,102 and 306,912 with
1,440 and 5,760 boundary unknowns respectively. The two switch cases
took 13 CG iterations each. At 95% the counts were 19 and 16. All
relative correction residuals were below 5.3e−11. These counts rely on
a fresh, factored **original** strip problem at each pose.

The script explicitly selects SuperLU COLAMD for the reference
preconditioner. The four cases, each with three quadrature levels, ran
in 82.47 s with 1,123 MiB peak RSS after export. These costs exclude
generating and solving the four original fields. The refined factor
contains 28,097,644 stored L and U entries. A separate SuiteSparse AMD
ordering check of the same system gave 15,778,966 entries and the same
finest Fx to 1e−8 N. Initial SuperLU minimum-degree runs on the symmetric
pattern were stopped after 30 and 45 minutes without a refined answer.
Do not use those incomplete trials to estimate a speedup.

The next useful test is to move the mapped term into the residual
directly and precondition with reusable body blocks. Use independent
nonmatching trace meshes, covering fractional rotations and wrap,
a true external-rotor reference and steel data valid through every
Newton update. Check work and stress as both body and trace resolution
increase. Until then retain the conforming option at a fixed angle and
the conventional redraw as a fallback chosen by the caller. The circular
analytical solution cannot cover arbitrary boundaries or sources
within the removed annulus.
