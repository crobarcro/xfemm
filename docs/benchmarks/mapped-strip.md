# K5 investigation — a conforming mapped strip

[Analytical control](mapped_strip.py) · [raw values](mapped_strip.csv) ·
[full machine](annular-sweep.md) · [continuous interface experiment](conformal-annulus.md) · [session API](../annular-motion.md)

## Why investigate a different connection?

The original 2 mm gap has two sliding traces 0.6667 mm apart. Even a
zero-width sliding surface at the inner trace limits the rotor to an
offset of one third of the gap. Moving the traces outwards can postpone
the obstruction. For an inner rotor of radius $a$, stator bore $b$,
offset magnitude $d$, and fixed centred traces $r_1,r_2$ the three
independent margins are

$$r_1-a-d,\qquad r_2-r_1,\qquad b-r_2.$$

At 95% eccentricity their sum is only 100 µm. A fixed circular sliding
element has to resolve this narrow annulus over the *whole* circumference.
Making its width vanish also makes the inverse radial length in the
stiffness singular. Check the physical clearance, the trace margins and
the actual element quality separately. Exchange the roles for an external
rotor. A displaced centre or varying width inserted into the existing
circular AGE coefficients would lose metric terms and would invalidate
the harmonic stress integral.

## Weak form and weights

Use a strip of ordinary air between the two available traces. The
reference angular coordinate is periodic over a full turn. Take
$u\in[0,1]$ radially. With $e(t)=(\cos t,\sin t)$ a simple continuous
map of an eccentric annulus is

$$F(u,t)=(1-u)[C+a e(t)]+u b e(t).$$

The two columns of the Jacobian are $(b-a)e-C$ and
$[(1-u)a+ub]e_{\perp}$. Its determinant is
$[(1-u)a+ub](b-a-C\cdot e)$. Thus $\lVert C\rVert<b-a$ suffices
for this smooth map. A monotone radial grading $u=f(v)$ adds the factor
$f'(v)$ and changes the radial derivative. The determinant of the discrete
map must still be checked. Slender triangles can fail well before contact.

For axial vector potential $A$, test functions vanishing on the Dirichlet boundary with prescribed
values lifted, physical stack depth $L$ and scalar reluctivity $\nu_0$
in current-free air, change variables in the magnetic energy. With
$J=\partial F/\partial(u,t)$ the strip contribution is

$$K_{ij}=L\int \nu_0\,(\nabla_q N_i)^T
          J^{-1}J^{-T}\nabla_q N_j\,\det J\,dq,\qquad
  W=\tfrac12 A^T K A.$$

Only positive maps are admitted. The off-diagonal terms are essential
under shear. At $C=0$ the radial and angular weights reduce to
$r/(b-a)$ and $(b-a)/r$. Adjacent elements share potential values
at each welded node. Assembly adds both natural flux terms to the same
test equation. This enforces weak flux balance without an extra symmetry
condition, multiplier or duplicated trace load.

The implemented **conforming** case uses a piecewise affine map. Connect
the inner trace to the nearest angular pitch of the outer trace and
interpolate in layers. Split each cell, alternating the diagonal by
column. Rotate from the stored reference transforms before interpolation.
Apply the prescribed Cartesian collar displacement to each reference
node, including nodes in air outside the connecting strip. Every triangle
has its own constant Jacobian $J_T=[x_1-x_0,x_2-x_0]$ from the unit right
triangle. Use weight $L\det J_T/2$ exactly once. Ordinary planar assembly
already integrates that form exactly. All coordinates in that expression
are physical. The reference triangle is only a change of variables.
This is why the ordinary P1 solver, circuit integrals and stress mask can
be used without a second custom stiffness implementation.

The same-pitch case preserves node correspondence. Rebuilding the strip
at another angle can change which trace nodes share a cell. This prevents
rotation from shearing the strip through whole turns, but leaves a
discrete switching error at half-pitch. No smooth derivative or numerical
factor reuse is asserted across that switch. Equal trace counts and
piecewise linear interpolation are real restrictions. A general sliding
formulation for nonmatching traces remains open.

## Load recovery and independent checks

Recover $B=(A_y,-A_x)$ in the physical coordinates. In air the Maxwell
tensor is $T=\nu_0(BB^T-|B|^2 I/2)$. For a virtual velocity $V$ equal
to unit body translation on the moving side and zero on the fixed side,
the discrete air contribution to the energy derivative is
$L\int T:\nabla V\,dS$. This follows from differentiating both the
determinant and the inverse transpose in the weak form. The force is
its negative for the fixed-potential analytical problem. For the
machine, stationarity of the fixed-current magnetic functional cancels
the implicit field derivative. With rigid solids, transported sources
and unchanged areas, the same negative metric derivative yields the
coenergy derivative. A deforming winding, strain-dependent material or
world-fixed magnet law would require extra terms. Do not reuse that
shortcut for them.

The standalone code contracts the tensor with the actual nodal map
derivative. For rotation about the moving centre its velocity at each
inner point is the 90° turn of the original radius vector at that pose,
tapered through the strip. The machine benchmark independently forms
the scalar nodal translation weight $w$ by solving
$|x-wC|=r_{outer}-w(r_{outer}-r_{inner})$ in the collar. It uses
$-L\int T\nabla w$ for Cartesian virtual work. Compare this with central
differences of solved coenergy and with the **different** weighting field
from FPProc block integrals 18, 19 and 22. In SI units
$M_C=M_O-C_xF_y+C_yF_x$. Do not apply a circular harmonic gap formula
to the mapped field.

## Analytical results

Run `OPENBLAS_NUM_THREADS=1 python3 docs/benchmarks/mapped_strip.py`.
NumPy and SciPy suffice. The program generates a separate triangulation,
assembles the weak form and solves the sparse Dirichlet problem. Lengths
are scaled by the nominal gap, with $a=28.25$, $b=29.25$ and $L\nu_0=1$.
The exact solution for potential one inside and zero outside follows by
mapping the two circles to constant bipolar coordinates. Their coordinate
separation is $\alpha=\operatorname{acosh}[(a^2+b^2-d^2)/(2ab)]$.
The conformal metric cancels in the Dirichlet integral, giving
$W=\pi/\alpha$ and $F_d=-\pi d/(ab\sinh\alpha\,\alpha^2)$. The sign
is specific to these fixed boundary data. The offset direction is
$(0.8,-0.6)$. This test exercises both Cartesian components.

For rotation prescribe $\cos(t-\phi)$ on the inner circle and $\cos t$
on the outer one. Separation into the first harmonic in log radius gives
$W=\pi(\cosh h-\cos\phi)/\sinh h$ and
$M=-\pi\sin\phi/\sinh h$ with $h=\log(b/a)$. Use $\phi=17.13°$.
The script also verifies both components and torque by differences at
two step sizes with simultaneous oblique offset and rotation. No finite
difference crosses a pairing change.

At 95% eccentricity the exact signed force is −2817.971397. With uniform
layers, 720 columns and 8 layers give −2818.794941 and 1,440 columns
with 16 layers give −2818.177246, a 0.0073% error. Grading the radial
fraction as $v^{1.5}$ gives −2818.177815 at the same finest resolution.
It offers no useful advantage for this control. The finest harmonic
moment is −26.5950794 against −26.5951054. The CSV includes the circular
limit, 45% and 90% controls, transverse components, both gradings and
all four refinements. These analytical values are dimensionless. They
do not resolve slotting, magnet edges, steel saturation or WST noise.

## Next design decision

For stationary pull, retain the complete conforming mesh while the
observables converge. For a rotating nonmatching interface, a candidate
is a periodic mortar projection of each moving trace onto strip test
functions. Integrate products over each *intersection* of physical
trace segments with the correct arc-length factor. Couple by the transpose
of that projection for work consistency, reproduce constants and test
normal flux balance. Differentiating forces then requires derivatives
of both projection and stiffness. Compare a full rotation through
multiple pitch switches against independent harmonic, redraw and
fixed-current work controls before offering that formulation.

Local gap remeshing is another option. Keep both body meshes and boundary
nodes, retriangulate only the intervening air with a clearance-dependent
tangential size and invalidate ordering, symbolic factors and nodal seeds
whenever correspondence changes. Fixed boundary sampling still limits
tangential resolution. It cannot repair a badly resolved magnet edge.
Measure force jumps at connectivity changes before using it in dynamics.
No automatic remeshing fallback is installed.
