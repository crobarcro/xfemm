# Coupling XFEMM to time-domain circuit solvers

**Proposed design** · [Tracking issue #178](https://github.com/crobarcro/xfemm/issues/178) · [Implementation milestones](#delivery)

Keep the circuit, converter, control law and mechanical load fixed while changing the electromagnetic model. Start a design sweep with the existing rapid RNFoundry model. Use direct nonlinear finite element analysis (FEA) to check selected operating points, loaded waveforms and forces. Both routes must agree on terminal orientation, machine extent, time history and power accounting before differences in fidelity are meaningful.

The first end-to-end demonstration is a prescribed-speed permanent-magnet machine connected to a switched resistive load. Compare open-circuit EMF harmonics, then loaded phase currents, torque ripple and energy balance. Repeat one rejected step and one position with eccentricity. Save the traces so every simulator integration has an independent target.

## Model choices

| Provider | Evaluation at a trial point | Main use and limitations |
|---|---|---|
| RNFoundry rapid | Interpolate the zero-current linkage waveform and add a fixed winding inductance matrix | Fast sweeps with spatial EMF harmonics. No current-dependent change to the stored magnet waveform. |
| Nonlinear map | Interpolate a precomputed current and position surface | Fast repeated runs within a validated envelope. Cost grows with independent currents, pose and temperature dimensions. |
| Direct XFEMM | Solve nonlinear magnetostatics at the trial currents and geometry, then return linkage, loads and sensitivities | Captures armature reaction, saturation and cross-saturation within the model. No dynamic eddy-current history. |
| Transient field | Integrate conducting-region field equations with persistent history | Later extension for diffusion and switching losses. Requires step-aware sensitivities and rollback. |

**Scope.** M1–M7 use real magnetostatic field evaluations inside time integration. A 50 Hz electrical waveform does not require a 50 Hz phasor solve. [Harmonic session support (#177)](https://github.com/crobarcro/xfemm/issues/177) will be useful for impedance comparisons. [Previous-field import (#176)](https://github.com/crobarcro/xfemm/pull/176) addresses a separate file-based bias workflow. The time-stepped element should work without either feature or any intermediate answer files.

### Preserve the rapid model

With passive terminal signs, the approximation is

$$
\lambda(i,\theta)=\lambda_0(\theta)+L_0 i,\qquad
v=R i+L_0\dot i+\omega\,\partial_\theta\lambda_0 .
$$

RNFoundry builds $\lambda_0$ at **zero current**. Its derivative contains the motion-induced voltage harmonics. Using a separate fixed $L_0$ here is consistent. Keep that data-generation path and its existing generator EMF sign at the RNFoundry boundary. Convert to passive signs once. Preserve the original interpolation, phase offsets, coil/branch scaling and periodic wrap. Test both rotation directions and derivative continuity at the seam.

For the common interface, the rapid provider returns **total** linkage, including $L_0 i$. A host differentiating this total must exclude that same $L_0$ from its external circuit. Likewise the FEA provider already includes all winding flux represented by its geometry. A separately specified end-turn or external inductance is legitimate only for contributions absent from the provider. Record ownership of copper resistance, leakage, load and converter losses explicitly. Compare fixed-$L$ and full FEA under load to quantify the approximation, not to force waveform agreement.

Use the [RNFoundry machine tools](https://github.com/crobarcro/rnfoundry/tree/cb1bb3e362bcb7f044bd5990b1cfc7861d8666d1/common/electrical/matlab-octave/permanent_magnet_machines_tools) as the integration boundary. Review `common/circuitprops_AM.m` for phase and load terms, `common/odesim/machinefeaodesim_AM.m` for direct field calls and `rotary_machines/common/odesim/feaprescribedmotodetorquefcn_ROTARY.m` for numerical linkage differentiation. Trace the selected path and winding normalisation before connecting it. Keep legacy callers working.

### Nonlinear maps

Sample converged current-driven solutions on a grid of independent currents and mechanical angle. Include the slotting period if EMF harmonics matter. Store units, winding basis, temperature, symmetry transformations, mesh/model hash and bounds. Hold out points near saturation and period boundaries. Prefer a smooth scalar co-energy surface whose derivatives give linkage, torque and the differential inductance. Include the zero-current position-dependent co-energy to retain cogging torque. If only measured linkage is available, identify torque separately and report the consistency error.

Start M1 with an analytical surface fixture. Build production maps from M4 reference runs. Reject extrapolation by default and allow an explicit switch to direct FEA at an accepted state. Recompute consistent initial linkage and report any discontinuity. If using rotating $dq$ coordinates, declare the power convention and include derivatives of the angle-dependent transformations. The first implementation uses a fixed phase basis.

## Port contract

Use a host-independent C++ interface with one owned instance per device. Bind the same contract to Python and MATLAB/Octave. Put each vendor integration behind a separate optional build target. Keep simulator headers, licences, time integrators and runtime libraries out of the core solver.

| Quantity | Convention |
|---|---|
| $v,i$ | V and A, voltage from marked to unmarked terminal, current entering the marked terminal, instantaneous SI values |
| $\lambda,L_d$ | Wb-turn and H, full independent-port linkage and its derivative at fixed position and temperature. Matrix rows are response ports and columns are perturbed ports. |
| $q,\dot q$ | Mechanical radians and rad/s, metres and m/s for translation. State frame, positive axis and angle origin. Convert to AGE degrees at the XFEMM boundary. |
| $\tau,F$ | N m and N delivered by the field to the named body. Positive mechanical output is $Q^T\dot q$, where $Q$ collects torque and forces. |
| $t,h,T$ | Evaluation time and step size in seconds, temperature in K with an explicit material conversion. Steady providers need no integration coefficients. |
| $W,W',P$ | Magnetic energy and co-energy in J, named losses in W. Distinguish unsupported quantities from physical zero. |

Define immutable port IDs and directions from the user winding circuits. Solver-expanded series subcircuits are internal. Preserve turns, parallel paths, polarity, stack depth, periodic-sector multiplicity and conductor grouping exactly once. A sector may be multiplied only for valid excitation symmetry. Check unbalanced drives against a full annulus. Expose a model manifest containing these choices and the terminal-to-winding transformation.

For a fixed independent current basis $i_w=S i$, return $\lambda=S^T\lambda_w$ and $L_d=S^T L_w S$. This preserves power when $v=S^Tv_w$. For a floating star one choice has rows $(1,0),(0,1),(-1,-1)$. Represent neutral connections and delta loops explicitly where they add degrees of freedom. Never invert a redundant phase matrix to impose a wiring constraint.

### Proposed interface and ownership

The names below illustrate behaviour. Existing entry points remain compatible.

~~~cpp
auto element = makeElement(model, windingBasis, providerOptions);
auto saved = element.checkpoint();
auto trial = element.evaluate({time, currents, pose, velocity, temperatures},
                              Request::Linkage | Request::Loads);
auto linear = element.linearize(trial.id, Request::DifferentialInductance);
auto dLambda = linear.apply(deltaCurrent);
// Only after the host accepts this exact trial
element.accept(trial.id);
// If the host rolls back an accepted communication interval
element.restore(saved);
~~~

- Advertise available outputs, derivative directions, geometry modes, constraints, state serialization and rollback capabilities at creation. Return a status, diagnostics, residual and trial token for each evaluation. Never silently substitute approximate derivatives or zero forces.
- Permit multiple evaluations at identical time with different currents or positions. A trial is based on the last accepted state. Rejecting it must leave accepted history intact. Accept only the current converged token once. Reject another instance's token or a token invalidated by changed inputs or geometry.
- Checkpoints contain physical state, accepted linkage, time, model and basis identity, and versioned constitutive history. The host owns integration history for its network. An adapter supporting rollback must restore both sides consistently. Numerical seeds, factorizations and cached outputs are disposable. Rebuild them after restoration when their validity is uncertain.
- Return recoverable failure for non-convergence or a rejected pose so the host can shorten a step. Invalid topology, units or unsupported physics require a configuration error. Never commit a failed iterate. Test two instances in parallel without shared mutable state.
- For external binaries provide opaque C handles, a versioned capability query, caller-sized arrays with explicit strides and lifetime, exception translation and a destruction function. Keep persistent solver storage in the instance. Evaluate the need for a separate worker process where host threading, crash isolation or licensing requires it.

### Implementation boundaries in this repository

| Existing component | Proposed work |
|---|---|
| [AnalysisSession](../cfemm/fsolver/AnalysisSession.h) and [session semantics](../cfemm/fsolver/ANALYSIS_SESSION.md) | Wrap batched parameter updates, `solve`, `validateTrial` and `acceptSolution`. Extend accepted state for reproducible restoration. A time setter alone does not advance history. |
| [FSolverAnalysisBackend](../cfemm/fsolver/FSolverAnalysisBackend.cpp) | Retain the converged operating point and expose a validated sensitivity solve. Start with prescribed currents. A declared constraint type alone does not implement network coupling. |
| [FPProc](../cfemm/fpproc/InMemorySolution.cpp) and [native outputs](../cfemm/fpproc/NativeMachineOutputs.h) | Use the original-circuit linkage extraction. The current `CircuitPortResult::fluxLinkage` and real equivalent are placeholders. Cross-check before using any replacement. Put orchestration above both solver and post-processor to avoid a cyclic library dependency. |
| [Python](../python/src/bindings.cpp) and [MATLAB/Octave](../mfemm) | Preserve current shapes and conventions at legacy boundaries. Add typed multiport results, explicit trial control and a small shared fixture. |
| [Circuit validation](circuit-verification.md) | Reuse phase identity, signs, loaded machine and full-ring checks. Add transient traces and per-step residual checks. |

## Field and circuit equations

For a differentiable magnetostatic model at fixed temperature,

$$
v=R_w i+\frac{d\lambda(i,q)}{dt}
  =R_w i+L_d\dot i+G\dot q,\quad
L_d=\left.\frac{\partial\lambda}{\partial i}\right|_q,\quad
G=\left.\frac{\partial\lambda}{\partial q}\right|_i .
$$

When using **total-linkage differences**, motion is already present. Do not add a second speed voltage. In a split formulation add $G\dot q$ and include any other changing parameters, such as temperature, consistently. A moving permanent magnet can induce voltage at zero winding current.

### Linearise the current operating point

Let the field residual be $f(a,i,q)=0$ in free magnetic degrees of freedom $a$. At the converged trial, form $K_t=f_a$ and solve

$$
K_t X=-f_i,\qquad L_d=\lambda_i+\lambda_a X .
$$

For reciprocal, consistently scaled windings with $f=g(a,q)-C i$ and $\lambda=C^T a$, this reduces to $K_t X=C$ and $L_d=C^T X$. Verify scaling in planar and axisymmetric coordinates against the physical port extraction. Include direct linkage terms, prescribed boundary derivatives, periodic constraints, gauge removal and eliminated degrees of freedom in the general case. Recover eliminated responses when using condensation.

1. Converge the full nonlinear field for the trial. Reassemble or verify the **consistent** tangent at the final field. A secant operator, lagged preconditioner or matrix from the penultimate Newton step is insufficient.
2. Use differential reluctivity along the local bias and the appropriate transverse response. For isotropic $H(B)$ these are $dH/dB$ and $H/B$ respectively. Use the zero-field limit at the origin. Frozen permeability generally gives the wrong current sensitivity in saturation.
3. Build one right-hand side per independent winding or a weighted right-hand side for a requested direction. Factor once where supported, or reuse a suitable preconditioner with a residual check on every solve. Expose matrix actions for large devices. Return the full unsymmetrised matrix for diagnostics.
4. Validate fixed-position current perturbations by fully re-solving from the same accepted state. Start with centred position differences for $G$, torque derivatives and force derivatives. Hold currents fixed, keep the same mechanical frame, recompute the equilibrium at both poses and restore the unperturbed trial. Introduce analytic geometry derivatives only after parity.
5. Key the linearisation by model, material state, mesh identity, geometry, constraints, winding basis and converged field. Include step coefficients and physical history for transient fields. Count numeric rebuilds, symbolic reuses, differential right-hand sides, iterations and residuals.

For conservative fields $Q=\partial W'/\partial q$ at fixed currents and $G=(\partial Q/\partial i)^T$. Use co-energy differences, reciprocity and this cross-derivative identity as independent checks. Apply them only to compatible conservative models with the same force and energy conventions.

### Mesh distortion and motion

Follow the [distortion design](instanced-mesh-distortion.md), [mesh identities](instanced-mesh-identities.md) and [reuse rules](instanced-mesh-condensation.md). Track the physical operating point separately from a numerical warm start.

| Change | Allowed reuse | Required action |
|---|---|---|
| Renumbering of the same mesh | Known permutation or a verified unique position match | Permute field vectors and constraints consistently. Reject ambiguous mappings. |
| Concentric sliding air-gap element (AGE) | Unchanged volume geometry and eligible linear blocks | Refresh interface coupling, solve equilibrium and validate the tangent for this position. |
| Fixed eccentricity or manufacturing distortion | Validated mesh at this pose | Establish the bias on the distorted geometry. |
| Changing eccentricity or a deforming air collar | Connectivity and ordering when permitted by mesh identities | Check triangle quality, overlaps and interface constraints. Recompute geometry terms and solve a new bias. |
| Remeshing or moving conducting regions | Only an explicitly validated transfer | Project history in appropriate material/spatial frames and verify flux and energy. Otherwise reject the step. |

A node retaining its index during deformation does not preserve its magnetic bias. Conversely, two meshes with the same coordinate set may differ in connectivity, labels or motion state. Validate these before reusing a tangent. The import in #176 requires unique matching positions. Native instanced analysis currently restricts previous-file solves. The proposed direct sensitivity API operates on the live converged field and avoids this dependency. A failed geometry update must leave the last accepted pose and history usable.

## Reference integration and adapters

### Voltage-driven network

For a winding with incidence matrix $D$, node voltages $e$, positive branch currents $i$ and step $h$, stamp $D i$ in the outgoing-current KCL rows and $v=D^T e$ in the winding rows. Backward Euler gives the residual

$$
r_w=R_w i_{n+1}+
\frac{\lambda(i_{n+1},q_{n+1})-\lambda_n}{h}-D^T e_{n+1}.
$$

At fixed pose and resistance the winding blocks are $R_w+L_d/h$ and $-D^T$. Include $G/h$ for simultaneously solved motion and the load derivatives in the mechanical residual. External series elements belong to their own stamps. For a general integration formula the host supplies the leading derivative weight $\alpha_0$ and accepted history term $b$. Use $\alpha_0\lambda+b$ and $\alpha_0 L_d$. Confirm the convention for multistep or trapezoidal history with each host. A simulator providing the integrator must not receive an additional hidden backward Euler step.

~~~text
initialise a consistent network and field, store accepted linkage
for each proposed step, cut it at known events
    save the accepted network, mechanical and element state
    predict unknowns
    for each damped Newton iteration
        evaluate the nonlinear field at the current candidate
        assemble KCL, winding and mechanical residuals
        if scaled residual and update tests pass, retain this candidate
        otherwise obtain the matching tangent and solve the correction
    if convergence, event and local error tests all pass
        commit the exact accepted candidate and sample outputs once
    otherwise restore the checkpoint, reduce the step and retry
~~~

At initialisation solve the operating point or a specified consistent initial-current problem and store $\lambda_0$. At a switching event use consistent left and right states, preserve physical flux continuity in the absence of a voltage impulse and restart history as required by the integrator. Scale current, voltage and mechanical rows independently, use absolute floors near zero, and bound iterations and retries. A singular ideal network should report its offending constraints. Do not hide singularities behind invented winding leakage.

### Alternative coupling modes

| Mode | Best fit | Implementation and failure modes |
|---|---|---|
| Native implicit element | Host exposes Newton assembly and accepted history | Stamp the residual above, including mutual terms. Provide a small resistor and constant-inductor oracle before the FEA provider. |
| Flux state | Host integrates continuous states and supplies voltage | Integrate $\dot\lambda=v-R_w i$. Solve $\lambda(i,q)=\lambda_{\rm target}$ with $L_d$ and a safeguarded Newton iteration. Use independent coordinates and check local invertibility. |
| Controlled sources | Host exposes signals but lacks device stamps | Return an EMF and differential response or use a flux-state block. Check algebraic loops and direct feedthrough. A sample delay changes the model and requires convergence evidence. |
| Co-simulation | Host owns an independent solver or process boundary | Negotiate communication steps, hold/interpolate inputs explicitly, iterate interface residuals if both sides can roll back, split at events and monitor interface energy error. |

Select the strongest route each host can demonstrate. Avoid feeding a time derivative estimated from arbitrary callback order into the circuit. Cache repeated evaluations only for entirely identical inputs, state revisions and request sets.

### Simulator investigations

These are proposed routes. Record the exact product release, SDK, licence and supported callback semantics before committing to a route.

- **Gnucap and ngspice.** Prototype a Gnucap C++ device and investigate an ngspice native device or XSPICE code model. Compare branch unknowns, access to multistep weights, Jacobian stamps, repeated loads, rejection and breakpoint callbacks. Choose one primary implementation in M5. A shared-library process API alone does not establish native matrix access.
- **Simulink.** Start with a C++ S-function for the flux-state or current-driven interface. Separate output and derivative evaluations from committed updates. Verify minor steps, zero crossings, direct feedthrough and saved simulation state.
- **Simscape Electrical.** Investigate a conserving-port component with an external evaluation boundary. Verify whether the selected release permits the required calls during residual evaluation and whether stateful code is safe. If necessary use a separately identified controlled-source bridge and quantify its limitations.
- **PLECS.** Test the supported C-Script or external library route for the selected product and version. Exercise simultaneous switch events, repeated evaluations, timestep changes and branch orientation. Distinguish standalone and blockset environments where relevant.
- **FMI 3.0.** For Model Exchange the importer owns integration. Expose flux states, derivatives, event indicators and directional derivatives where supported. For Co-Simulation the FMU advances to communication points using its own solver. Document variable causality and dependencies, serializable state, event mode, early return, resource paths and process/thread isolation. Declare only implemented capabilities.

### Beyond magnetostatics

In M8 introduce a conducting field residual, for example $M_\sigma(a_{n+1}-a_n)/h+g(a_{n+1},q)-C i_{n+1}=0$ for a stationary conductor with constant mass matrix. The sensitivity operator now includes $M_\sigma/h$. If conductivity, material frames or geometry change, derive the additional terms and transport law before enabling those cases. Define the split between impressed winding current, resolved conduction and lumped resistance. Persist all field history through retries. Hysteresis and irreversible magnet changes require additional constitutive state and independent checks.

## Verification and release evidence

Use independent oracles before testing a complete machine. The following are **proposed initial gates** for deterministic double-precision fixtures. They are targets, not measured XFEMM performance. Freeze the model, scales, tolerances and reference provenance before comparing hosts. Any change to a gate needs a convergence study and review.

| Test | Procedure | Initial acceptance gate |
|---|---|---|
| RL sign and history | $R=2$ Ω, $L=10$ mH, 10 V step, zero initial current, $h=1$ ms. Check $i_{n+1}=(L i_n+h V)/(L+h R)$. | First step 0.8333333333 A. Relative discrete error below $10^{-9}$ on the analytical provider. At 5 ms, step halving from 0.25 ms to 0.125 ms to 0.0625 ms gives error ratios between 1.8 and 2.2 against $5(1-e^{-200t})$. |
| Nonlinear one-port | Use $\lambda=L_\ell i+\lambda_s\tanh(i/I_s)$ with positive constants. Differentiate analytically at zero, knee and saturation. | Differential error below $10^{-6}$ on the analytical provider. Inverting linkage recovers the input within $10^{-8}$ of rated current. |
| Transformer and constrained phases | Use a positive-definite two-winding matrix with signed mutual terms, then reverse one winding. For a floating star compare the reduced and constrained formulations. | Port power and signed linkage agree to $10^{-8}$ of their scales on the analytical fixture. No zero-sequence drift. |
| FEA tangent | Compare $L_d u$ with centred differences of converged linkage at fixed geometry. Sweep perturbations from $10^{-2}$ to $10^{-6}$ of rated current. Check coordinate and mixed directions. | At least two consecutive step sizes below $10^{-3}$ scaled error on smooth fixtures. Relative antisymmetry below $10^{-5}$ for conservative problems. Report absolute errors near zero and one-sided results at material knots. |
| Motion and force | Prescribe both rotation signs. Compare $G$ with position differences and torque with co-energy differences at fixed currents. Include the [eccentric machine](benchmarks/eccentric-machine.md). | Under 1% of the agreed torque and voltage scales on the refined smooth fixture. Verify sector scaling and document spatial convergence separately. |
| Network and adapters | Compare analytic Jacobian actions with differences of the complete discrete residual, then replay a switched load at common output times. | Scaled residual derivative error below $10^{-5}$ for analytical models and $2\times10^{-3}$ for FEA. For matched physics, RMS current and torque trace differences below 1% of rated values after refinement. Record peak errors at events. |
| State integrity | Force rejection after changing both current and pose. Restore and replay a smaller step with and without a warm seed. | No accepted-state change after rejection. Replay agrees within ten times the configured nonlinear tolerance in scaled variables. |
| Conducting field | Compare a nonmagnetic conducting slab with a one-dimensional analytical solution, resolving the skin depth and period. | On the two finest resolutions agree within 2% in integrated loss and 2° in phase. Show convergence to the zero-conductivity case. |

For a vector comparison use $\|x-x_{\rm ref}\|_2/\max(\|x_{\rm ref}\|_2,10^{-6}x_{\rm rated})$ and publish the dimensional error too. Use a declared nonzero rated scale per quantity. Check small mutual terms separately. Distinguish circuit integration refinement from FEA mesh refinement by holding the other fixed.

Measure energy over an accepted interval with compatible signs and consistent quadrature,

$$
\epsilon_E=\int (v^T i-i^T R_w i-P_{\rm other}-Q^T\dot q)\,dt-\Delta W .
$$

Use $W$ for stored field energy and $W'$ for fixed-current force checks. Integrate at the same terminals as the loss ledger, account for all modelled storage and exclude the external load from device losses. For a nonlinear inductor do not substitute $\tfrac12 i^T L_d i$ for stored energy. Normalise by the larger of absolute through-energy and a declared energy floor. Require the imbalance to decrease under refinement and reach below 1% on the smooth reference. Report numerical damping from backward Euler. For switching, split quadrature at events and report exchange error separately from field error.

For harmonic comparisons sample an integer number of mechanical periods on a common angle grid. Report fundamental amplitude and phase, selected spatial harmonics, THD, RMS current, mean torque and peak-to-peak ripple. Compare the rapid provider with the existing open-circuit trace using the same interpolation and sampling. For loaded comparisons publish the differences by load point and saturation rather than designating the direct model as experimental truth.

**Reproducibility.** Place small fixtures under `cfemm/fsolver/test` and `cfemm/fpproc/test`, binding tests under `python/tests` and the relevant MATLAB/Octave test tree. Add a CTest label `multiport` and document a clean build and `ctest --test-dir build -L multiport --output-on-failure` when M1 lands. Keep small analytical, replay and sign tests on routine CI. Run machine sweeps, independent meshes and available external hosts in scheduled or pinned manual jobs. Mark an unavailable proprietary host as untested.

Each reference bundle contains a human-readable model manifest, input files or generator, revision and environment, port and frame definitions, CSV traces with units, event log, reference provenance, error report and reproduction commands. Record accepted and rejected steps, network iterations, nonlinear field solves, assemblies, tangent builds, right-hand sides, elapsed time and peak memory. Compare reuse enabled and disabled on identical inputs before claiming a speedup.

## Delivery

The work is tracked in [#178](https://github.com/crobarcro/xfemm/issues/178). M2 and M3 can proceed independently once M1 defines the contract. M4 joins them. M5–M8 can proceed independently after M4. Start with M5 for a redistributable external demonstration. A later host need not wait for a different vendor's SDK.

| Milestone | Work | Blocked by |
|---|---|---|
| [M1](#m1) | [Define the multiport API and interchangeable machine models](https://github.com/crobarcro/xfemm/issues/179) | None |
| [M2](#m2) | [Expose differential winding inductance from the converged field](https://github.com/crobarcro/xfemm/issues/180) | M1 |
| [M3](#m3) | [Build a reference implicit circuit integrator](https://github.com/crobarcro/xfemm/issues/181) | M1 |
| [M4](#m4) | [Validate coupled XFEMM solves and publish reference traces](https://github.com/crobarcro/xfemm/issues/182) | M2, M3 |
| [M5](#m5) | [Implement a native open-source circuit simulator adapter](https://github.com/crobarcro/xfemm/issues/183) | M4 |
| [M6](#m6) | [Integrate Simulink, Simscape Electrical and PLECS](https://github.com/crobarcro/xfemm/issues/184) | M4 |
| [M7](#m7) | [Package and validate FMI Model Exchange and Co-Simulation](https://github.com/crobarcro/xfemm/issues/185) | M4 |
| [M8](#m8) | [Add transient electromagnetic field history and eddy currents](https://github.com/crobarcro/xfemm/issues/186) | M4 |

## M1

**[Define the multiport API and interchangeable machine models · #179](https://github.com/crobarcro/xfemm/issues/179)**

Specify current, motion and temperature inputs, SI signs and units, winding reduction, optional derivatives and explicit state ownership. Implement the C++ contract with an analytical test double and a bridge for the existing RNFoundry rapid model. Specify the optional nonlinear map provider and out-of-range behaviour.

### M1 acceptance criteria

- A two-port example switches providers without changing its circuit, phase order or units. A winding reversal flips the expected linkage and mutual terms while preserving power.
- The rapid provider reproduces the existing zero-current linkage and EMF harmonic trace and counts fixed inductance once. A map fixture recovers linkage and torque from one consistent surface and rejects unsupported extrapolation.
- Repeated trials, a rejected step, stale acceptance, checkpoint restoration and two interleaved instances pass deterministic tests. Unsupported outputs have explicit status.

## M2

**[Expose differential winding inductance from the converged field · #180](https://github.com/crobarcro/xfemm/issues/180)**

Connect AnalysisSession and FSolverAnalysisBackend to total linkage and torque extraction. Assemble the consistent material tangent at the converged operating point and solve sensitivity right-hand sides in independent winding coordinates. Start with ordinary planar solves. Qualify native execution separately.

### M2 acceptance criteria

- Return total linkage and a labelled differential inductance matrix or its action. Match independent centred current perturbations on linear, saturated and mutually coupled fixtures using the design tolerances.
- Report linearisation point, rebuilds, factor or preconditioner reuse and per-column residuals. Reject stale requests after current, pose, geometry, material or constraint changes.
- Demonstrate a distorted position with a fresh equilibrium and no previous answer file. Check reciprocity on a conservative fixture, reversal and constrained phases. Publish a native parity result or an explicit unsupported status.

## M3

**[Build a reference implicit circuit integrator · #181](https://github.com/crobarcro/xfemm/issues/181)**

Implement backward Euler for a bounded set of voltage sources, resistors, external inductors and winding ports using the analytical provider. Add a prescribed mechanical trajectory, scaled Newton convergence tests, event boundaries and rollback. Keep the reference executable independent of vendor SDKs.

### M3 acceptance criteria

- A voltage step reproduces the discrete RL solution. Step halving demonstrates first-order convergence to the continuous solution.
- Compare the assembled network Jacobian with residual differences including mutual terms. Verify a floating-star connection and a reversed port.
- Forcing a failed Newton step and retrying at a smaller step reproduces a clean run. A switching event lands at the requested time and only accepted steps update history.

## M4

**[Validate coupled XFEMM solves and publish reference traces · #182](https://github.com/crobarcro/xfemm/issues/182)**

Connect the nonlinear field provider to the reference integrator. Establish versioned, reusable circuit and motion fixtures, waveform metrics, an energy ledger and a cost baseline. Separate temporal, spatial and nonlinear errors.

### M4 acceptance criteria

- Run an RL control, nonlinear inductor, coupled transformer and loaded permanent-magnet machine. Archive accepted currents, terminal voltages, linkage, torque, losses, step sizes and convergence diagnostics.
- Pass the numerical checks in the plan, including rejection replay, loaded versus open-circuit harmonics, shaft-work sign and refinement of energy imbalance. Document expected differences between fidelity levels.
- Cover fixed eccentricity and changed geometry. A small deterministic subset runs in CI and a documented full run records solver, mesh, tolerances, timings and memory.

## M5

**[Implement a native open-source circuit simulator adapter · #183](https://github.com/crobarcro/xfemm/issues/183)**

Assess Gnucap and ngspice against supported public extension APIs. Select one and implement a multiwinding device using the host integration coefficients, circuit residual and Jacobian. Document version, licence, build, state handling and limitations for both candidates.

### M5 acceptance criteria

- Publish a reproducible build and netlist for the selected host. Verify current directions, winding polarities, off-diagonal stamps and the DC operating point.
- Compare a nonlinear coupled case and a switched load against the reference traces. Demonstrate repeated Newton calls, rejected steps and two device instances without shared state.
- Record callback counts, field solves, runtime and limitations. CI or a pinned reproducible job runs on the supported host version.

## M6

**[Integrate Simulink, Simscape Electrical and PLECS · #184](https://github.com/crobarcro/xfemm/issues/184)**

Prototype each host separately. Distinguish signal callbacks from conserving electrical terminals. Select the strongest supported coupling method per host after testing direct feedthrough, rollback, event and state APIs. Keep licensed dependencies optional.

### M6 acceptance criteria

- Publish a versioned capability matrix for Simulink, Simscape Electrical and PLECS, including solver ownership, supported interfaces, build requirements and known restrictions.
- Provide a runnable example and trace comparison per supported route, with initialization, switching, non-monotone trial time and repeatability checks. Identify any lagged exchange and quantify timestep effects.
- For an unavailable native route, demonstrate the fallback or record a reproducible blocker and obtain agreement on deferred scope. Do not claim an untested host as supported.

## M7

**[Package and validate FMI Model Exchange and Co-Simulation · #185](https://github.com/crobarcro/xfemm/issues/185)**

Define FMI 3.0 variable metadata, causality, units, state serialization and event semantics. Package separate Model Exchange and Co-Simulation examples with explicit ownership of integration. Use the host-neutral core.

### M7 acceptance criteria

- Validate model descriptions and import each supported FMU in an independent host. Publish variable tables, packaging instructions and a reproducible test script.
- Verify two instances, deterministic state round trips, rejection or early return where advertised, and explicit capability flags for unavailable operations.
- Compare both routes against the same coupled reference. Show communication-step convergence, energy balance and stability limits for a switched case.

## M8

**[Add transient electromagnetic field history and eddy currents · #186](https://github.com/crobarcro/xfemm/issues/186)**

Introduce conducting-region field dynamics behind the existing port contract. Start with a stationary planar conductor, then qualify motion and field transfer. Keep hysteresis and irreversible demagnetisation as separate model extensions requiring their own validation.

### M8 acceptance criteria

- Derive the discrete field residual and its consistent circuit tangent. A zero-conductivity run recovers the magnetostatic reference, and a conducting slab matches an analytical diffusion or skin-effect reference under refinement.
- Verify Joule losses and energy balance without double-counting winding resistance. Checkpoint and restore all physical state through a rejected step and restart.
- Demonstrate motion on a validated transfer path or reject unsupported motion explicitly. Publish the timestep, mesh, memory and runtime envelope and rerun the earlier port contract suite.
