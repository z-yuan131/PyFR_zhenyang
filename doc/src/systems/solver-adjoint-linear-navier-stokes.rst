.. _solver-adjoint-linear-navier-stokes:

Continuous compressible Chu adjoint
===================================

Set ``system = adjoint-linear-navier-stokes`` in ``[solver]`` to advance
the continuous adjoint in increasing reverse time.  This is a separate
system; the direct LNS system and the PARPACK plugin remain available.
The standalone ``[solver-plugin-krylovschur]`` supports this system.

The stored fields ``rho,u,v[,w],p`` are the components of the Chu adjoint
``psi`` in pressure-based primitive coordinates.  They are not a direct
flow state, and no positivity condition applies to them.  A native
compressible NS solution supplies the frozen baseflow through the usual
``baseflow-soln`` option or the optional final ``pyfr run`` argument.
The input baseflow is converted from conservative to primitive variables
before its corrected primitive gradients are evaluated.

Mathematical definition
-----------------------

The adjoint uses the dimensional ideal-gas Chu metric expressed in
pressure coordinates.  The velocity block is ``rho_bar I`` and the
thermodynamic block is

.. math::

   H_{\rho,p} = \frac{1}{\gamma-1}
   \begin{pmatrix}
      \gamma\bar p/\bar\rho^2 & -1/\bar\rho\\
      -1/\bar\rho & 1/\bar p
   \end{pmatrix}.

The density/pressure cross term is retained.  These coefficients also
apply to nondimensional equations scaled consistently with
``p_ref = rho_ref * velocity_ref**2``; other scaling conventions require
transforming the metric.  Positive base density/pressure and
``gamma > 1`` are required.

Write the direct differential expressions implemented by LNS as

.. math::

   Lq = -\partial_j(A_jq + E_jq + G_{jk}\partial_kq) + Cq.

The new system advances

.. math::

   \partial_\tau\psi = H^{-1}L^*(H\psi), \qquad \tau=t_f-t,

where ``L*`` is the continuous unweighted formal adjoint.  Define
``z = H psi``.  Its PyFR flux and source split is

.. math::

   F_k^\dagger &= H^{-1}[-A_k^Tz + G_{jk}^T\partial_jz],\\
   S^\dagger &= H^{-1}[E_j^T\partial_jz+C^Tz
                  -(\partial_jA_j^T)z]
                  +(\partial_jH^{-1})H F_j^\dagger.

Then ``psi_tau = -div(F_adjoint) + S_adjoint``.  The metric-gradient
terms in ``grad(z) = H grad(psi) + grad(H) psi`` are included.  For this
metric ``H^-1 A_j^T H = A_j``, so the inviscid flux is the negative of
the direct inviscid flux.  The viscous flux alone must not be negated:
its coefficient tensors are transposed in both state and direction
indices.  Viscous diffusion retains its forward reverse-time sign.

The direct viscous and source coefficient macros are shared through
PyFR macro aliases.  Columns of these linear expressions give their
transpose action; this avoids a second manually expanded set of
viscous equations.  The compiler specializes the basis-vector calls.
A source buffer populated in ``tflux`` is consumed by the standard
``negdivconf`` source machinery after flux differentiation.

Scope and boundary conditions
-----------------------------

* Both 2D and 3D use native pointwise kernels, with the standard FR/LDG
  gradient, flux, interface and MPI pipeline.  Constant viscosity and
  Sutherland viscosity use the corresponding direct coefficients.
* Polynomial order must be at least 1.  Anti-aliasing, solution filtering,
  shock capturing, and additional user source terms are rejected rather
  than silently treated as having no adjoint.
* ``riemann-solver = rusanov`` is required.  Reverse-time characteristic
  speeds are used with positive numerical dissipation.
* ``no-slp-adia-wall`` enforces zero adjoint velocity and zero normal
  gradient of ``z_p = (H psi)_p``.  This is the homogeneous stationary,
  no-slip adiabatic wall model; the supplied baseflow must satisfy the
  corresponding wall conditions.
* ``char-riem-inv`` sets incoming reverse-time acoustic, entropy and
  tangential characteristics to zero and extrapolates the outgoing ones.
  Viscous gradients are extrapolated at this truncation boundary.  This
  is an inviscid radiation/open-boundary approximation, not a derived
  exact viscous adjoint of the existing direct characteristic boundary.
* Other boundary types and inhomogeneous characteristic data are not
  supported.  Periodic boundaries use the mesh connectivity normally.
* The inherited face-baseflow treatment assumes a smooth baseflow;
  coefficient jumps at partition/interface traces are not a separately
  implemented interface model.

This is a discretized continuous adjoint, not
``W^-1 L_h^H W`` at finite mesh resolution.  The shared direct
coefficient expressions retain the assumptions and limitations of the
existing primitive LNS model, including the flux/source inconsistencies
identified in the adjoint design document.  This change does not
silently correct those equations.  Verify direct-model consistency and
mesh convergence before using adjoint sensitivities quantitatively.

The time-stepper already advances the Chu adjoint operator; the
Krylov--Schur session still uses Euclidean basis orthogonalization.
That is sufficient for eigenvalue iteration, but its residuals are
Euclidean and it does not provide Chu-optimal transient growth or
Chu-normalized modes.

Usage
-----

Starting from a direct LNS case, change only the solver system selection
and use separate output paths::

    [solver]
    system = adjoint-linear-navier-stokes
    order = 2
    shock-capturing = none

    [solver-time-integrator]
    formulation = std
    scheme = rk45
    controller = none
    tstart = 0
    tend = 1000
    dt = 0.0001

    [solver-plugin-krylovschur]
    n-eigs = 4
    ncv = 60
    which = LM
    eig-tol = 1e-6
    sample-dt = 5
    initial-vector = random
    basedir = ./adjoint_out
    basename = adjoint_lns

Create the output directory before running.  Existing constants,
spatial discretization settings, homogeneous supported boundary
sections, and baseflow remain required.  The sampling interval and time
step must be appropriate for the physical case.  The end time must
allow enough complete operator applications for convergence.

Verification
------------

``pyfr/tests/test_adjoint_lns.py`` checks Chu coordinate equivalence,
metric inversion, compiled nonuniform-baseflow adjoint coefficients in
2D/3D with constant/Sutherland viscosity, reverse characteristics, and
the weighted adiabatic wall condition.  Generated OpenMP tests are
optional and enabled with ``PYFR_TEST_OPENMP_CC``; use
``PYFR_TEST_OPENMP_CFLAGS`` for platform-specific compiler flags and set
``PYFR_XSMM_LIBRARY_PATH`` when necessary.

The nonuniform coefficient test compares flux divergence plus source
against an independently assembled continuous formal-adjoint
expression, using finite differences in physical space.  This checks
the continuous operator algebra; it is not a test of exact discrete
adjointness, farfield independence, or converged eigenvalue sensitivity.
