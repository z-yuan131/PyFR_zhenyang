.. _solver-plugin-krylovschur:

[solver-plugin-krylovschur]
==========================

Compute global stability modes of ``linear-navier-stokes`` or
``adjoint-linear-navier-stokes`` using the
matrix-free time propagator.  This is an independent solver plugin;
``[solver-plugin-arnoldi]`` retains its existing PARPACK implementation.
Enable only one of these eigensolver plugins in a run.

Each operator application advances a real perturbation for ``sample-dt``.
The distributed real-arithmetic Krylov--Schur session uses SciPy/LAPACK
for the small projected eigensystem only.  Install the optional dependency
with ``pip install '.[krylovschur]'`` from the repository root.

Example::

    [solver-plugin-krylovschur]
    n-eigs = 6
    ncv = 40
    which = LM
    eig-tol = 1e-6
    maxiter = 300
    sample-dt = 1.0
    initial-vector = random
    basedir = .
    basename = stability
    abort-when-done = true
    state-write-every = 0
    resume = false

Algorithm
---------

The distributed factorization is
``M V_m = V_m H_m + v_(m+1) b^T``.  Each new vector is orthogonalized with
two passes of classical Gram--Schmidt using global MPI reductions.
At subspace capacity, the projected matrix is reduced to real Schur form.
Its 1-by-1 real and 2-by-2 conjugate-pair blocks are reordered by the
selection criterion.  The retained dimension is the nearest whole-block
boundary to ``max(n-eigs + 1, ncv//2)``, at least ``n-eigs`` and strictly
less than ``ncv``.  Retained modes are reconsidered at every restart
(soft locking).  Both the basis and the entire residual coupling row
are transformed before expanding again.

Convergence uses ``abs(b^T y) <= eig-tol * abs(mu)`` for a normalized
projected eigenvector ``y``, with a machine-roundoff floor on the
right-hand-side eigenvalue scale.  A numerical invariant-subspace
breakdown with too few modes triggers an independent orthogonal random
direction.  No shift-invert solve is performed.

Configuration and requirements
------------------------------

* ``n-eigs`` is the requested minimum number of eigenvalues.  A complete
  conjugate pair is always returned, so the count can be one larger.
* ``ncv`` must satisfy ``n-eigs + 2 <= ncv <= global DOFs``.  Its default
  is ``min(global DOFs, max(2*n-eigs + 10, 20))``.  Distributed basis
  storage is approximately ``8*local DOFs*(ncv + 1)`` bytes, plus work arrays.
* ``which = LM`` selects largest multiplier magnitude, ``LR`` largest
  real part, and ``LI`` largest absolute imaginary part.  The default
  ``LM`` targets largest growth rates for an accurately integrated
  steady LNS operator.  Selection applies to propagator multipliers.
* ``maxiter`` limits projected convergence-check cycles (normally full
  subspace expansions, also including breakdown checks), rather than
  operator applications.  The Krylov--Schur default is 300.
* ``initial-vector = random`` is deterministic for a fixed MPI partition.
  ``current`` uses the current perturbation.
* Use a steady baseflow, homogeneous perturbation boundary conditions,
  time-independent linear sources, and ``soln-filter nsteps = 0``.
  Fixed stepping uses ``controller = none``. Adaptive stepping uses
  ``controller = pi`` with an embedded scheme such as ``rk45``.
  Set ``tend`` long enough to complete the required operator applications.
* ``abort-when-done`` defaults to true.  On reaching ``maxiter``, only
  converged wanted modes are written.  No converged modes raises an error.

Adaptive time integration
-------------------------

The following example uses variable internal steps and a sampling interval
of 10 solver time units. Select time tolerances appropriate to the
perturbation amplitudes and the desired eigenvalue accuracy::

    [solver-time-integrator]
    formulation = std
    scheme = rk45
    controller = pi
    dt = 0.0002
    dt-max = 0.001
    atol = 1e-10
    rtol = 1e-6
    tstart = 0
    tend = 24000

    [solver-plugin-krylovschur]
    sample-dt = 10
    # Keep the remaining Krylov options from the case.

Each requested vector starts with the configured ``dt`` and fresh PI
error history, including after a checkpoint restart. The plugin registers
the sample times with PyFR's event scheduler. The standard PI controller
chooses the internal steps and retries rejected steps. Only a full
sampling interval contributes a column to the Krylov basis.

PyFR can merge output times within ``dt-min``, and its controller can step
past a target if the remaining gap is smaller than ``dt-min``. The plugin
checks each adaptive sample to floating-point precision and reports a
missed sample before using its field. If this occurs, align the writer
interval with ``sample-dt`` or reduce ``dt-min``.

The PI controller estimates local time integration error. ``eig-tol``
controls the projected Krylov residual. For sensitive modes, tighten
``atol`` and ``rtol`` and compare the growth rates and frequencies, or
propagate a recovered mode independently to check its eigenpair residual.
For a perturbation with exactly zero embedded error, this version of
PyFR's PI step-size formula can raise ``ZeroDivisionError``.

Results
-------

``<basename>_eigs.npy`` stores complex propagator multipliers ``mu``.
Continuous-time growth rates and angular frequencies follow from
``lambda = log(mu)/sample-dt``; frequency is ambiguous modulo
``2*pi/sample-dt``.  The plugin does not choose a logarithm branch.

The native ``.pyfrs`` output stores separate real and imaginary fields,
ordered ``ev0_real_<variable>``, ``ev0_imag_<variable>``, then mode 1, etc.
The native data prefix is ``krylovschur``.  Metadata records the actual
mode count, eigensolver, sampling interval, stopping reason, operator applications,
restart count, and converged residual estimates.

Checkpointing
-------------

``state-write-every`` defaults to 0 (disabled); a positive value writes a
rank-local checkpoint at an operator-exchange boundary after at least
that many accepted solver steps.  Files are named
``<basename>.state.rank<rank>.npz`` and replaced atomically.  The saved
pending input vector, real basis, projected matrix, counters, and results
allow continuation across Schur restarts.

Restart PyFR from a solution snapshot at the same physical time with
``resume = true``.  All rank files must be present and agree with the
solution time, mesh, partition layout, sampling interval, requested mode
count, and selection criterion.  Keep the baseflow, physical parameters,
and integration settings unchanged. New checkpoints also verify the
scheme, controller, step settings, and adaptive tolerances on resume.
Legacy fixed-step bases can be resumed with fixed stepping. Start a new
basis when switching from fixed to adaptive integration.

With variable steps the number of accepted steps per sample can change.
For a matching checkpoint and solution snapshot at every exchange, use
``state-write-every = 1`` and set ``[soln-plugin-writer] dt-out`` to
``sample-dt``. To save the basis less often, increase ``state-write-every``
and keep ``dt-out = sample-dt`` so every saved basis has a matching
solution snapshot. Checkpoint settings such as
``ncv``, ``eig-tol``, and ``maxiter`` are restored from the session file.
Checkpoints belong to this plugin and cannot be loaded by the Arnoldi plugin.
