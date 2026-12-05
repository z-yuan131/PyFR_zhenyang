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
    dt-write = 0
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

Each newly requested vector starts with the configured ``dt`` and fresh PI
error history. When resuming partway through a sampling interval, the
controller continues with its saved step size and error history. The
plugin registers sample and checkpoint times with PyFR's event scheduler.
The PI controller chooses the internal steps and retries rejected steps.
Only a full sampling interval contributes a column to the Krylov basis.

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

``dt-write`` sets the checkpoint interval in physical simulation time for
both fixed and adaptive stepping. Its default is 0, which disables
time-based checkpoints. ``sample-dt`` independently sets the duration of
one propagator application. A checkpoint can fall partway through an
application. For reproducible sampling, setting ``dt-write`` to a multiple
of ``sample-dt`` avoids adding intermediate Runge--Kutta stops.

For example, the following settings sample every 10 simulation time units
and save both the basis and the perturbation field every 50. Add these
options to the corresponding sections of the case configuration.

.. code-block:: ini

    [solver-plugin-krylovschur]
    sample-dt = 10
    dt-write = 50

    [soln-plugin-writer]
    basename = restart_{t:.2f}
    dt-out = 50
    async-timeout = 0

PyFR writes one ``<basename>.state.rank<rank>.npz`` file per rank. Each
checkpoint atomically replaces the previous file on that rank. Set the
solution writer's ``dt-out`` to ``dt-write``, or to a divisor of it, to keep a
matching full-domain ``.pyfrs`` snapshot for every checkpoint.
Output times are counted from ``tstart``. If the stepper crosses a checkpoint
time by up to ``dt-min``, both files record the actual accepted time.

To resume, set ``resume = true`` and restart PyFR from the snapshot with the
same simulation time as the rank files. At a sample boundary the plugin
reinstalls the pending Krylov vector. Between boundaries it continues the
partially advanced perturbation to its original sample time. All rank files
must be present and agree with the solution time, mesh, partition layout,
sampling interval, requested mode count, and selection criterion. Use the
same baseflow, physical parameters, and integration settings. New
checkpoints verify the scheme, controller, step settings, and adaptive
tolerances on resume.
Legacy fixed-step bases can be resumed with fixed stepping. Start a new
basis when switching from fixed to adaptive integration.
Mid-interval checkpoints require a solver version that supports ``dt-write``.

Older configurations can continue to use a positive ``state-write-every``.
This writes at a sample boundary after at least that many accepted solver
steps. Only one of ``dt-write`` and ``state-write-every`` may be positive.
The Krylov--Schur session file restores ``ncv``, ``eig-tol``, and ``maxiter``.
