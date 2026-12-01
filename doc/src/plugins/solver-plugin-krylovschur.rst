.. _solver-plugin-krylovschur:

[solver-plugin-krylovschur]
==========================

Compute global stability modes of ``linear-navier-stokes`` using its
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
  time-independent linear sources, and a repeatable integration schedule.
  The plugin requires ``controller = none`` in
  ``[solver-time-integrator]`` and disables use with solution filtering.
  Align other plugins' output intervals with ``sample-dt`` so they do not
  introduce different step subdivisions between operator applications.
  Set ``tend`` long enough to allow the required operator applications.
* ``abort-when-done`` defaults to true.  On reaching ``maxiter``, only
  converged wanted modes are written.  No converged modes raises an error.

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
and integration settings unchanged.  Checkpoint settings such as
``ncv``, ``eig-tol``, and ``maxiter`` are restored from the session file.
Checkpoints belong to this plugin and cannot be loaded by the Arnoldi plugin.
