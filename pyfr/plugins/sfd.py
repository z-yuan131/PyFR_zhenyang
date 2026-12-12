import numpy as np

from pyfr.mpiutil import get_comm_rank_root, mpi, scal_coll
from pyfr.plugins.base import BaseSolverPlugin, RegionMixin, init_csv
from pyfr.plugins.writer import WriterPlugin
from pyfr.util import first


class SFDDampingPlugin(RegionMixin, BaseSolverPlugin):
    name = 'sfd'
    systems = ['*']
    formulations = ['std']
    dimensions = [2, 3]

    def __init__(self, intg, cfgsect):
        super().__init__(intg, cfgsect)

        # Control parameters
        self._chi = self.cfg.getfloat(cfgsect, 'chi')
        self._delta = self.cfg.getfloat(cfgsect, 'delta')
        # A zero or omitted tolerance keeps the original fixed-duration run.
        self._stop_tol = self.cfg.getfloat(cfgsect, 'stop-tol', 0)
        if not np.isfinite(self._stop_tol) or self._stop_tol < 0:
            raise ValueError('SFD stop-tol must be finite and nonnegative')

        # Prepare for the error estimation
        self._err_estimate(intg, cfgsect)

        # Solution info
        self._banks = intg.system.ele_banks
        self._rgn_by_doff = {doff: rgn for doff, _, rgn in self._ele_regions}

        # Initialize a base state
        self._init_qbar(intg)

    def _init_qbar(self, intg):
        # Initialization the targeted base flow
        ridx = getattr(intg, '_idxcurr', 0)
        self._qbar = {}
        for doff, _, _ in self._ele_regions:
            self._qbar[doff] = self._banks[doff][ridx].get().copy()

        self._tlast = float(intg.tcurr)

    def _err_estimate(self, intg, cfgsect):
        # MPI info
        comm, rank, root = get_comm_rank_root()

        # Output frequency for error estimation
        self._diag_dt = self.cfg.getfloat(cfgsect, 'diag-dt', 0)
        self._diag_tlast = intg.tcurr

        # Norm used on residual
        self.lp = self.cfg.getfloat(cfgsect, 'norm', 2)

        # Reduction parameters
        if self.lp == float('inf'):
            self._lp_exp = 1
            self._np_op = np.maximum
            self._mpi_op = mpi.MAX
        else:
            self._lp_exp = self.lp
            self._np_op = np.add
            self._mpi_op = mpi.SUM

        if not np.isfinite(self._diag_dt) or self._diag_dt < 0:
            raise ValueError('SFD diag-dt must be finite and nonnegative')
        if self._diag_dt:
            intg.call_plugin_dt(intg.tcurr, self._diag_dt)
        if rank == root:
            header = ['t, dt'] + first(intg.system.ele_map.values()).convars
            self.csv = init_csv(self.cfg, cfgsect, ','.join(header), nflush=1)
        else:
            self.csv = None

    def _diag_norms(self, intg):
        if intg.tcurr - self._diag_tlast < self._diag_dt - self.tol:
            return

        # MPI info
        comm, rank, root = get_comm_rank_root()

        # Compute the norms between current and base states
        ridx = getattr(intg, '_idxcurr', 0)

        # A partition may have no elements in the selected region.
        resid = np.zeros(self.nvars)
        peak = 0.
        for doff, rgn in self._rgn_by_doff.items():
            q = self._banks[doff][ridx].get()
            dq = q[..., rgn] - self._qbar[doff][..., rgn]
            dq = dq.swapaxes(0, 1).reshape(self.nvars, -1)
            norms = np.linalg.norm(dq, axis=1, ord=self.lp)
            self._np_op(resid, norms**self._lp_exp, out=resid)
            if self._stop_tol and self.lp != np.inf:
                peak = max(peak, np.abs(dq).max())

        # MPI.MAX can hide a NaN on another rank. Never call that convergence.
        resid[~np.isfinite(resid)] = np.inf
        comm.Allreduce(mpi.IN_PLACE, resid, op=self._mpi_op)
        resid **= 1 / self._lp_exp
        if rank == root:
            self.csv(intg.tcurr, intg.tcurr - self._tlast, *resid)

        self._diag_tlast = float(intg.tcurr)
        if not np.isfinite(resid).all():
            intg.plugin_abort('Non-finite SFD filter error')
        elif self._stop_tol:
            # Always use the absolute maximum, even for an Lp diagnostic CSV.
            error = (resid.max() if self.lp == np.inf else
                     scal_coll(comm.Allreduce, peak, op=mpi.MAX))
            if error < self._stop_tol:
                # All ranks must participate in an off-cadence native write.
                for plugin in intg.plugins:
                    if isinstance(plugin, WriterPlugin):
                        plugin.write_now(intg)
                intg.plugin_abort(
                    f'SFD converged at t={intg.tcurr:.12g}: '
                    f'max|q - q_sfd| = {error:.12g} < {self._stop_tol:g}',
                    successful=True
                )

    def __call__(self, intg):
        dt = float(intg.tcurr - self._tlast)
        if dt <= self.tol:
            return

        # Get scaling parameters
        ridx = getattr(intg, '_idxcurr', 0)
        af = np.exp(-dt / self._delta)
        one_minus_af = 1.0 - af
        ad = np.exp(-self._chi*dt)

        for doff, rgn in self._rgn_by_doff.items():
            # Get solutions
            q = self._banks[doff][ridx].get()
            qb = self._qbar[doff]

            qv = q[..., rgn]
            qbv = qb[..., rgn]

            # First update the low-pass filtered state using q^n
            qbv *= af
            qbv += one_minus_af*qv

            # Then damp the solution towards qbar^{n+1}.
            qv[:] = qbv + ad*(qv - qbv)

            # An indexed subregion returns copies instead of slice views.
            if not isinstance(rgn, slice):
                q[..., rgn] = qv
                qb[..., rgn] = qbv

            # update the solution
            self._banks[doff][ridx].set(q)

        # Estimate the error
        intg._invalidate_caches()
        self._diag_norms(intg)

        # Update
        self._tlast = float(intg.tcurr)
