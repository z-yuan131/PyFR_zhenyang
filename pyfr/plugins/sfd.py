import numpy as np

from pyfr.cache import memoize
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

        # axnpby spans whole element banks. Retain the indexed update for
        # explicit subregions, which can select arbitrary element numbers.
        self._backend = None
        if self.cfg.get(cfgsect, 'region', '*') == '*':
            self._backend = getattr(intg, 'backend', None)

        self._init_qbar(intg)

    def _init_qbar(self, intg):
        # Seed the filter from the loaded state on both starts and restarts.
        ridx = getattr(intg, '_idxcurr', 0)
        self._qbar = {}
        copies = []
        for doff in self._rgn_by_doff:
            q = self._banks[doff][ridx]
            if self._backend is not None:
                qb = self._backend.matrix(q.ioshape, tags=q.tags, dtype=q.dtype)
                copies.append(self._backend.kernel('copy', qb, q))
                self._qbar[doff] = qb
            else:
                self._qbar[doff] = q.get().copy()

        if copies:
            self._backend.run_kernels(copies, wait=True)

        self._tlast = float(intg.tcurr)

    @memoize
    def _update_kernels(self, ridx):
        # RK steppers can change the active solution register on every step.
        kernels = []
        for doff, qb in self._qbar.items():
            q = self._banks[doff][ridx]
            kernels.append(self._backend.kernel('axnpby', qb, q))
            kernels.append(self._backend.kernel('axnpby', q, qb))
        return kernels

    def _update_backend(self, ridx, af, ad):
        # qbar <- af*qbar + (1 - af)*q, then q <- ad*q + (1 - ad)*qbar.
        kernels = self._update_kernels(ridx)
        for i in range(0, len(kernels), 2):
            kernels[i].bind(af, 1 - af)
            kernels[i + 1].bind(ad, 1 - ad)

        # Subsequent plugins can read the solution directly on the host.
        self._backend.run_kernels(kernels, wait=True)

    def _update_host(self, ridx, af, ad):
        for doff, rgn in self._rgn_by_doff.items():
            q = self._banks[doff][ridx].get()
            qb = self._qbar[doff]
            qv, qbv = q[..., rgn], qb[..., rgn]
            qbv *= af
            qbv += (1 - af)*qv
            qv[:] = qbv + ad*(qv - qbv)

            # Indexed regions return copies instead of slice views.
            if not isinstance(rgn, slice):
                q[..., rgn] = qv
                qb[..., rgn] = qbv
            self._banks[doff][ridx].set(q)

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

    @memoize
    def _reduction_kernels(self, ridx):
        # A max reduction can silently skip NaNs. Also sum the squares to
        # detect non-finite differences, even for an infinity-norm diagnostic.
        sums, peaks = [], []
        for doff, qb in self._qbar.items():
            q = self._banks[doff][ridx]
            reduce = self._backend.kernel
            sums.append(reduce('reduction', q, qb, method='resid', norm='l2'))
            if self.lp == np.inf or self._stop_tol:
                peaks.append(reduce('reduction', q, qb, method='resid',
                                    norm='uniform'))
        for k in sums + peaks:
            k.bind(1.)  # Raw difference, with no division by the time step.
        return sums, peaks

    def _gpu_norms(self, ridx):
        sums, peaks = self._reduction_kernels(ridx)
        self._backend.run_kernels(sums + peaks, wait=True)
        sumsq = np.zeros(self.nvars)
        maxsq = np.zeros(self.nvars)
        for k in sums:
            sumsq += k.retval
        for k in peaks:
            np.maximum(maxsq, k.retval, out=maxsq)
        maxsq[~np.isfinite(sumsq)] = np.inf
        maxima = np.sqrt(maxsq)
        return (maxima if self.lp == np.inf else sumsq), maxima.max()

    def _host_norms(self, ridx):
        # A partition may have no elements in the selected region.
        resid = np.zeros(self.nvars)
        peak = 0.
        for doff, rgn in self._rgn_by_doff.items():
            q = self._banks[doff][ridx].get()
            qb = self._qbar[doff]
            if self._backend is not None:
                qb = qb.get()
            dq = q[..., rgn] - qb[..., rgn]
            dq = dq.swapaxes(0, 1).reshape(self.nvars, -1)
            norms = np.linalg.norm(dq, axis=1, ord=self.lp)
            self._np_op(resid, norms**self._lp_exp, out=resid)
            if self._stop_tol and self.lp != np.inf:
                peak = max(peak, np.abs(dq).max())
        return resid, peak

    def _diag_norms(self, intg):
        if intg.tcurr - self._diag_tlast < self._diag_dt - self.tol:
            return

        comm, rank, root = get_comm_rank_root()
        ridx = getattr(intg, '_idxcurr', 0)
        # HIP and CUDA reduce over unpadded elements with a unit divisor.
        # Other backends can include padding or regularize the divisor.
        if (self._backend is not None and self._backend.name in {'hip', 'cuda'}
                and self.lp in (2, np.inf)):
            resid, peak = self._gpu_norms(ridx)
        else:
            resid, peak = self._host_norms(ridx)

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
        ad = np.exp(-self._chi*dt)

        if self._backend is not None:
            self._update_backend(ridx, af, ad)
        else:
            self._update_host(ridx, af, ad)

        # Estimate the error
        intg._invalidate_caches()
        self._diag_norms(intg)

        # Update
        self._tlast = float(intg.tcurr)
