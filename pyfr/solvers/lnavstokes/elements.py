from pyfr.solvers.baseadvecdiff import BaseAdvectionDiffusionElements
from pyfr.solvers.euler.elements import BaseFluidElements


class LinearNavierStokesElements(BaseFluidElements, BaseAdvectionDiffusionElements):
    _kprefix = 'pyfr.solvers.lnavstokes.kernels'

    # Use the density field for shock sensing
    shockvar = 'rho'

    @staticmethod
    def convars(ndims, cfg):
        if ndims == 2:
            return ['rho', 'u', 'v', 'p']
        elif ndims == 3:
            return ['rho', 'u', 'v', 'w', 'p']

    dualcoeffs = convars

    @property
    def nbase(self):
        # A frozen viscosity travels with the mean, never with perturbations.
        return self.nvars + self.cfg.hasopt('solver', 'eddy-viscosity')

    @staticmethod
    def pri_to_con(pris, cfg):
        return list(pris)

    @staticmethod
    def con_to_pri(convs, cfg):
        return list(convs)

    @staticmethod
    def diff_con_to_pri(cons, diff_cons, cfg):
        return list(diff_cons)

    def _external_for_region(self, region):
        vals = self._external_vals
        if 'flux' in self.antialias:
            vals = vals | {'ub': self._baseflow_qpts,
                           'gb': self._baseflow_grad_qpts}
        return {name: self._slice_mat(value, region)
                for name, value in vals.items()}

    def _setup_linear_source(self, nonce):
        # Save the source before the volume flux reuses the physical gradients.
        source = self._be.matrix((self.nupts, self.nvars, self.neles),
                                 tags={'align'}, extent=nonce + 'linear_source')
        self._set_external('vsrc', f'in fpdtype_t[{self.nvars}]', source)
        self.add_src_macro('pyfr.solvers.baseadvec.kernels.linsource', 'linsource', {})
        self._be.pointwise.register(f'{self._kprefix}.volsource')
        tplargs = dict(ndims=self.ndims, nvars=self.nvars, nbase=self.nbase,
                       c=self.cfg.items_as('constants', float),
                       visc_corr=self.cfg.get('solver', 'viscosity-correction', 'none'))
        self.kernels['volsource'] = lambda uin: self._be.kernel(
            'volsource', tplargs=tplargs, dims=[self.nupts, self.neles],
            u=self.scal_upts[uin], gradu=self._grad_upts, source=source,
            extrns=self._external_args, **self._external_vals
        )

    def set_backend(self, backend, nscalupts, nonce, linoff):
        super().set_backend(backend, nscalupts, nonce, linoff)

        if self.cfg.get('solver', 'system') == 'linear-navier-stokes':
            self._setup_linear_source(nonce)

        if self.basis.order == 0:
            return

        kprefix = self._kprefix
        self._be.pointwise.register(f'{kprefix}.tflux')

        shock_capturing = self.cfg.get('solver', 'shock-capturing')
        visc_corr = self.cfg.get('solver', 'viscosity-correction', 'none')
        if visc_corr not in {'sutherland', 'none'}:
            raise ValueError('Invalid viscosity-correction option')

        tplargs = {
            'ndims': self.ndims,
            'nvars': self.nvars,
            'nbase': self.nbase,
            'nverts': len(self.basis.linspts),
            'c': self.cfg.items_as('constants', float),
            'jac_exprs': self.basis.jac_exprs,
            'shock_capturing': shock_capturing,
            'visc_corr': visc_corr
        }

        tdisf = []
        c, l = 'curved', 'linear'
        r, s = self._mesh_regions, self._slice_mat
        av = self.artvisc

        # Gradient + flux kernel fusion
        if self.grad_fusion:
            if c in r:
                tdisf.append(lambda uin: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'curved-fused'},
                    dims=[self.nupts, r[c]], u=s(self.scal_upts[uin], c),
                    artvisc=s(av, c), f=s(self._vect_upts, c),
                    gradu=s(self._grad_upts, c),
                    rcpdjac=self.rcpdjac_at('upts', 'curved'),
                    smats=self.curved_smat_at('upts'),
                    extrns=self._external_args,
                    **self._external_for_region(c)
                ))
            if l in r:
                tdisf.append(lambda uin: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'linear-fused'},
                    dims=[self.nupts, r[l]], u=s(self.scal_upts[uin], l),
                    artvisc=s(av, l), f=s(self._vect_upts, l),
                    gradu=s(self._grad_upts, l),
                    verts=self.ploc_at('linspts', l), upts=self.upts,
                    extrns=self._external_args,
                    **self._external_for_region(l)
                ))

            def tdisf_k(uin):
                return self._make_sliced_kernel(k(uin) for k in tdisf)

            self.kernels['tdisf_fused'] = tdisf_k
        # No gradient + flux kernel fusion, with flux-AA
        elif 'flux' in self.antialias:
            if c in r:
                tdisf.append(lambda: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'curved-qpts'},
                    dims=[self.nqpts, r[c]], u=s(self._scal_qpts, c),
                    f=s(self._vect_qpts, c), artvisc=s(av, c),
                    smats=self.curved_smat_at('qpts'),
                    extrns=self._external_args,
                    **self._external_for_region(c)
                ))
            if l in r:
                tdisf.append(lambda: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'linear-qpts'},
                    dims=[self.nqpts, r[l]], u=s(self._scal_qpts, l),
                    f=s(self._vect_qpts, l), artvisc=s(av, l),
                    verts=self.ploc_at('linspts', l), upts=self.qpts,
                    extrns=self._external_args,
                    **self._external_for_region(l)
                ))

            def tdisf_k():
                return self._make_sliced_kernel(k() for k in tdisf)

            self.kernels['tdisf'] = tdisf_k
        # No gradient + flux kernel fusion, no flux-AA
        else:
            if c in r:
                tdisf.append(lambda uin: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'curved'},
                    dims=[self.nupts, r[c]], u=s(self.scal_upts[uin], c),
                    f=s(self._vect_upts, c), artvisc=s(av, c),
                    smats=self.curved_smat_at('upts'),
                    extrns=self._external_args,
                    **self._external_for_region(c)
                ))
            if l in r:
                tdisf.append(lambda uin: self._be.kernel(
                    'tflux', tplargs=tplargs | {'ktype': 'linear'},
                    dims=[self.nupts, r[l]], u=s(self.scal_upts[uin], l),
                    f=s(self._vect_upts, l), artvisc=s(av, l),
                    verts=self.ploc_at('linspts', l), upts=self.upts,
                    extrns=self._external_args,
                    **self._external_for_region(l)
                ))

            def tdisf_k(uin):
                return self._make_sliced_kernel(k(uin) for k in tdisf)

            self.kernels['tdisf'] = tdisf_k
