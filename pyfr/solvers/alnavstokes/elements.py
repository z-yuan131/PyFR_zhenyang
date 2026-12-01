from pyfr.solvers.lnavstokes.elements import LinearNavierStokesElements


class AdjointLinearNavierStokesElements(LinearNavierStokesElements):
    _kprefix = 'pyfr.solvers.alnavstokes.kernels'

    def _external_for_region(self, region):
        return {name: self._slice_mat(value, region)
                for name, value in self._external_vals.items()}

    def set_backend(self, backend, nscalupts, nonce, linoff):
        if self.basis.order < 1:
            raise ValueError('Continuous adjoint requires polynomial order >= 1')
        if self.antialias:
            raise ValueError('Continuous adjoint does not support anti-aliasing')
        if self.cfg.get('solver', 'shock-capturing', 'none') != 'none':
            raise ValueError('Continuous adjoint requires shock-capturing = none')
        if self.cfg.getint('soln-filter', 'nsteps', 0):
            raise ValueError('Continuous adjoint does not support filtering')
        self.add_src_macro(f'{self._kprefix}.addsource', 'addsource', {},
                           soln=False)
        super().set_backend(backend, nscalupts, nonce, linoff)
        self._adj_source = backend.matrix((self.nupts, self.nvars, self.neles),
                                          tags={'align'},
                                          extent=nonce + 'adj_source')
        self._set_external('asrc', f'inout fpdtype_t[{self.nvars}]',
                           value=self._adj_source)
