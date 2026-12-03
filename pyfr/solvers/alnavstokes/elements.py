from pyfr.solvers.lnavstokes.elements import LinearNavierStokesElements


class AdjointLinearNavierStokesElements(LinearNavierStokesElements):
    _kprefix = 'pyfr.solvers.alnavstokes.kernels'

    def set_backend(self, backend, nscalupts, nonce, linoff):
        if self.basis.order < 1:
            raise ValueError('Continuous adjoint requires polynomial order >= 1')
        if self.antialias - {'flux'}:
            raise ValueError('Continuous adjoint supports only flux anti-aliasing')
        if self.cfg.get('solver', 'shock-capturing', 'none') != 'none':
            raise ValueError('Continuous adjoint requires shock-capturing = none')
        if self.cfg.getint('soln-filter', 'nsteps', 0):
            raise ValueError('Continuous adjoint does not support filtering')
        super().set_backend(backend, nscalupts, nonce, linoff)
        if 'flux' in self.antialias:
            # Overintegrate only the flux. Like the direct solver, evaluate
            # the volume source with the corrected gradients at solution points.
            self._setup_linear_source(nonce)
        else:
            # Reuse the physical flux computed at the same points in tflux.
            self.add_src_macro(f'{self._kprefix}.addsource', 'addsource', {})
            source = backend.matrix((self.nupts, self.nvars, self.neles),
                                    tags={'align'}, extent=nonce + 'adj_source')
            self._set_external('asrc', f'inout fpdtype_t[{self.nvars}]', source)
