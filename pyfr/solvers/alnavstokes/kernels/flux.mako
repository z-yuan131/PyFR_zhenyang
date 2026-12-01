<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.alnavstokes.kernels.metric'/>
<%include file='pyfr.solvers.alnavstokes.kernels.directflux'/>
<%include file='pyfr.solvers.alnavstokes.kernels.directsource'/>

// Direct total flux is A q + E q + G grad(q). Adjoint diffusion is
// H^-1 [G^T grad(H psi) + B^T H psi], where B grad(q) is the
// gradient-dependent direct source. Extract both columns at fixed base.
<%pyfr:macro name='viscous_flux_add' params='u, gu, fout' externs='ub, gb'>
    fpdtype_t h[${nvars}][${nvars}] = {{0}}, hi[${nvars}][${nvars}] = {{0}};
    fpdtype_t dh[${ndims}][${nvars}][${nvars}] = {{{0}}}, dhi[${ndims}][${nvars}][${nvars}] = {{{0}}};
    fpdtype_t z[${nvars}], gz[${ndims}][${nvars}];
    ${pyfr.expand('chu_state', 'u', 'gu', 'z', 'gz', 'h', 'hi', 'dh', 'dhi')};
    fpdtype_t zero[${nvars}] = {0}, flux[${ndims}][${nvars}] = {{0}};
% for k, b in pyfr.ndrange(ndims, nvars):
    {
        fpdtype_t eg[${ndims}][${nvars}] = {{0}};
        fpdtype_t column[${ndims}][${nvars}] = {{0}}, cs[${nvars}] = {0};
        eg[${k}][${b}] = 1;
        ${pyfr.expand('direct_viscous_flux', 'zero', 'eg', 'column')};
        ${pyfr.expand('direct_source', 'zero', 'eg', 'cs')};
        flux[${k}][${b}] = ${' + '.join(f'column[{j}][{a}]*gz[{j}][{a}]' for j,a in pyfr.ndrange(ndims,nvars))}
                         + ${' + '.join(f'cs[{a}]*z[{a}]' for a in range(nvars))};
    }
% endfor
% for k, a in pyfr.ndrange(ndims, nvars):
    fout[${k}][${a}] += ${' + '.join(f'hi[{a}][{b}]*flux[{k}][{b}]' for b in range(nvars))};
% endfor
</%pyfr:macro>
