<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.alnavstokes.kernels.metric'/>
<%include file='pyfr.solvers.alnavstokes.kernels.directflux'/>

// Direct total flux is A q + E q + G grad(q). Adjoint diffusion is
// H^-1 G^T grad(H psi). Extract G columns from the shared linear flux.
<%pyfr:macro name='viscous_flux_add' params='u, gu, f' externs='ub, gb'>
    fpdtype_t h[${nvars}][${nvars}] = {{0}}, hi[${nvars}][${nvars}] = {{0}};
    fpdtype_t dh[${ndims}][${nvars}][${nvars}] = {{{0}}}, dhi[${ndims}][${nvars}][${nvars}] = {{{0}}};
    fpdtype_t z[${nvars}], gz[${ndims}][${nvars}];
    ${pyfr.expand('chu_state', 'u', 'gu', 'z', 'gz', 'h', 'hi', 'dh', 'dhi')};
    fpdtype_t zero[${nvars}] = {0}, flux[${ndims}][${nvars}] = {{0}};
% for k, b in pyfr.ndrange(ndims, nvars):
    {
        fpdtype_t eg[${ndims}][${nvars}] = {{0}};
        fpdtype_t column[${ndims}][${nvars}] = {{0}};
        eg[${k}][${b}] = 1;
        ${pyfr.expand('direct_viscous_flux', 'zero', 'eg', 'column')};
        flux[${k}][${b}] = ${' + '.join(f'column[{j}][{a}]*gz[{j}][{a}]' for j,a in pyfr.ndrange(ndims,nvars))};
    }
% endfor
% for k, a in pyfr.ndrange(ndims, nvars):
    f[${k}][${a}] += ${' + '.join(f'hi[{a}][{b}]*flux[{k}][{b}]' for b in range(nvars))};
% endfor
</%pyfr:macro>
