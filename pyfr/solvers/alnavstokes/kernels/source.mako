<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.alnavstokes.kernels.directsource'/>

// Complete the flux representation of H^-1 L* H, including d(H^-1).
<%pyfr:macro name='adjoint_source' params='u, gu, totalflux, source' externs='ub, gb'>
    fpdtype_t h[${nvars}][${nvars}] = {{0}}, hi[${nvars}][${nvars}] = {{0}};
    fpdtype_t dh[${ndims}][${nvars}][${nvars}] = {{{0}}}, dhi[${ndims}][${nvars}][${nvars}] = {{{0}}};
    fpdtype_t z[${nvars}], gz[${ndims}][${nvars}], s[${nvars}] = {0};
    ${pyfr.expand('chu_state', 'u', 'gu', 'z', 'gz', 'h', 'hi', 'dh', 'dhi')};
% for b in range(nvars):
    {
        fpdtype_t eq[${nvars}] = {0}, gzero[${ndims}][${nvars}] = {{0}};
        fpdtype_t column[${ndims}][${nvars}] = {{0}}, cs[${nvars}] = {0};
        eq[${b}] = 1;
        ${pyfr.expand('direct_viscous_flux', 'eq', 'gzero', 'column')};
        ${pyfr.expand('direct_source', '0', 'eq', '0', 'cs')};
        s[${b}] = ${' + '.join(f'column[{j}][{a}]*gz[{j}][{a}]' for j,a in pyfr.ndrange(ndims,nvars))}
                  + ${' + '.join(f'cs[{a}]*z[{a}]' for a in range(nvars))};
    }
% endfor
    fpdtype_t divu = ${' + '.join(f'gb[{j}][{j+1}]' for j in range(ndims))};
    // -(div A^T) z, since div(A^T z) is already in the flux.
    s[0] -= divu*z[0];
% for i in range(ndims):
    s[${i+1}] -= gb[${i}][0]*z[0] + divu*z[${i+1}] + ${c['gamma']}*gb[${i}][${nvars-1}]*z[${nvars-1}];
% endfor
    s[${nvars-1}] -= divu*z[${nvars-1}] - (${' + '.join(f'gb[{j}][0]*z[{j+1}]' for j in range(ndims))})/(ub[0]*ub[0]);
% for a in range(nvars):
    source[${a}] = ${' + '.join(f'hi[{a}][{b}]*s[{b}]' for b in range(nvars))};
% for j, b, d in pyfr.ndrange(ndims,nvars,nvars):
    source[${a}] += dhi[${j}][${a}][${b}]*h[${b}][${d}]*totalflux[${j}][${d}];
% endfor
% endfor
</%pyfr:macro>
