<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.lnavstokes.kernels.linearflux'/>

<%pyfr:macro name='linear_source' params='q, gq, src' externs='ub, gb'>
    fpdtype_t ir = 1/ub[0], dr = q[0], dp = q[${nvars-1}];
    fpdtype_t divb = ${' + '.join(f'gb[{i}][{i+1}]' for i in range(ndims))};

    // Product-rule terms for the divergence form of the primitive Euler flux.
% for j in range(ndims):
    src[${j+1}] += q[${j+1}]*divb + (dr*gb[${j}][${nvars-1}] - dp*gb[${j}][0])*ir*ir
                 - (${' + '.join(f'q[{i+1}]*gb[{i}][{j+1}]' for i in range(ndims))});
% endfor
    src[${nvars-1}] += ${c['gamma']-1}*(${' + '.join(f'q[{i+1}]*gb[{i}][{nvars-1}]' for i in range(ndims))} - dp*divb);

    fpdtype_t mu, dmu, tau[${ndims}][${ndims}], dtau[${ndims}][${ndims}];
    ${pyfr.expand('linear_viscosity', 'q', 'mu', 'dmu')};
    ${pyfr.expand('linear_stress', 'gq', 'mu', 'dmu', 'tau', 'dtau')};
% for i, j in pyfr.ndrange(ndims, ndims):
    // (div tau)/rho = div(tau/rho) + tau.grad(rho)/rho^2.
    src[${j+1}] += ir*ir*(dtau[${i}][${j}]*gb[${i}][0]
                 + tau[${i}][${j}]*(gq[${i}][0] - 2*dr*ir*gb[${i}][0]));
    // Pressure production from viscous dissipation, (gamma - 1)*tau:grad(u).
    src[${nvars-1}] += ${c['gamma']-1}*(dtau[${i}][${j}]*gb[${i}][${j+1}]
                                           + tau[${i}][${j}]*gq[${i}][${j+1}]);
% endfor
</%pyfr:macro>
