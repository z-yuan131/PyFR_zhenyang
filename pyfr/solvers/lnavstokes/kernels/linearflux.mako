<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:macro name='linear_viscosity' params='q, mu, dmu' externs='ub'>
% if visc_corr == 'sutherland':
    fpdtype_t cpT = ${c['gamma']/(c['gamma'] - 1)}*ub[${nvars-1}]/ub[0];
    fpdtype_t ratio = cpT/${c['cpTref']};
    mu = ${c['mu']*(c['cpTref'] + c['cpTs'])}*ratio*sqrt(ratio)/(cpT + ${c['cpTs']});
    dmu = mu*(1.5 - cpT/(cpT + ${c['cpTs']}))*(q[${nvars-1}]/ub[${nvars-1}] - q[0]/ub[0]);
% else:
    mu = ${c['mu']};
    dmu = 0;
% endif
</%pyfr:macro>

<%pyfr:macro name='linear_stress' params='gq, mu, dmu, tau, dtau' externs='ub, gb'>
    // Frozen dynamic eddy viscosity contributes no perturbation to dmu.
    fpdtype_t mueff = mu;
% if nbase > nvars:
    mueff += ub[${nvars}];
% endif
    fpdtype_t divb = ${' + '.join(f'gb[{i}][{i+1}]' for i in range(ndims))};
    fpdtype_t divq = ${' + '.join(f'gq[{i}][{i+1}]' for i in range(ndims))};
% for i, j in pyfr.ndrange(ndims, ndims):
    {
        fpdtype_t strainb = gb[${i}][${j+1}] + gb[${j}][${i+1}];
        fpdtype_t strainq = gq[${i}][${j+1}] + gq[${j}][${i+1}];
% if i == j:
        strainb -= ${2/3}*divb;
        strainq -= ${2/3}*divq;
% endif
        tau[${i}][${j}] = mueff*strainb;
        dtau[${i}][${j}] = mueff*strainq + dmu*strainb;
    }
% endfor
</%pyfr:macro>

<%pyfr:macro name='linear_viscous_flux' params='q, gq, fout' externs='ub, gb'>
    fpdtype_t mu, dmu, tau[${ndims}][${ndims}], dtau[${ndims}][${ndims}];
    ${pyfr.expand('linear_viscosity', 'q', 'mu', 'dmu')};
    ${pyfr.expand('linear_stress', 'gq', 'mu', 'dmu', 'tau', 'dtau')};
    fpdtype_t ir = 1/ub[0], theta = ub[${nvars-1}]*ir;
    fpdtype_t dtheta = (q[${nvars-1}] - theta*q[0])*ir;

% for i in range(ndims):
    {
        // theta = R*T. The pressure heat flux is -(gamma - 1)*k*grad(T).
        fpdtype_t gt = (gb[${i}][${nvars-1}] - theta*gb[${i}][0])*ir;
        fpdtype_t dgt = (gq[${i}][${nvars-1}] - theta*gq[${i}][0]
                         - dtheta*gb[${i}][0] - q[0]*gt)*ir;
        fout[${i}][${nvars-1}] -= ${c['gamma']/c['Pr']}*(mu*dgt + dmu*gt);
% if nbase > nvars:
        fout[${i}][${nvars-1}] -= ${c['gamma']/c['Prt']}*ub[${nvars}]*dgt;
% endif
    }
% for j in range(ndims):
    // Linearization of the velocity flux -tau/rho.
    fout[${i}][${j+1}] -= (dtau[${i}][${j}] - tau[${i}][${j}]*q[0]*ir)*ir;
% endfor
% endfor
</%pyfr:macro>
