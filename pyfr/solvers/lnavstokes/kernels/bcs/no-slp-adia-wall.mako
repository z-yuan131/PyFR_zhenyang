<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.lnavstokes.kernels.bcs.common'/>

#include <stdio.h>


<%pyfr:macro name='bc_rsolve_state' params='ul, nl, ur' externs='ploc, t'>
    ur[0] = ul[0];
% for i in range(ndims):
    ur[${i + 1}] = -ul[${i + 1}];
% endfor
    ur[${nvars - 1}] = ul[${nvars - 1}];
</%pyfr:macro>

<%pyfr:macro name='bc_ldg_state' params='ul, nl, ur' externs='ploc, t, ub'>
    ur[0] = ul[0];
% for i in range(ndims):
    ur[${i + 1}] = 0.0;
% endfor
    ur[${nvars - 1}] = ul[${nvars - 1}];
    // If Iso-thermal ur[${nvars - 1}] = ubl[${nvars - 1}]*ul[0]/ubl[0];


    // printf("%f, %f, %f, %f, %f\n", ub[1], ul[0], ul[1], ul[2], ul[3]);

</%pyfr:macro>



<%pyfr:macro name='bc_ldg_grad_state' params='ur, nl, grad_ul, grad_ur' externs='ub, gb'>
    ${pyfr.expand('bc_common_grad_copy', 'ur', 'nl', 'grad_ul', 'grad_ur')};

    // Set the normal perturbation heat flux to zero even if the reconstructed
    // mean has a small normal temperature gradient at the wall.
    fpdtype_t ir = 1/ub[0], theta = ub[${nvars-1}]*ir;
    fpdtype_t dtheta = (ur[${nvars-1}] - theta*ur[0])*ir;
% if visc_corr == 'sutherland':
    fpdtype_t cpT = ${c['gamma']/(c['gamma'] - 1)}*theta;
    fpdtype_t dmu_rel = (1.5 - cpT/(cpT + ${c['cpTs']}))*dtheta/theta;
% else:
    fpdtype_t dmu_rel = 0;
% endif
    fpdtype_t normal = 0;
% for i in range(ndims):
    {
        fpdtype_t gt = (gb[${i}][${nvars-1}] - theta*gb[${i}][0])*ir;
        fpdtype_t dgt = (grad_ul[${i}][${nvars-1}] - theta*grad_ul[${i}][0]
                         - dtheta*gb[${i}][0] - ur[0]*gt)*ir;
        normal += nl[${i}]*(dgt + dmu_rel*gt);
    }
% endfor
% for i in range(ndims):
    grad_ur[${i}][${nvars-1}] -= ub[0]*nl[${i}]*normal;
% endfor
</%pyfr:macro>
