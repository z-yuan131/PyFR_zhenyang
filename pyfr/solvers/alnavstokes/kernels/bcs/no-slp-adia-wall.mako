<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.alnavstokes.kernels.bcs.common'/>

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
    fpdtype_t normal_zp = 0.0;
% for j in range(ndims):
    normal_zp += nl[${j}]*(grad_ul[${j}][${nvars-1}]/ub[${nvars-1}]
        - grad_ul[${j}][0]/ub[0]
        + gb[${j}][0]*ur[0]/(ub[0]*ub[0])
        - gb[${j}][${nvars-1}]*ur[${nvars-1}]/(ub[${nvars-1}]*ub[${nvars-1}]));
% endfor
% for j in range(ndims):
    grad_ur[${j}][${nvars-1}] -= nl[${j}]*ub[${nvars-1}]*normal_zp;
% endfor
</%pyfr:macro>
