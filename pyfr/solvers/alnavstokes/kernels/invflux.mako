<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

// H^-1 A_j^T H = A_j for the ideal-gas Chu metric. Reverse-time flux is -A_j psi.
<%pyfr:macro name='inviscid_flux' params='s, f' externs='ub'>
% for j in range(ndims):
    f[${j}][0] = -ub[${j + 1}]*s[0] - ub[0]*s[${j + 1}];
    f[${j}][${nvars - 1}] = -ub[${j + 1}]*s[${nvars - 1}] - ${c['gamma']}*ub[${nvars - 1}]*s[${j + 1}];
% for i in range(ndims):
    f[${j}][${i + 1}] = -ub[${j + 1}]*s[${i + 1}]${' - s[%d]/ub[0]' % (nvars - 1) if i == j else ''};
% endfor
% endfor
</%pyfr:macro>
