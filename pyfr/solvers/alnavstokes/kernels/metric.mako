<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:macro name='chu_metric' params='h, hi, dh, dhi' externs='ub, gb'>
    fpdtype_t r = ub[0], p = ub[${nvars - 1}];
    h[0][0] = ${c['gamma']/(c['gamma'] - 1)}*p/(r*r);
    h[0][${nvars - 1}] = h[${nvars - 1}][0] = -${1/(c['gamma'] - 1)}/r;
    h[${nvars - 1}][${nvars - 1}] = ${1/(c['gamma'] - 1)}/p;
    hi[0][0] = r*r/p;
    hi[0][${nvars - 1}] = hi[${nvars - 1}][0] = r;
    hi[${nvars - 1}][${nvars - 1}] = ${c['gamma']}*p;
% for i in range(1, nvars - 1):
    h[${i}][${i}] = r;
    hi[${i}][${i}] = 1/r;
% endfor
% for j in range(ndims):
    dh[${j}][0][0] = ${c['gamma']/(c['gamma'] - 1)}*(gb[${j}][${nvars - 1}]/(r*r) - 2*p*gb[${j}][0]/(r*r*r));
    dh[${j}][0][${nvars - 1}] = dh[${j}][${nvars - 1}][0] = ${1/(c['gamma'] - 1)}*gb[${j}][0]/(r*r);
    dh[${j}][${nvars - 1}][${nvars - 1}] = -${1/(c['gamma'] - 1)}*gb[${j}][${nvars - 1}]/(p*p);
    dhi[${j}][0][0] = 2*r*gb[${j}][0]/p - r*r*gb[${j}][${nvars - 1}]/(p*p);
    dhi[${j}][0][${nvars - 1}] = dhi[${j}][${nvars - 1}][0] = gb[${j}][0];
    dhi[${j}][${nvars - 1}][${nvars - 1}] = ${c['gamma']}*gb[${j}][${nvars - 1}];
% for i in range(1, nvars - 1):
    dh[${j}][${i}][${i}] = gb[${j}][0];
    dhi[${j}][${i}][${i}] = -gb[${j}][0]/(r*r);
% endfor
% endfor
</%pyfr:macro>

<%pyfr:macro name='chu_state' params='u, gu, z, gz, h, hi, dh, dhi' externs='ub, gb'>
    ${pyfr.expand('chu_metric', 'h', 'hi', 'dh', 'dhi')};
% for a in range(nvars):
    z[${a}] = ${' + '.join(f'h[{a}][{b}]*u[{b}]' for b in range(nvars))};
% for j in range(ndims):
    gz[${j}][${a}] = ${' + '.join(f'h[{a}][{b}]*gu[{j}][{b}] + dh[{j}][{a}][{b}]*u[{b}]' for b in range(nvars))};
% endfor
% endfor
</%pyfr:macro>
