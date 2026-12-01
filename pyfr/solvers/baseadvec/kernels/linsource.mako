<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:macro name='linsource' params='t, u, ploc, src' externs='vsrc'>
% for j in range(nvars):
    src[${j}] += vsrc[${j}];
% endfor
</%pyfr:macro>
