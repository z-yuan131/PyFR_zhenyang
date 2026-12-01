<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:macro name='addsource' params='t, u, ploc, src' externs='asrc'>
% for i in range(nvars):
    src[${i}] += asrc[${i}];
% endfor
</%pyfr:macro>
