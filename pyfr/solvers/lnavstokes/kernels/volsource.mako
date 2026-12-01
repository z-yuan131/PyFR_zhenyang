<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.lnavstokes.kernels.linearsource'/>

<%pyfr:kernel name='volsource' ndim='2'
              u='in fpdtype_t[${str(nvars)}]'
              gradu='in fpdtype_t[${str(ndims)}][${str(nvars)}]'
              source='out fpdtype_t[${str(nvars)}]'>
    fpdtype_t src[${nvars}] = {0};
    ${pyfr.expand('linear_source', 'u', 'gradu', 'src')};
% for j in range(nvars):
    source[${j}] = src[${j}];
% endfor
</%pyfr:kernel>
