<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:kernel name='wallbase' ndim='1' ub='inout view fpdtype_t[${str(nbase)}]'>
% for i in range(1, nvars - 1):
    ub[${i}] = 0;
% endfor
% if nbase > nvars:
    ub[${nvars}] = 0;
% endif
</%pyfr:kernel>
