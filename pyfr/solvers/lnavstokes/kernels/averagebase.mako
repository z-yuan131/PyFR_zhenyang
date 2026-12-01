<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<% rhs = 'in mpi' if mpi_face else 'inout view' %>

<%pyfr:kernel name='averagebase' ndim='1'
              ul='inout view fpdtype_t[${str(nvars)}]'
              ur='${rhs} fpdtype_t[${str(nvars)}]'
              gl='inout view fpdtype_t[${str(ndims)}][${str(nvars)}]'
              gr='${rhs} fpdtype_t[${str(ndims)}][${str(nvars)}]'>
% for j in range(nvars):
    ul[${j}] = 0.5*(ul[${j}] + ur[${j}]);
% if not mpi_face:
    ur[${j}] = ul[${j}];
% endif
% for i in range(ndims):
    gl[${i}][${j}] = 0.5*(gl[${i}][${j}] + gr[${i}][${j}]);
% if not mpi_face:
    gr[${i}][${j}] = gl[${i}][${j}];
% endif
% endfor
% endfor
</%pyfr:kernel>
