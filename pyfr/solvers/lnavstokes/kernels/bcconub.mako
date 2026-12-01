<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>

<%pyfr:kernel name='bcconub' ndim='1'
              ulin='in view fpdtype_t[${str(nvars)}]'
              ulout='out view fpdtype_t[${str(nvars)}]'>
% if wall:
    // Impose a stationary wall while preserving the fluid-side temperature.
    ulout[0] = ulin[0];
% if conservative:
    ulout[${nvars - 1}] = ulin[${nvars - 1}]
                        - 0.5*${pyfr.dot('ulin[{i}]', i=(1, nvars - 1))}/ulin[0];
% else:
    ulout[${nvars - 1}] = ulin[${nvars - 1}];
% endif
% for i in range(1, nvars - 1):
    ulout[${i}] = 0;
% endfor
% else:
% for i in range(nvars):
    ulout[${i}] = ulin[${i}];
% endfor
% endif
</%pyfr:kernel>
