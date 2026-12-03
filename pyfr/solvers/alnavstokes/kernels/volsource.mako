<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.alnavstokes.kernels.flux'/>
<%include file='pyfr.solvers.alnavstokes.kernels.invflux'/>
<%include file='pyfr.solvers.alnavstokes.kernels.source'/>

<%pyfr:kernel name='volsource' ndim='2'
              u='in fpdtype_t[${str(nvars)}]'
              gradu='in fpdtype_t[${str(ndims)}][${str(nvars)}]'
              source='out fpdtype_t[${str(nvars)}]'>
    // The Chu metric gradient multiplies the physical adjoint flux.
    fpdtype_t flux[${ndims}][${nvars}];
    ${pyfr.expand('inviscid_flux', 'u', 'flux')};
    ${pyfr.expand('viscous_flux_add', 'u', 'gradu', 'flux')};
    ${pyfr.expand('adjoint_source', 'u', 'gradu', 'flux', 'source')};
</%pyfr:kernel>
