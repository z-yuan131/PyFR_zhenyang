<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.lnavstokes.kernels.linearflux'/>
<%pyfr:alias name='viscous_flux_add' func='linear_viscous_flux'/>
