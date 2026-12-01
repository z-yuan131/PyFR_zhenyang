<%inherit file='base'/>
<%namespace module='pyfr.backends.base.makoutil' name='pyfr'/>
<%include file='pyfr.solvers.lnavstokes.kernels.linearsource'/>
<%pyfr:alias name='linsource' func='linear_source'/>
