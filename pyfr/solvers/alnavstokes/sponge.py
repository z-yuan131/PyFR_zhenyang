import ast
import math

from pyfr.plugins.source import source_expressions


def _spatial_scalar(node, ndims):
    """Recognise real coordinate expressions in the source kernel's dialect."""
    match node:
        case ast.Constant(value=value):
            return type(value) in (float, int) and math.isfinite(value)
        case ast.Subscript(value=ast.Name(id='ploc'),
                           slice=ast.Constant(value=i)):
            return type(i) is int and 0 <= i < ndims
        case ast.UnaryOp(op=ast.UAdd() | ast.USub(), operand=arg):
            return _spatial_scalar(arg, ndims)
        case ast.BinOp(op=ast.Add() | ast.Sub() | ast.Mult() | ast.Div(),
                       left=a, right=b):
            return _spatial_scalar(a, ndims) and _spatial_scalar(b, ndims)
        case ast.Call(func=ast.Name(id=f), args=args, keywords=[]):
            unary = {'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'exp',
                     'log', 'tanh', 'sqrt', 'fabs'}
            binary = {'atan2', 'pow', 'min', 'max'}
            arity_ok = (f in unary and len(args) == 1
                        or f in binary and len(args) == 2)
            return arity_ok and all(_spatial_scalar(arg, ndims) for arg in args)
        case _:
            return False


def _factors(node):
    """Split a product while keeping every sign in its scalar coefficient."""
    match node:
        case ast.BinOp(op=ast.Mult(), left=a, right=b):
            yield from _factors(a)
            yield from _factors(b)
        case ast.UnaryOp(op=ast.USub(), operand=arg):
            yield ast.Constant(-1.0)
            yield from _factors(arg)
        case ast.UnaryOp(op=ast.UAdd(), operand=arg):
            yield from _factors(arg)
        case _:
            yield node


def validate_scalar_sponge(cfg, section, convars, ndims):
    """A steady, real scalar times the identity is its own Chu adjoint."""
    profiles = []
    for i, expr in enumerate(source_expressions(cfg, section, convars)):
        factors = list(_factors(ast.parse(expr, mode='eval').body))
        state = ast.dump(ast.parse(f'u[{i}]', mode='eval').body)
        scalars = [f for f in factors if ast.dump(f) != state]
        if (len(scalars) != len(factors) - 1
                or not all(_spatial_scalar(f, ndims) for f in scalars)):
            raise ValueError(f'Adjoint sponge requires {convars[i]} multiplied '
                             'by a steady spatial scalar')
        profiles.append(sorted(ast.dump(f) for f in scalars))

    if any(p != profiles[0] for p in profiles[1:]):
        raise ValueError('Adjoint sponge requires the same scalar coefficient '
                         'for all perturbations')
