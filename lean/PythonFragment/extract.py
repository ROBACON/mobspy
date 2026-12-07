"""Translate CPython AST nodes for a function in the supported fragment to JSON."""

import ast
import json
import sys
import tokenize
from pathlib import Path


def unsupported(node):
    return ValueError(
        f"unsupported {type(node).__name__} at line {getattr(node, 'lineno', '?')}"
    )


def expr(node):  # noqa: PLR0911  # Each supported expression maps to one constructor.
    match node:
        case ast.Name(id=name):
            return {"var": {"name": name}}
        case ast.Constant(value=n) if type(n) is int:
            return {"integer": {"value": n}}
        case ast.Call(func=ast.Name(id="round"), args=[x], keywords=[]):
            return {"roundInt": {"arg": expr(x)}}
        case ast.Call(func=ast.Name(id="int"), args=[x], keywords=[]):
            return {"truncateInt": {"arg": expr(x)}}
        case ast.Tuple(elts=[a, b]):
            return {"pair": {"left": expr(a), "right": expr(b)}}
        case ast.Call(
            func=ast.Name(id="isinstance"), args=[x, ast.Name(id="str")], keywords=[]
        ):
            return {"isStr": {"arg": expr(x)}}
        case ast.Compare(left=k, ops=[ast.NotIn()], comparators=[d]):
            return {"missing": {"key": expr(k), "table": expr(d)}}
        case ast.IfExp(test=t, body=a, orelse=b):
            return {"ite": {"test": expr(t), "yes": expr(a), "no": expr(b)}}
        case _:
            raise unsupported(node)


def block(nodes):
    if not nodes:
        return "skip"
    result = stmt(nodes[-1])
    for node in reversed(nodes[:-1]):
        result = {"seq": {"first": stmt(node), "rest": result}}
    return result


def stmt(node):  # noqa: PLR0911  # Each supported statement maps to one constructor.
    match node:
        case ast.Assign(targets=[ast.Name(id=name)], value=e):
            return {"assign": {"name": name, "value": expr(e)}}
        case ast.Assign(
            targets=[ast.Tuple(elts=[ast.Name(id=a), ast.Name(id=b)])], value=e
        ):
            return {"unpack": {"first": a, "second": b, "value": expr(e)}}
        case ast.Assign(targets=[ast.Subscript(value=d, slice=k)], value=e):
            return {"store": {"table": expr(d), "key": expr(k), "value": expr(e)}}
        case ast.AugAssign(
            target=ast.Subscript(value=d, slice=k), op=ast.Add(), value=e
        ):
            return {"addTo": {"table": expr(d), "key": expr(k), "value": expr(e)}}
        case ast.If(test=t, body=a, orelse=b):
            return {"branch": {"test": expr(t), "yes": block(a), "no": block(b)}}
        case ast.For(target=ast.Name(id=name), iter=it, body=body, orelse=[]):
            return {"loop": {"name": name, "iter": expr(it), "body": block(body)}}
        case ast.Pass():
            return "skip"
        case _:
            raise unsupported(node)


def extract(path, name):
    with tokenize.open(path) as source:
        module = ast.parse(source.read(), filename=str(path))
    (fn,) = [
        n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == name
    ]
    match fn.args:
        case ast.arguments(
            posonlyargs=[],
            args=args,
            vararg=None,
            kwonlyargs=[],
            kwarg=None,
            defaults=[],
        ):
            params = [arg.arg for arg in args]
        case _:
            raise unsupported(fn)
    if fn.decorator_list or getattr(fn, "type_params", []):
        raise unsupported(fn)
    bindings = {
        n.id
        for n in ast.walk(fn)
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
    }
    if (bindings | set(params)) & {"str", "isinstance", "round", "int"}:
        raise ValueError("the modeled built-ins must not be shadowed in the function")
    body = fn.body[1:] if ast.get_docstring(fn) is not None else fn.body
    if not body or not isinstance(body[-1], ast.Return) or body[-1].value is None:
        raise unsupported(fn)
    statements, result = body[:-1], body[-1].value
    table = None
    match statements:
        case [
            ast.AnnAssign(target=ast.Name(id=name), value=ast.Dict(keys=[]))
            | ast.Assign(targets=[ast.Name(id=name)], value=ast.Dict(keys=[])),
            *rest,
        ]:
            table, statements = name, rest
    return {
        "params": params,
        "table": table,
        "body": block(statements),
        "result": expr(result),
    }


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1]), sys.argv[2])))
