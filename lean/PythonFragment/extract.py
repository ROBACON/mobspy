"""Translate CPython AST nodes for a function in the supported fragment to JSON."""

import ast
import json
import symtable
import sys
import tokenize
from pathlib import Path


def unsupported(node):
    return ValueError(
        f"unsupported {type(node).__name__} at line {getattr(node, 'lineno', '?')}"
    )


def comprehension(element, generators):
    match generators:
        case [
            ast.comprehension(
                target=ast.Name(id=name),
                iter=ast.Call(
                    func=ast.Name(id="itertools.product") as callee,
                    args=[ast.Starred(value=axes)],
                    keywords=[],
                ),
                ifs=[],
                is_async=0,
            )
        ] if getattr(callee, "resolved_import", False):
            return {
                "productFor": {"name": name, "axes": expr(axes), "body": expr(element)}
            }

        case [
            ast.comprehension(
                target=ast.Tuple(elts=[ast.Name(id=x), ast.Name(id=y)]),
                iter=ast.Call(
                    func=ast.Name(id="zip"),
                    args=[a, b],
                    keywords=[
                        ast.keyword(arg="strict", value=ast.Constant(value=True))
                    ],
                ),
                ifs=[],
                is_async=0,
            )
        ]:
            return {
                "strictZipFor": {
                    "first": x,
                    "second": y,
                    "left": expr(a),
                    "right": expr(b),
                    "body": expr(element),
                }
            }

        case [
            ast.comprehension(
                target=ast.Tuple(elts=[ast.Name(id=x), ast.Name(id=y)]),
                iter=source,
                ifs=[],
                is_async=0,
            )
        ]:
            return {
                "mapPairs": {
                    "first": x,
                    "second": y,
                    "source": expr(source),
                    "body": expr(element),
                }
            }

    if not all(isinstance(g.target, ast.Name) and not g.is_async for g in generators):
        raise unsupported(generators[0])
    # Python evaluates the outer iterable in the enclosing frame. Subsequent
    # iterables can only read comprehension targets that have already been bound.
    targets = {g.target.id for g in generators}
    bound = set()
    for index, generator in enumerate(generators):
        reads = {n.id for n in ast.walk(generator.iter) if isinstance(n, ast.Name)}
        if index and reads & (targets - bound):
            raise unsupported(generator.iter)
        bound.add(generator.target.id)
        for condition in generator.ifs:
            reads = {n.id for n in ast.walk(condition) if isinstance(n, ast.Name)}
            if reads & (targets - bound):
                raise unsupported(condition)
    body = {"singleton": {"value": expr(element)}}
    for generator in reversed(generators):
        for condition in reversed(generator.ifs):
            body = {"ite": {"test": expr(condition), "yes": body, "no": "emptyList"}}
        body = {
            "flatFor": {
                "name": generator.target.id,
                "iter": expr(generator.iter),
                "body": body,
            }
        }
    return body


def sequence_expr(node):  # noqa: PLR0911, PLR0912  # One translation per expression form.
    match node:
        case ast.Call(
            func=ast.Name(id="tuple"),
            args=[ast.GeneratorExp(elt=element, generators=generators)],
            keywords=[],
        ):
            return {"asTuple": {"values": comprehension(element, generators)}}
        case ast.Call(
            func=ast.Name(id="dict"),
            args=[
                ast.Call(
                    func=ast.Name(id="zip"),
                    args=[keys, values],
                    keywords=[
                        ast.keyword(arg="strict", value=ast.Constant(value=True))
                    ],
                )
            ],
            keywords=[],
        ):
            return {"zipDict": {"keys": expr(keys), "values": expr(values)}}
        case ast.List(elts=[head, ast.Starred(value=tail)]):
            return {
                "add": {
                    "left": {"singleton": {"value": expr(head)}},
                    "right": expr(tail),
                }
            }
        case ast.List(elts=[value]):
            return {"singleton": {"value": expr(value)}}
        case ast.List(elts=values):
            return argument_list(map(expr, values))
        case ast.BinOp(left=a, op=ast.Add(), right=b):
            return {"add": {"left": expr(a), "right": expr(b)}}
        case ast.Call(func=ast.Name(id="len"), args=[x], keywords=[]):
            return {"length": {"value": expr(x)}}
        case ast.Call(func=ast.Name(id="range"), args=[x], keywords=[]):
            return {"rangeTo": {"stop": expr(x)}}
        case ast.Call(
            func=ast.Attribute(value=ast.Constant(value=str(sep)), attr="join"),
            args=[ast.GeneratorExp(elt=element, generators=generators)],
            keywords=[],
        ):
            # join exhausts this finite, pure generator in iteration order.
            return {
                "joinStrings": {
                    "separator": sep,
                    "values": comprehension(element, generators),
                }
            }
        case ast.Call(
            func=ast.Attribute(value=ast.Constant(value=str(sep)), attr="join"),
            args=[x],
            keywords=[],
        ):
            return {"joinStrings": {"separator": sep, "values": expr(x)}}
        case ast.ListComp(elt=x, generators=generators):
            return comprehension(x, generators)
        case ast.Call(
            func=ast.Attribute(value=obj, attr=name), args=[arg], keywords=[]
        ):
            return {"methodArg": {"owner": expr(obj), "name": name, "arg": expr(arg)}}
        case _:
            raise unsupported(node)


def numeric_expr(node):  # noqa: PLR0911, PLR0912  # One translation per operator.
    match node:
        case ast.UnaryOp(op=ast.Not(), operand=value):
            return {"logicalNot": {"value": expr(value)}}
        case ast.BoolOp(op=ast.And() | ast.Or() as op, values=[*prefix, last]):
            result = expr(last)
            for value in reversed(prefix):
                test = expr(value)
                yes, no = (result, test) if isinstance(op, ast.And) else (test, result)
                result = {"ite": {"test": test, "yes": yes, "no": no}}
            return result
        case ast.BinOp(left=a, op=ast.Mult(), right=b):
            return {"multiply": {"left": expr(a), "right": expr(b)}}
        case ast.BinOp(left=a, op=ast.Mod(), right=b):
            return {"modulo": {"left": expr(a), "right": expr(b)}}
        case ast.BinOp(left=a, op=ast.Div(), right=b):
            return {"divide": {"left": expr(a), "right": expr(b)}}
        case ast.BinOp(left=a, op=ast.Sub(), right=b):
            return {"subtractInt": {"left": expr(a), "right": expr(b)}}
        case ast.BinOp(left=a, op=ast.Pow(), right=b):
            return {"power": {"base": expr(a), "exponent": expr(b)}}
        case ast.Compare(left=a, ops=[ast.Lt()], comparators=[b]):
            return {"lessThan": {"left": expr(a), "right": expr(b)}}
        case ast.Compare(left=a, ops=[ast.Gt()], comparators=[b]):
            return {"above": {"left": expr(a), "right": expr(b)}}
        case ast.Compare(left=a, ops=[ast.NotEq()], comparators=[b]):
            return {
                "logicalNot": {"value": {"equals": {"left": expr(a), "right": expr(b)}}}
            }
        case ast.Compare(left=a, ops=[ast.Eq()], comparators=[b]):
            return {"equals": {"left": expr(a), "right": expr(b)}}
        case _:
            return sequence_expr(node)


def formatted_string(parts):
    values = None
    for part in parts:
        match part:
            case ast.Constant(value=str()):
                value = expr(part)
            case ast.FormattedValue(value=v, conversion=-1, format_spec=None):
                value = {"formatValue": {"arg": expr(v)}}
            case _:
                raise unsupported(part)
        singleton = {"singleton": {"value": value}}
        values = (
            singleton
            if values is None
            else {"concatLists": {"left": values, "right": singleton}}
        )
    if values is None:
        return {"stringLit": {"text": ""}}
    return {"joinStrings": {"separator": "", "values": values}}


def table_expr(node):  # noqa: PLR0911  # One translation per supported table expression.
    match node:
        case ast.Dict(keys=keys, values=values):
            table = "emptyTable"
            seen = set()
            for key, value in zip(keys, values, strict=True):
                if (
                    not isinstance(key, ast.Constant)
                    or not isinstance(key.value, str)
                    or key.value in seen
                ):
                    raise unsupported(node)
                seen.add(key.value)
                table = {
                    "tableField": {
                        "previous": table,
                        "key": key.value,
                        "value": expr(value),
                    }
                }
            return table
        case ast.BinOp(
            left=ast.Call(func=ast.Name(id="set"), args=[items], keywords=[]),
            op=ast.Sub(),
            right=ast.Set(elts=[key]),
        ):
            return {"withoutKey": {"collection": expr(items), "key": expr(key)}}
        case ast.DictComp(
            key=ast.Name(id=key),
            value=body,
            generators=[
                ast.comprehension(
                    target=ast.Tuple(elts=[ast.Name(id=i), ast.Name(id=k)]),
                    iter=ast.Call(
                        func=ast.Name(id="enumerate"), args=[values], keywords=[]
                    ),
                    ifs=[],
                    is_async=0,
                )
            ],
        ) if key == k and i != k:
            return {
                "enumeratedTable": {
                    "index": i,
                    "key": k,
                    "values": expr(values),
                    "body": expr(body),
                }
            }
        case ast.DictComp(
            key=ast.Name(id=key),
            value=body,
            generators=[
                ast.comprehension(
                    target=ast.Tuple(elts=[ast.Name(id=k), ast.Name(id=v)]),
                    iter=ast.Call(
                        func=ast.Attribute(value=t, attr="items"), args=[], keywords=[]
                    ),
                    ifs=[],
                    is_async=0,
                )
            ],
        ) if key == k and k != v:
            return {
                "tableItems": {
                    "key": k,
                    "value": v,
                    "table": expr(t),
                    "body": expr(body),
                }
            }
        case ast.DictComp(
            key=ast.Name(id=key),
            value=body,
            generators=[
                ast.comprehension(
                    target=ast.Name(id=name),
                    iter=ast.BinOp(left=a, op=ast.BitOr(), right=b),
                    ifs=[],
                    is_async=0,
                )
            ],
        ) if key == name:
            return {
                "tableFor": {
                    "name": name,
                    "left": expr(a),
                    "right": expr(b),
                    "body": expr(body),
                }
            }
        case ast.Call(func=ast.Attribute(value=d, attr="get"), args=[key], keywords=[]):
            return {
                "dictGet": {"table": expr(d), "key": expr(key), "fallback": "noneLit"}
            }
        case ast.Call(
            func=ast.Attribute(value=d, attr="get"), args=[key, fallback], keywords=[]
        ):
            return {
                "dictGet": {
                    "table": expr(d),
                    "key": expr(key),
                    "fallback": expr(fallback),
                }
            }
        case _:
            return numeric_expr(node)


def argument_list(values):
    result = "emptyList"
    for value in values:
        result = {
            "concatLists": {"left": result, "right": {"singleton": {"value": value}}}
        }
    return result


def object_expr(node):  # noqa: PLR0911  # One translation per expression form.
    match node:
        case ast.Call(
            func=ast.Name(id=name) as callee, args=args, keywords=[first, *rest]
        ) if getattr(callee, "resolved_import", False):
            kws = [first, *rest]
            if any(kw.arg is None for kw in kws):
                raise unsupported(node)
            pairs = [
                {"pair": {"left": expr(ast.Constant(kw.arg)), "right": expr(kw.value)}}
                for kw in kws
            ]
            return {
                "invokeKeywords": {
                    "name": name,
                    "args": argument_list(map(expr, args)),
                    "keywords": argument_list(pairs),
                }
            }
        case ast.Attribute(value=obj, attr=field):
            return {"attribute": {"owner": expr(obj), "field": field}}
        case ast.Call(func=ast.Attribute(value=obj, attr=name), args=[], keywords=[]):
            return {"method": {"owner": expr(obj), "name": name}}
        case ast.Call(
            func=ast.Name(id="isinstance"), args=[x, ast.Name(id=cls)], keywords=[]
        ):
            return {"isInstance": {"value": expr(x), "className": cls}}
        case ast.Call(func=ast.Name(id="str"), args=[x], keywords=[]):
            return {"formatValue": {"arg": expr(x)}}
        case ast.Call(
            func=ast.Name(id=name),
            args=[ast.Starred(value=arguments)],
            keywords=[],
        ):
            return {"invoke": {"name": name, "args": expr(arguments)}}
        case ast.Call(func=ast.Name(id=name), args=[first, *rest], keywords=[]) if (
            name not in {"range", "len", "dict", "tuple"}
        ):
            args = {"singleton": {"value": expr(first)}}
            for arg in rest:
                args = {
                    "concatLists": {
                        "left": args,
                        "right": {"singleton": {"value": expr(arg)}},
                    }
                }
            return {"invoke": {"name": name, "args": args}}
        case _:
            return table_expr(node)


def expr(node):  # noqa: PLR0911, PLR0912  # Each supported expression maps to one constructor.
    match node:
        case ast.Name(id=name) if getattr(node, "module_function", False):
            return {"functionRef": {"name": name}}
        case ast.Name(id=name):
            return {"var": {"name": name}}
        case ast.Constant(value=None):
            return "noneLit"
        case ast.Subscript(
            value=a,
            slice=ast.Tuple(elts=[ast.Slice(lower=None, upper=stop, step=None), col]),
        ) if stop is not None:
            return {
                "columnPrefix": {
                    "matrix": expr(a),
                    "stop": expr(stop),
                    "column": expr(col),
                }
            }
        case ast.Subscript(
            value=a, slice=ast.Slice(lower=None, upper=stop, step=None)
        ) if stop is not None:
            return {"sliceTo": {"values": expr(a), "stop": expr(stop)}}
        case ast.Constant(value=b) if type(b) is bool:
            return {"booleanLit": {"value": b}}
        case ast.Constant(value=n) if type(n) is int:
            return {"integer": {"value": n}}
        case ast.UnaryOp(op=ast.USub(), operand=ast.Constant(value=n)) if (
            type(n) is int
        ):
            return {"integer": {"value": -n}}
        case ast.Call(func=ast.Name(id="round"), args=[x], keywords=[]):
            return {"roundInt": {"arg": expr(x)}}
        case ast.Call(func=ast.Name(id="int"), args=[x], keywords=[]):
            return {"truncateInt": {"arg": expr(x)}}
        case ast.Constant(value=str(text)):
            return {"stringLit": {"text": text}}
        case ast.Tuple(elts=[a, b]):
            return {"pair": {"left": expr(a), "right": expr(b)}}
        case ast.Call(
            func=ast.Name(id="isinstance"), args=[x, ast.Name(id="str")], keywords=[]
        ):
            return {"isStr": {"arg": expr(x)}}
        case ast.Compare(
            left=k, ops=[ast.In()], comparators=[ast.Set(elts=members)]
        ) if all(
            isinstance(m, ast.Constant) and isinstance(m.value, str) for m in members
        ):
            return {
                "inStringSet": {"key": expr(k), "members": [m.value for m in members]}
            }
        case ast.Compare(
            left=x, ops=[ast.Is()], comparators=[ast.Constant(value=None)]
        ):
            return {"isNone": {"arg": expr(x)}}
        case ast.Compare(
            left=x, ops=[ast.IsNot()], comparators=[ast.Constant(value=None)]
        ):
            return {"logicalNot": {"value": {"isNone": {"arg": expr(x)}}}}
        case ast.Compare(left=k, ops=[ast.In()], comparators=[d]):
            return {"contains": {"table": expr(d), "key": expr(k)}}
        case ast.Compare(left=k, ops=[ast.NotIn()], comparators=[d]):
            return {"missing": {"key": expr(k), "table": expr(d)}}
        case ast.Constant(value=float(x)):
            n, d = x.as_integer_ratio()
            return {"floatRatio": {"numerator": n, "denominator": d}}
        case ast.List(elts=[]):
            return "emptyList"
        case ast.Subscript(
            value=a, slice=ast.Slice(lower=start, upper=None, step=None)
        ) if start is not None:
            return {"sliceFrom": {"values": expr(a), "start": expr(start)}}
        case ast.Subscript(value=a, slice=ast.Constant(value=i)) if (
            type(i) is int and i == 0
        ):
            return {"first": {"values": expr(a)}}
        case ast.Subscript(
            value=a, slice=ast.UnaryOp(op=ast.USub(), operand=ast.Constant(value=i))
        ) if type(i) is int and i == 1:
            return {"last": {"values": expr(a)}}
        case ast.Subscript(value=table, slice=key):
            return {"lookup": {"table": expr(table), "key": expr(key)}}
        case ast.IfExp(test=t, body=a, orelse=b):
            return {"ite": {"test": expr(t), "yes": expr(a), "no": expr(b)}}
        case ast.JoinedStr(values=parts):
            return formatted_string(parts)
        case _:
            return object_expr(node)


def block(nodes):
    if not nodes:
        return "skip"
    result = stmt(nodes[-1])
    for node in reversed(nodes[:-1]):
        result = {"seq": {"first": stmt(node), "rest": result}}
    return result


def loop_body(nodes):
    """A guarded continue skips the remaining statements of this iteration."""
    for i, node in enumerate(nodes):
        if (
            isinstance(node, ast.If)
            and not node.orelse
            and node.body
            and isinstance(node.body[-1], ast.Continue)
        ):
            guarded = {
                "branch": {
                    "test": expr(node.test),
                    "yes": block(node.body[:-1]),
                    "no": loop_body(nodes[i + 1 :]),
                }
            }
            if i:
                return {"seq": {"first": block(nodes[:i]), "rest": guarded}}
            return guarded
    return block(nodes)


def field_init(keyword):
    match keyword:
        case ast.keyword(arg=str(name), value=ast.List(elts=[])):
            return {"emptyList": {"field": name}}
        case ast.keyword(arg=str(name), value=ast.Name(id=value)):
            return {"scalar": {"field": name, "localName": value}}
        case _:
            raise unsupported(keyword)


def is_int_table(node):
    match node:
        case ast.AnnAssign(
            target=ast.Name(),
            annotation=ast.Subscript(
                value=ast.Name(id="dict"), slice=ast.Tuple(elts=[ast.Name(id="int"), _])
            ),
            value=ast.Dict(keys=[]),
        ):
            return True
        case _:
            return False


def stmt(node):  # noqa: PLR0911, PLR0912  # Each supported statement maps to one constructor.
    if is_int_table(node):
        return {"newIntTable": {"name": node.target.id}}
    match node:
        case ast.Expr(
            value=ast.Call(
                func=ast.Attribute(value=obj, attr="add"), args=[v], keywords=[]
            )
        ):
            return {"setAdd": {"owner": expr(obj), "value": expr(v)}}
        case ast.Assign(
            targets=[ast.Name(id=name)],
            value=ast.Call(func=ast.Name(id=cls), args=[], keywords=kws),
        ) if "." in cls and kws:
            return {
                "newRecord": {
                    "name": name,
                    "qualifiedName": cls,
                    "fields": [field_init(k) for k in kws],
                }
            }
        case ast.Expr(
            value=ast.Call(
                func=ast.Attribute(
                    value=ast.Attribute(value=owner, attr=field), attr="append"
                ),
                args=[v],
                keywords=[],
            )
        ):
            return {
                "appendField": {"owner": expr(owner), "field": field, "value": expr(v)}
            }
        case ast.Assign(
            targets=[ast.Name(id=name)],
            value=ast.Call(
                func=ast.Attribute(value=source, attr="copy"), args=[], keywords=[]
            ),
        ):
            return {"copyList": {"name": name, "source": expr(source)}}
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
        case ast.For(
            target=ast.Tuple(elts=[ast.Name(id=k), ast.Name(id=v)]),
            iter=ast.Call(
                func=ast.Attribute(value=t, attr="items"), args=[], keywords=[]
            ),
            body=body,
            orelse=[],
        ):
            return {
                "loopItems": {
                    "key": k,
                    "value": v,
                    "table": expr(t),
                    "body": loop_body(body),
                }
            }
        case ast.For(target=ast.Name(id=name), iter=it, body=body, orelse=[]):
            return {"loop": {"name": name, "iter": expr(it), "body": loop_body(body)}}
        case ast.Pass():
            return "skip"
        case _:
            raise unsupported(node)


def parse_module(path):
    with tokenize.open(path) as source:
        return ast.parse(source.read(), filename=str(path))


# Names whose Python behavior is implemented directly by a fragment instruction.
MODELED_BUILTINS = {
    "dict",
    "enumerate",
    "int",
    "isinstance",
    "len",
    "list",
    "range",
    "round",
    "set",
    "str",
    "tuple",
    "zip",
}


def module_symbols(module):
    """Ask CPython which identifiers are bound in the module's lexical scope."""
    table = symtable.symtable(ast.unparse(module), "<fragment>", "exec")
    return {s.get_name(): s for s in table.get_symbols()}


def wildcard_import(module):
    return any(
        isinstance(n, ast.ImportFrom) and any(a.name == "*" for a in n.names)
        for n in ast.walk(module)
    )


def check_builtin_names(module, body, symbols, local_names=()):
    reads = {
        node.id
        for root in body
        for node in ast.walk(root)
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load)
    } & MODELED_BUILTINS
    if not reads:
        return
    bound = {
        name
        for name, s in symbols.items()
        if s.is_assigned() or s.is_imported() or s.is_declared_global()
    }
    if wildcard_import(module) or "__builtins__" in bound:
        raise ValueError("cannot resolve modeled built-ins in this module")
    shadowed = reads & (bound | set(local_names))
    if shadowed:
        raise ValueError(f"shadowed modeled built-in: {', '.join(sorted(shadowed))}")


def check_import(module, symbols, name):
    """A lowered import must have one unambiguous binding in the module."""
    symbol = symbols[name]
    if symbol.is_assigned() or symbol.is_declared_global() or wildcard_import(module):
        raise ValueError(f"ambiguous imported name: {name}")
    # Imports under module-level guards also compete with the visible import.
    pending = list(module.body)
    count = 0
    while pending:
        node = pending.pop()
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            count += sum((a.asname or a.name.split(".")[0]) == name for a in node.names)
        elif not isinstance(
            node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)
        ):
            pending.extend(ast.iter_child_nodes(node))
    if count != 1:
        raise ValueError(f"ambiguous imported name: {name}")


def imports(module):
    return {
        item.asname or item.name: f"{node.module}.{item.name}"
        for node in module.body
        if isinstance(node, ast.ImportFrom) and node.level == 0
        for item in node.names
    }


def integer_constant(module, name):
    """Read a module-level integer literal by name."""
    (value,) = [
        node.value
        for node in module.body
        if isinstance(node, ast.Assign)
        and len(node.targets) == 1
        and isinstance(node.targets[0], ast.Name)
        and node.targets[0].id == name
    ]
    if isinstance(value, ast.Constant) and type(value.value) is int:
        return value.value
    raise unsupported(value)


def record_fields(module, name):
    """Read the fields of a plain dataclass with a generated initializer."""
    (cls,) = [n for n in module.body if isinstance(n, ast.ClassDef) and n.name == name]
    check_builtin_names(module, cls.body, module_symbols(module))
    names = imports(module)
    match cls.decorator_list:
        case [ast.Name(id=deco)] if names.get(deco) == "dataclasses.dataclass":
            pass
        case _:
            raise unsupported(cls)
    if cls.bases or cls.keywords:
        raise unsupported(cls)
    fields = []
    for node in cls.body:
        match node:
            case ast.Expr(value=ast.Constant(value=str())):
                pass
            case ast.FunctionDef(name="__str__", decorator_list=[]):
                pass
            case ast.AnnAssign(
                target=ast.Name(id=field),
                annotation=ast.Name(id="str"),
                value=ast.Constant(value=str()),
            ):
                fields.append(field)
            case ast.AnnAssign(
                target=ast.Name(id=field),
                annotation=ast.Subscript(value=ast.Name(id="list")),
                value=ast.Call(
                    func=ast.Name(id=f),
                    args=[],
                    keywords=[
                        ast.keyword(arg="default_factory", value=ast.Name(id="list"))
                    ],
                ),
            ) if names.get(f) == "dataclasses.field":
                fields.append(field)
            case _:
                raise unsupported(node)
    if len(set(fields)) != len(fields):
        raise unsupported(cls)
    return fields


def returning(nodes, *, checked=False):
    """Lower an exhaustive sequence of pure guarded returns to a conditional."""
    match nodes:
        case [
            ast.For(
                target=ast.Tuple(elts=[ast.Name(id=i), ast.Name(id=x)]),
                iter=ast.Call(
                    func=ast.Name(id="enumerate"),
                    args=[values],
                    keywords=keywords,
                ),
                body=[ast.If(test=test, body=[terminal], orelse=[])],
                orelse=[],
            ),
            *rest,
        ] if rest:
            match keywords:
                case []:
                    start = ast.Constant(value=0)
                case [ast.keyword(arg="start", value=start)]:
                    pass
                case _:
                    raise unsupported(nodes[0])
            return {
                "enumeratedReturn": {
                    "index": i,
                    "value": x,
                    "values": expr(values),
                    "start": expr(start),
                    "test": expr(test),
                    "body": returning([terminal], checked=checked),
                    "fallback": returning(rest, checked=checked),
                }
            }
        case [ast.Return(value=result)] if result is not None:
            value = expr(result)
            return {"pair": {"left": "noneLit", "right": value}} if checked else value
        case [
            ast.Raise(
                exc=ast.Call(func=ast.Name(id=cls) as callee, args=[msg], keywords=[]),
                cause=None,
            )
        ] if checked and getattr(callee, "resolved_import", False):
            return {"pair": {"left": {"stringLit": {"text": cls}}, "right": expr(msg)}}
        case [ast.If(test=test, body=yes, orelse=[]), *rest] if rest:
            return {
                "ite": {
                    "test": expr(test),
                    "yes": returning(yes, checked=checked),
                    "no": returning(rest, checked=checked),
                }
            }
        case _:
            raise ValueError("expected an exhaustive sequence of pure returns")


def extract(module, name, *, checked=False):
    scope = module
    if "." in name:
        owner, name = name.split(".", 1)
        (scope,) = [
            n for n in module.body if isinstance(n, ast.ClassDef) and n.name == owner
        ]
    (fn,) = [n for n in scope.body if isinstance(n, ast.FunctionDef) and n.name == name]
    return function(module, fn, checked=checked)


def finite_generator(module, name):
    """Observe the complete finite output of a generator delegating to one iterable."""
    (fn,) = [
        n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == name
    ]
    body = fn.body[1:] if ast.get_docstring(fn) is not None else fn.body
    match body:
        case [ast.Expr(value=ast.YieldFrom(value=source))]:
            fn.body = [ast.Return(value=source)]
            return function(module, fn)
        case _:
            raise unsupported(fn)


def function(module, fn, captured=(), *, checked=False):
    match fn.args:
        case ast.arguments(
            posonlyargs=[],
            args=args,
            vararg=None,
            kwonlyargs=[],
            kwarg=None,
            defaults=defaults,
        ) if all(isinstance(d, ast.Constant) and d.value is None for d in defaults):
            # Reflected calls still supply every positional argument.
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
    symbols = module_symbols(module)
    check_builtin_names(
        module, fn.body, symbols, bindings | set(params) | set(captured)
    )
    imported = imports(module)
    functions = {item.name for item in module.body if isinstance(item, ast.FunctionDef)}
    local_names = bindings | set(params) | set(captured)
    for node in ast.walk(fn):
        if isinstance(node, ast.Name) and node.id in functions - local_names:
            node.module_function = True

        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            local = node.func.id
            if local in imported and local not in local_names:
                check_import(module, symbols, local)
                node.func.id = imported[local]
                node.func.resolved_import = True
    body = fn.body[1:] if ast.get_docstring(fn) is not None else fn.body
    if body and isinstance(body[-1], ast.Return):
        statements, result = body[:-1], body[-1].value or ast.Constant(value=None)
    else:
        statements, result = body, ast.Constant(value=None)
    if checked or any(
        isinstance(n, ast.Return) for st in statements for n in ast.walk(st)
    ):
        return {
            "params": params,
            "table": None,
            "body": "skip",
            "result": returning(
                [*statements, ast.Return(value=result)], checked=checked
            ),
        }
    table = None
    match statements:
        case [
            ast.AnnAssign(target=ast.Name(id=name), value=ast.Dict(keys=[]))
            | ast.Assign(targets=[ast.Name(id=name)], value=ast.Dict(keys=[])),
            *rest,
        ] if not is_int_table(statements[0]):
            table, statements = name, rest
    return {
        "params": params,
        "table": table,
        "body": block(statements),
        "result": expr(result),
    }


def closure(module, name):
    """Extract both functions and the local binding used to pass the callback."""
    (outer,) = [
        n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == name
    ]
    body = outer.body[1:] if ast.get_docstring(outer) is not None else outer.body
    match body:
        case [ast.FunctionDef() as inner, ast.Return() as result]:
            outer.body = [result]
            caller = function(module, outer, [inner.name])
            callee = function(module, inner, [*caller["params"], inner.name])
            return {"outer": caller, "localName": inner.name, "inner": callee}
        case _:
            raise unsupported(outer)


def generator_steps(module, name):
    """Reflect for loops, one-argument callback statements and yielded nullary calls."""
    (fn,) = [
        n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == name
    ]
    args = fn.args
    if (
        fn.decorator_list
        or getattr(fn, "type_params", [])
        or args.posonlyargs
        or args.vararg
        or args.kwonlyargs
        or args.kwarg
        or args.defaults
    ):
        raise unsupported(fn)
    params = [arg.arg for arg in args.args]

    def block_steps(statements, scope):
        result = None
        for st in reversed(statements):
            match st:
                case ast.For(
                    target=ast.Name(id=var), iter=ast.Name(id=src), body=body, orelse=[]
                ) if src in scope and var not in scope:
                    step = {
                        "forEach": {
                            "name": var,
                            "source": src,
                            "body": block_steps(body, scope | {var}),
                        }
                    }
                case ast.Expr(
                    value=ast.Yield(
                        value=ast.Call(func=ast.Name(id=cb), args=[], keywords=[])
                    )
                ) if cb in params:
                    step = {"yieldCall": {"callback": cb}}
                case ast.Expr(
                    value=ast.Call(
                        func=ast.Name(id=cb), args=[ast.Name(id=arg)], keywords=[]
                    )
                ) if cb in params and arg in scope:
                    step = {"invoke": {"callback": cb, "arg": arg}}
                case _:
                    raise unsupported(st)
            result = (
                step
                if result is None
                else {"sequence": {"left": step, "right": result}}
            )
        if result is None:
            raise unsupported(fn)
        return result

    body = fn.body[1:] if ast.get_docstring(fn) is not None else fn.body
    return {"params": params, "body": block_steps(body, set(params))}


if __name__ == "__main__":
    reader = {
        "function": extract,
        "integerConstant": integer_constant,
        "checked": lambda module, name: extract(module, name, checked=True),
        "generator": finite_generator,
        "generatorSteps": generator_steps,
        "fields": record_fields,
        "closure": closure,
    }[sys.argv[1]]
    print(json.dumps(reader(parse_module(Path(sys.argv[2])), sys.argv[3])))
