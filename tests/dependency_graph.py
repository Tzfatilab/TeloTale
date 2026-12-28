"""Conservative dependency graph for architectural checks, including lazy imports.

Optional and TYPE_CHECKING imports count as dependencies. Literal dynamic imports
are included; computed module names and external reflection are outside this graph.
No application module is imported while constructing the graph.
"""
import ast
from pathlib import Path


def graph(root):
    """Return package modules, directed import edges and source-line evidence."""
    root = Path(root)
    modules = {
        '.'.join(path.relative_to(root.parent).with_suffix('').parts).removesuffix('.__init__'): path
        for path in root.rglob('*.py')
    }
    edges = {name: set() for name in modules}
    locations = {}
    for name, path in modules.items():
        tree = ast.parse(path.read_text(encoding='utf-8-sig'))
        package = name if path.name == '__init__.py' else name.rpartition('.')[0]

        def add(target, line):
            if target in modules:
                edges[name].add(target)
                locations.setdefault((name, target), []).append(line)

        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    add(alias.name, node.lineno)
            elif isinstance(node, ast.ImportFrom):
                if node.level:
                    prefix = package.split('.')
                    base = '.'.join(prefix[:len(prefix) - node.level + 1]
                                    + ([node.module] if node.module else []))
                else:
                    base = node.module or ''
                add(base, node.lineno)
                for alias in node.names:
                    add(base + '.' + alias.name, node.lineno)
            elif (isinstance(node, ast.Call) and node.args
                  and isinstance(node.args[0], ast.Constant)
                  and isinstance(node.args[0].value, str)):
                called = (node.func.id if isinstance(node.func, ast.Name) else
                          node.func.attr if isinstance(node.func, ast.Attribute) else '')
                if called in {'import_module', '__import__'}:
                    add(node.args[0].value, node.lineno)
    return modules, edges, locations


def components(edges):
    """Find all cyclic strongly connected groups using Tarjan's traversal."""
    index, low = {}, {}
    stack, active, groups = [], set(), []

    def visit(node):
        index[node] = low[node] = len(index)
        stack.append(node)
        active.add(node)
        for target in sorted(edges[node]):
            if target not in index:
                visit(target)
                low[node] = min(low[node], low[target])
            elif target in active:
                low[node] = min(low[node], index[target])
        if low[node] == index[node]:
            group = []
            while True:
                item = stack.pop()
                active.remove(item)
                group.append(item)
                if item == node:
                    break
            if len(group) > 1 or node in edges[node]:
                groups.append(sorted(group))

    for node in sorted(edges):
        if node not in index:
            visit(node)
    return sorted(groups)


def cycle_paths(edges, group):
    """List directed simple cycles once each, starting at their smallest module."""
    found = []
    members = set(group)
    for start in sorted(group):
        def walk(path):
            for target in sorted(edges[path[-1]] & members):
                if target == start:
                    found.append(path + [start])
                elif target > start and target not in path:
                    walk(path + [target])
        walk([start])
    return found


def report(root):
    """Include all cycle paths/line numbers and cross-layer import evidence."""
    modules, edges, locations = graph(root)
    return {
        'modules': len(modules),
        'edges': sum(map(len, edges.values())),
        'circular_groups': [
            {
                'members': group,
                'cycles': cycle_paths(edges, group),
                'internal_edges': [
                    {'from': source, 'to': target, 'lines': sorted(locations[source, target])}
                    for source in group for target in sorted(edges[source] & set(group))
                ],
            }
            for group in components(edges)
        ],
        'layer_edges': [
            {'from': source, 'to': target, 'lines': sorted(locations[source, target])}
            for source in sorted(edges) for target in sorted(edges[source])
            if source.split('.')[1:2] != target.split('.')[1:2]
        ],
    }
