"""Generate mutants of the repaired server with a fixed set of mutation operators.

The operators are the usual ones (Just et al., 2014): relational operator replacement,
logical operator replacement, arithmetic operator replacement, integer constant change,
condition negation, and the same replacements for the MongoDB operator strings
($lt, $lte, $gt, $gte, $eq, $ne, $in, $nin, $and, $or). The code regions are the ones that the
subject range operations and the range conversion use. The operators do not depend on the
relations. Every mutant is one change in one place.

Usage (cwd = project root): .venv-server/bin/python -m local.mutate
Needs local/build/fixed (made by `python -m local.harness suite fixed`).
Writes local/mutants/<id>/<file> and results/mutants/list.json.
"""
import ast
import copy
import json
import os
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIXED = os.path.join(ROOT, "local", "build", "fixed")
OUT = os.path.join(ROOT, "local", "mutants")

# Functions that the range operations of one patient use.
TARGETS = {
    "app/endpoints.py": ["find_subject_variants", "find_subject_structural_intersecting_variants",
                         "find_subject_structural_subsuming_variants"],
    "app/common.py": ["get_liftover", "get_range", "get_lift_over_range", "get_date", "get_genomic_source_class",
                      "get_genomics_build_presence", "get_chromosome_to_ranges", "lift_over",
                      "get_build_and_chrom_by_ref_seq", "get_ref_seq_by_chrom_and_build", "get_other_build"],
}

CMP = {ast.Lt: ast.LtE, ast.LtE: ast.Lt, ast.Gt: ast.GtE, ast.GtE: ast.Gt, ast.Eq: ast.NotEq, ast.NotEq: ast.Eq,
       ast.Is: ast.IsNot, ast.IsNot: ast.Is, ast.In: ast.NotIn, ast.NotIn: ast.In}
BOOL = {ast.And: ast.Or, ast.Or: ast.And}
ARITH = {ast.Add: ast.Sub, ast.Sub: ast.Add}
MONGO = {"$lt": "$lte", "$lte": "$lt", "$gt": "$gte", "$gte": "$gt", "$eq": "$ne", "$ne": "$eq",
         "$in": "$nin", "$nin": "$in", "$and": "$or", "$or": "$and"}


def sites(tree, functions):
    """All mutation sites: (kind, node, detail) inside the named functions."""
    out = []
    for fn in ast.walk(tree):
        if not (isinstance(fn, ast.FunctionDef) and fn.name in functions):
            continue
        for node in ast.walk(fn):
            if isinstance(node, ast.Compare):
                for i, op in enumerate(node.ops):
                    if type(op) in CMP:
                        out.append(("ror", node, i))
            elif isinstance(node, ast.BoolOp) and type(node.op) in BOOL:
                out.append(("lcr", node, None))
            elif isinstance(node, ast.BinOp) and type(node.op) in ARITH:
                out.append(("aor", node, None))
            elif isinstance(node, ast.Constant):
                if isinstance(node.value, str) and node.value in MONGO:
                    out.append(("mongo", node, None))
                elif isinstance(node.value, int) and not isinstance(node.value, bool):
                    out.append(("const+", node, None))
                    out.append(("const-", node, None))
            elif isinstance(node, (ast.If, ast.While)):
                out.append(("neg", node, None))
            elif isinstance(node, ast.IfExp):
                out.append(("neg", node, None))
    return out


def apply(tree, index, functions):
    """Mutate site number `index` of a fresh copy of tree. Return (new tree, description)."""
    tree = copy.deepcopy(tree)
    kind, node, detail = sites(tree, functions)[index]
    line = node.lineno
    if kind == "ror":
        old = type(node.ops[detail]).__name__
        node.ops[detail] = CMP[type(node.ops[detail])]()
        what = f"{old} -> {type(node.ops[detail]).__name__}"
    elif kind == "lcr":
        what = f"{type(node.op).__name__} -> {BOOL[type(node.op)].__name__}"
        node.op = BOOL[type(node.op)]()
    elif kind == "aor":
        what = f"{type(node.op).__name__} -> {ARITH[type(node.op)].__name__}"
        node.op = ARITH[type(node.op)]()
    elif kind == "mongo":
        what = f"{node.value} -> {MONGO[node.value]}"
        node.value = MONGO[node.value]
    elif kind in ("const+", "const-"):
        new = node.value + (1 if kind == "const+" else -1)
        what = f"{node.value} -> {new}"
        node.value = new
    else:  # neg
        what = "condition negated"
        node.test = ast.UnaryOp(op=ast.Not(), operand=node.test)
    ast.fix_missing_locations(tree)
    return tree, kind, line, what


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    listing = []
    n = 0
    for path, functions in TARGETS.items():
        source = open(os.path.join(FIXED, path)).read()
        tree = ast.parse(source)
        base = ast.unparse(tree)
        for i in range(len(sites(tree, functions))):
            mutated, kind, line, what = apply(tree, i, functions)
            text = ast.unparse(mutated)
            if text == base:
                continue
            n += 1
            mid = f"A{n:03d}"
            folder = os.path.join(OUT, mid, os.path.dirname(path))
            os.makedirs(folder)
            open(os.path.join(OUT, mid, path), "w").write(text)
            listing.append({"id": mid, "file": path, "line": line, "operator": kind, "change": what})
    os.makedirs(os.path.join(ROOT, "results", "mutants"), exist_ok=True)
    json.dump(listing, open(os.path.join(ROOT, "results", "mutants", "list.json"), "w"), indent=1)
    print(len(listing), "mutants")


if __name__ == "__main__":
    main()
