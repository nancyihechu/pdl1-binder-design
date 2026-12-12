#!/usr/bin/env python
"""Write the 22 PD-1 contact residues of PD-L1 out in both numbering schemes, for the
movie's selection strings.

The list is READ OUT OF work/blocking/blocking_worker.py, the module the blocking
analysis itself used, and cross-checked against work/8d/epitope_worker.py's copy.  It
is not re-derived from a structure here: Phase 3 defined it once (PD-L1 residues within
5.0 A heavy-atom of PD-1 in 4ZQK) and every later phase has used that same list.

Two schemes are needed because the MD systems do not share one: the MODELLER-completed
4ZQK carries the crystal's author numbering 18-132, while the designs' PD-L1 carries
the design output numbering 1-115.  auth = out + 17, the offset epitope_worker.py
applies as EPITOPE_OUT = {a-17 for a in EPITOPE_AUTH}.
"""
import ast
P5 = "/path/to/PROJECT5"

def grab(path, name):
    for n in ast.walk(ast.parse(open(path).read())):
        if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == name
                                             for t in n.targets):
            return ast.literal_eval(n.value)
    raise SystemExit(f"{name} not found in {path}")

auth = grab(f"{P5}/work/blocking/blocking_worker.py", "EPITOPE_AUTH")
chk = grab(f"{P5}/work/8d/epitope_worker.py", "EPITOPE_AUTH")
assert auth == chk, "the two analyses disagree about the epitope list"
assert len(auth) == 22 and len(set(auth)) == 22
out = [a - 17 for a in auth]
assert min(out) >= 1 and max(out) <= 115, out

p = f"{P5}/work/md/analysis/ndx/epitope_resids.txt"
with open(p, "w") as f:
    f.write("# the 22 PD-1 contact residues of PD-L1, read from "
            "work/blocking/blocking_worker.py EPITOPE_AUTH and cross-checked against "
            "work/8d/epitope_worker.py.  line 1 = 4ZQK author numbering, "
            "line 2 = design output numbering (auth - 17).\n")
    f.write(" ".join(map(str, auth)) + "\n")
    f.write(" ".join(map(str, out)) + "\n")
print(f"wrote {p}")
print("  auth:", " ".join(map(str, auth)))
print("  out :", " ".join(map(str, out)))
