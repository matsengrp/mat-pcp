#!/usr/bin/env python3
"""Check that a cutoff's withheld branch set leaks nothing (#169, criterion 2).

The holdout is defined once, on the global tree: the branches on a root-to-target
path, where the targets are the sampled leaves plus every Nextstrain clade
founder. Each cutoff tree is an induced subtree of that global tree, so a
withheld branch may survive, vanish, or merge with its neighbours. Node ids do
not survive either (#162), so the branch is found again by what it still has
below it.

Write ``Lg(node)`` for the leaves at or below a node in the **global** tree and
``Lc(node)`` for the same in the **cutoff** tree; a leaf counts as being at
itself. For a withheld branch whose foot is ``F``, let ``S`` be ``Lg(F)`` kept to
the leaves the cutoff tree actually contains. Empty ``S`` means the branch is not
in this tree at all. Otherwise every cutoff node ``N`` with ``Lc(N) == S`` has
its incoming branch withheld -- every one of them, because a unifurcating chain
puts several nodes on the same leaf set and only taking all of them withholds
the whole evolutionary segment.

``S`` is the intersection with the cutoff tree's own leaves, never "collected at
or before T". The two differ: ``select_for_cutoff`` is date-truncated and *then*
tree-checked, ``matUtils`` drops a handful of requested samples silently, and a
clade under ``min_clade_size`` contributes none. Using dates as the proxy would
leave ``S`` holding a leaf no cutoff node holds, nothing would match, and the
branch would quietly stay in training.

So a non-empty ``S`` with no match is a hard failure, never a skip, and this
script is what asserts it. It also checks the result against an oracle built the
other way round -- tracing targets to the root inside the cutoff tree itself --
which is an independent computation rather than a restatement of the rule.

Runs standalone against two Newick files; ``--help`` has the arguments. Produce
them with ``matUtils extract -i <tree.pb> -t <out.nwk>`` and the clade table with
``matUtils extract -i <tree.pb> -C <out.tsv>``.

``-C`` ignores ``-s``: asking for a pruned tree and a clade table in one call
writes the *input* tree's annotations, node ids and all. A cutoff tree must be
written as a ``.pb`` first and annotated in a second call against that file.
"""

import argparse
import array
import random
import re
import sys
import time

NEXTSTRAIN = re.compile(r"^([0-9]{2}[A-Z])( |$)")
STRUCT = re.compile(r"[(),;]")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--global-tree", required=True, help="global tree, Newick")
    p.add_argument("--cutoff-tree", required=True, help="cutoff tree, Newick")
    p.add_argument("--global-clades", required=True, help="matUtils -C on the global tree")
    p.add_argument("--cutoff-clades", required=True, help="matUtils -C on the cutoff tree")
    p.add_argument("--targets", required=True, help="sampled leaf names, one per line")
    p.add_argument("--seed", type=int, default=20260101, help="leaf-hash seed")
    return p.parse_args()


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def parse_newick(path: str, wanted: set[str] | None = None):
    """Return ``(parent, is_leaf, label_of, n)`` for a Newick file.

    Node indices are assigned in post-order, so every node's children have a
    strictly smaller index than it does -- which is what lets the leaf-set pass
    below be a single ascending loop. ``label_of`` maps a label in ``wanted`` to
    its index, or every label when ``wanted`` is None.
    """
    with open(path) as fh:
        text = fh.read()
    parent = array.array("i")
    is_leaf = bytearray()
    label_of: dict[str, int] = {}

    def new_node(lab: str, leaf: bool) -> int:
        i = len(parent)
        parent.append(-1)
        is_leaf.append(1 if leaf else 0)
        if lab and (wanted is None or lab in wanted):
            label_of[lab] = i
        return i

    stack: list[list[int]] = [[]]
    pos = 0
    prev_close = False
    last_internal = -1
    for m in STRUCT.finditer(text):
        at = m.start()
        ch = text[at]
        lab = text[pos:at].split(":", 1)[0].strip()
        pos = at + 1
        if prev_close:
            # The segment after a ')' labels the internal node it just closed.
            if lab and (wanted is None or lab in wanted):
                label_of[lab] = last_internal
        elif lab:
            stack[-1].append(new_node(lab, True))
        if ch == "(":
            stack.append([])
        elif ch == ")":
            kids = stack.pop()
            last_internal = new_node("", False)
            for k in kids:
                parent[k] = last_internal
            stack[-1].append(last_internal)
        elif ch == ";":
            break
        prev_close = ch == ")"
    n = len(parent)
    assert parent[n - 1] == -1, "the last post-order node is not the root"
    return parent, is_leaf, label_of, n


def leaf_sets(parent: array.array, n: int, leaf_id: dict[int, int]):
    """``(count, xor-hash)`` of the tagged leaves at or below each node.

    The hash stands in for the set itself: two nodes carry the same leaves iff
    they agree on both, to within a 64-bit collision. One ascending pass
    suffices because post-order puts every child before its parent.
    """
    cnt = array.array("i", bytes(4 * n))
    xor = array.array("q", bytes(8 * n))
    for i, rid in leaf_id.items():
        cnt[i] = 1
        xor[i] = rid
    for i in range(n):
        p = parent[i]
        if p >= 0:
            cnt[p] += cnt[i]
            xor[p] ^= xor[i]
    return cnt, xor


def ancestors_or_self(parent: array.array, targets) -> bytearray:
    """Mark every node at or above a target; the branch above each is withheld."""
    marked = bytearray(len(parent))
    for t in targets:
        i = t
        while i >= 0 and not marked[i]:
            marked[i] = 1
            i = parent[i]
    return marked


def read_founders(path: str) -> dict[str, str]:
    """Nextstrain clade -> its annotated root node, from ``matUtils -C``.

    The labels are not spelled consistently between extractions: the same clade
    is ``20I (Alpha)`` in one table and ``20I`` in another, so match on the code
    and drop whatever follows it.
    """
    founders: dict[str, str] = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            m = NEXTSTRAIN.match(parts[0])
            if m:
                founders[m.group(1)] = parts[1]
    return founders


def main() -> int:
    args = parse_args()

    log("parsing the cutoff tree")
    c_par, c_isleaf, c_lab, c_n = parse_newick(args.cutoff_tree)
    c_root = c_n - 1
    c_leaf_names = {lab: i for lab, i in c_lab.items() if c_isleaf[i]}
    log(f"  {c_n:,} nodes, {sum(c_isleaf):,} leaves")

    rng = random.Random(args.seed)
    rid = {nm: rng.getrandbits(63) for nm in c_leaf_names}

    sampled = [l.strip() for l in open(args.targets) if l.strip()]
    founders = read_founders(args.global_clades)
    log(f"targets: {len(sampled):,} sampled leaves, {len(founders)} clade founders")

    log("parsing the global tree")
    wanted = set(c_leaf_names) | set(sampled) | set(founders.values())
    g_par, g_isleaf, g_lab, g_n = parse_newick(args.global_tree, wanted)
    log(f"  {g_n:,} nodes")

    missing = [nm for nm in c_leaf_names if nm not in g_lab]
    assert not missing, f"{len(missing)} cutoff leaves are absent from the global tree"
    n_miss_leaf = sum(1 for s in sampled if s not in g_lab)
    n_miss_f = sum(1 for nd in founders.values() if nd not in g_lab)
    log(f"  absent from the global tree: {n_miss_leaf} sampled leaves, {n_miss_f} founders")

    targets = [g_lab[s] for s in sampled if s in g_lab]
    targets += [g_lab[nd] for nd in founders.values() if nd in g_lab]

    log("marking root-to-target paths in the global tree")
    g_marked = ancestors_or_self(g_par, targets)
    g_root = g_n - 1
    feet = [i for i in range(g_n) if g_marked[i] and i != g_root]
    log(f"  {len(feet):,} withheld global branches")

    log("computing S, then Lc for every cutoff node")
    g_cnt, g_xor = leaf_sets(g_par, g_n, {g_lab[nm]: rid[nm] for nm in c_leaf_names})
    c_cnt, c_xor = leaf_sets(c_par, c_n, {i: rid[nm] for nm, i in c_leaf_names.items()})
    index: dict[tuple[int, int], list[int]] = {}
    for i in range(c_n):
        index.setdefault((c_cnt[i], c_xor[i]), []).append(i)

    log("projecting")
    absent = 0
    unmatched: list[int] = []
    withheld: set[int] = set()
    foot_of: dict[int, list[int]] = {}
    match_hist: dict[int, int] = {}
    for f in feet:
        key = (g_cnt[f], g_xor[f])
        if key[0] == 0:
            absent += 1
            continue
        hits = index.get(key)
        if not hits:
            unmatched.append(f)
            continue
        match_hist[len(hits)] = match_hist.get(len(hits), 0) + 1
        for nd in hits:
            if nd != c_root:
                withheld.add(nd)
                foot_of.setdefault(nd, []).append(f)

    log("building the independent cutoff-tree oracle")
    c_founders = read_founders(args.cutoff_clades)
    o_targets = [c_leaf_names[s] for s in sampled if s in c_leaf_names]
    n_leaf_t = len(o_targets)
    o_f = [c_lab[nd] for nd in c_founders.values() if nd in c_lab]
    o_targets += o_f
    log(f"  {n_leaf_t} surviving sampled leaves, "
        f"{len(o_f)} of {len(c_founders)} cutoff founders resolved")
    o_marked = ancestors_or_self(c_par, o_targets)
    oracle = {i for i in range(c_n) if o_marked[i] and i != c_root}
    # Split the oracle so a leak can be attributed.  A leaf target means the
    # same node in both trees, so a leak on a leaf path is a defect in the
    # rule.  A founder target does not: the cutoff tree annotates the clade at
    # the MRCA of the members it still has, which need not be where the global
    # founder projects, so a leak reachable only from a founder is a
    # disagreement between two definitions of the target.
    l_marked = ancestors_or_self(c_par, o_targets[:n_leaf_t])
    leaf_oracle = {i for i in range(c_n) if l_marked[i] and i != c_root}

    # A branch the oracle cannot see is withheld because the target below it did
    # not survive the cutoff -- backbone heading toward a clade that emerges
    # later, which is the part of the holdout the oracle is blind to by
    # construction. Confirm that is the whole of the difference.
    g_surv = bytearray(g_n)
    for nm in sampled:
        if nm in c_leaf_names and nm in g_lab:
            i = g_lab[nm]
            while i >= 0 and not g_surv[i]:
                g_surv[i] = 1
                i = g_par[i]
    leaked = oracle - withheld
    leaked_leaf = leaf_oracle - withheld
    leaked_founder_only = leaked - leaked_leaf
    extra = withheld - oracle
    vanished_only = sum(
        1 for nd in extra if not any(g_surv[f] for f in foot_of.get(nd, ()))
    )

    print("\n" + "=" * 64)
    print(f"global branches on a root-to-target path  : {len(feet):,}")
    print(f"  absent at the cutoff (S empty)          : {absent:,}")
    print(f"  with a non-empty S                      : {len(feet) - absent:,}")
    print(f"    unmatched       (must be 0)           : {len(unmatched):,}")
    print(f"  cutoff nodes matched per foot           : {dict(sorted(match_hist.items()))}")
    print(f"cutoff branches withheld                  : {len(withheld):,}")
    print(f"cutoff branches an oracle path reaches    : {len(oracle):,}")
    print(f"  oracle branches not withheld (must be 0): {len(leaked):,}")
    print(f"    on a sampled-leaf path  (a real leak)  : {len(leaked_leaf):,}")
    print(f"    reachable only from a founder          : {len(leaked_founder_only):,}")
    print(f"  withheld beyond the oracle              : {len(extra):,}")
    print(f"    leading only to a vanished target     : {vanished_only:,}")
    print("=" * 64)
    ok = not unmatched and not leaked and vanished_only == len(extra)
    print("CRITERION 2: PASS" if ok else "CRITERION 2: FAIL")
    if unmatched:
        print("  unmatched feet (global index):", unmatched[:5])
    if leaked:
        print("  leaked branches (cutoff child index):", sorted(leaked)[:5])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
