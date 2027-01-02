#!/usr/bin/env python3
"""Explain every sequence difference between a whole-tree and a per-clade PCP
table, keyed by descendant leaf set (#169, criterion 10).

Before #169, PCPs were extracted once per clade, from that clade's own subtree.
They are now extracted once per unit, from one tree holding every clade. The
two tables should describe the same branches carrying the same sequences,
*except* where extraction collapsed differently -- a clade's subtree drops
every leaf outside that clade, so it merges runs of branches the whole tree
keeps apart, and a merged branch carries the union of the mutations of the
branches it absorbed.

This reports every branch whose sequences differ between the two, and
attributes each difference. It is a diagnostic, not a gate, and it must never
assert that one corpus is a subset of the other: ``OUTPUT_SCHEMA.md:191``
records that a collapsed unifurcation has its mutations merged onto the
surviving branch, so the tables differ in *both* directions by construction.

**Branches are matched by leaf set, never by name.** Node ids are assigned per
extraction, so the same name means different branches in different trees: on
the public tree 21,943 internal ``(parent_name, child_name)`` pairs occur in
more than one clade and 21,942 of them carry different child sequences. What
survives an extraction is the leaves, so a branch is identified here by the set
of that clade's leaves at or below its child -- which is exactly the key the
withheld set is projected on (``verify_withholding.py``).

A whole-tree branch may match several clade-subtree branches, or none:

* **none** -- the branch is below the clade's root in the whole tree but its
  leaf set is empty within the clade, or it was dropped by a filter on one side
  only. Reported, not attributed to collapse.
* **one, sequences equal** -- the ordinary case.
* **one, sequences differ** -- attributed to collapse when the clade-subtree
  branch spans a run of whole-tree branches carrying the same leaf set, i.e.
  when the whole tree has more than one branch on that key.
* **several** -- the clade subtree kept a chain the whole tree merged, or the
  reverse. Reported as a chain.

Usage::

    compare_to_per_clade_pcps.py --whole-tree <nwk> --whole-pcps <csv.gz>
        --clade-trees <dir> --clade-pcps <dir> --gene S [--clades 19A 20A]

``--whole-tree`` and ``--clade-trees`` must be Newick written from the same
``.pb`` files the PCP tables came from; re-extracting renames nodes.
"""
import argparse
import array
import csv
import gzip
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_withholding import parse_newick, leaf_sets, log  # noqa: E402

SEED = 20260101


def leaf_key(parent, n, name_of, leaf_id):
    """``node name -> (count, xor-hash)`` of the tagged leaves at or below it.

    The hash stands in for the set, as in ``verify_withholding``: two nodes
    carry the same leaves iff they agree on both, to within a 64-bit collision.
    Materializing the sets instead costs more memory than the tree and makes
    this unrunnable on a 10M-node tree, which is the only size where the
    question is interesting.

    Nodes tagged with no leaf are omitted: within this clade they carry nothing,
    so there is nothing to match them to.
    """
    cnt, xor = leaf_sets(parent, n, leaf_id)
    return {
        name_of[i]: (cnt[i], xor[i])
        for i in range(n)
        if cnt[i] and i in name_of
    }


def read_pcps(path, clade=None):
    """``child_name -> (parent, child)``, optionally for one clade only."""
    rows = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for r in csv.DictReader(fh):
            if clade is not None and r.get("clade") != clade:
                continue
            rows[r["child_name"]] = (r["parent"], r["child"])
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--whole-tree", required=True, help="whole-tree Newick")
    p.add_argument("--whole-pcps", required=True, help="whole-tree all_pcps.csv.gz")
    p.add_argument("--clade-trees", required=True, help="dir of {clade}_tree.nwk")
    p.add_argument("--clade-pcps", required=True, help="dir of {clade}_pcps.csv.gz")
    p.add_argument("--clades", nargs="*", default=None, help="default: all found")
    args = p.parse_args()

    clades = args.clades
    if not clades:
        clades = sorted(
            f[: -len("_pcps.csv.gz")]
            for f in os.listdir(args.clade_pcps)
            if f.endswith("_pcps.csv.gz") and not f.startswith("all_")
            and not f.endswith("_dasm_ready.csv.gz")
        )
    log(f"{len(clades)} clade(s): {clades[:6]}{' ...' if len(clades) > 6 else ''}")

    # Parse the whole tree once. It is the expensive object -- 479 MB of
    # Newick and 10.2M nodes on the public tree -- and nothing about it changes
    # per clade; only which leaves are tagged does.
    log("parsing the whole tree")
    w_par, _w_leaf, w_lab, w_n = parse_newick(args.whole_tree, wanted=None)
    w_name_of = {i: nm for nm, i in w_lab.items()}
    log(f"  {w_n:,} nodes")

    tot = dict(matched=0, equal=0, collapse=0, chain=0, unmatched_whole=0,
               unmatched_clade=0, unexplained=0, w_key_no_peer=0,
               c_key_no_peer=0, w_rows=0, c_rows=0,
               w_rows_matched=0, c_rows_matched=0)
    unexplained = []

    for clade in clades:
        ctree = os.path.join(args.clade_trees, f"{clade}_tree.nwk")
        cpcp = os.path.join(args.clade_pcps, f"{clade}_pcps.csv.gz")
        if not (os.path.exists(ctree) and os.path.exists(cpcp)):
            log(f"{clade}: no tree or no per-clade PCPs, skipped")
            continue

        c_par, c_isleaf, c_lab, c_n = parse_newick(ctree, wanted=None)
        c_name_of = {i: nm for nm, i in c_lab.items()}
        # One id per leaf of the clade subtree, shared by both trees so the
        # hashes are comparable. A leaf the whole tree does not carry simply
        # never gets tagged there.
        rnd = random.Random(SEED)
        c_leaf_ids = {}
        w_leaf_ids = {}
        for i in range(c_n):
            if c_isleaf[i] and i in c_name_of:
                nm = c_name_of[i]
                rid = rnd.getrandbits(63)
                c_leaf_ids[i] = rid
                j = w_lab.get(nm)
                if j is not None:
                    w_leaf_ids[j] = rid

        c_sets = leaf_key(c_par, c_n, c_name_of, c_leaf_ids)
        w_sets = leaf_key(w_par, w_n, w_name_of, w_leaf_ids)
        c_rows = read_pcps(cpcp)
        w_rows = read_pcps(args.whole_pcps, clade=clade)

        # Key both sides by leaf set. Several nodes can share one key, which is
        # the chain case and why the values are lists.
        w_by_key, c_by_key = {}, {}
        for name, seqs in w_rows.items():
            k = w_sets.get(name)
            if k is not None:
                w_by_key.setdefault(k, []).append((name, seqs))
            else:
                tot["unmatched_whole"] += 1
        for name, seqs in c_rows.items():
            k = c_sets.get(name)
            if k is not None:
                c_by_key.setdefault(k, []).append((name, seqs))
            else:
                tot["unmatched_clade"] += 1

        tot["w_rows"] += len(w_rows)
        tot["c_rows"] += len(c_rows)
        # A key on one side with no counterpart on the other is not a failure,
        # but it has to be counted: without it the row totals do not close and
        # a whole class of difference could hide in the gap.
        for k, wlist in w_by_key.items():
            if k not in c_by_key:
                tot["w_key_no_peer"] += len(wlist)
        for k, clist in c_by_key.items():
            if k not in w_by_key:
                tot["c_key_no_peer"] += len(clist)

        n_eq = n_col = n_ch = n_un = 0
        for k, wlist in w_by_key.items():
            clist = c_by_key.get(k)
            if clist is None:
                continue
            tot["matched"] += 1
            # matched/equal/collapse/chain count KEYS; these count the ROWS
            # behind them. A chain key holds more than one row on at least one
            # side, so the two are not interchangeable and mixing them in one
            # accounting leaves rows unattributed.
            tot["w_rows_matched"] += len(wlist)
            tot["c_rows_matched"] += len(clist)
            if len(wlist) > 1 or len(clist) > 1:
                # A chain: one side kept branches the other merged. The merged
                # branch ends where the deepest kept one ends, so *some* row on
                # this key must share its child sequence. Checking that is what
                # makes "chain" an explanation rather than a bucket to drop
                # things in -- without it a chain key could hide any difference.
                w_children = {seq[1] for _, seq in wlist}
                c_children = {seq[1] for _, seq in clist}
                if w_children & c_children:
                    n_ch += 1
                else:
                    n_un += 1
                    if len(unexplained) < 20:
                        unexplained.append((clade, k, "chain, no shared child"))
                continue
            (_, wseq), (_, cseq) = wlist[0], clist[0]
            if wseq == cseq:
                n_eq += 1
            else:
                # One node on each side, different sequences. Collapse explains
                # this only when the clade subtree merged a run whose
                # intermediate branches the whole-tree table filtered out: the
                # merged branch then ends on the same child and starts higher,
                # so the CHILD must agree and only the parent may differ.
                #
                # Do NOT test that the four sequences have equal length. They
                # are fixed-length gene slices, so that holds for every row of
                # every table and the test can never fail -- an earlier
                # revision used it and reported "0 unexplained" as a constant.
                # A single substituted base in a child sequence passed it.
                if wseq[1] == cseq[1] and wseq[0] != cseq[0]:
                    n_col += 1
                else:
                    n_un += 1
                    if len(unexplained) < 20:
                        unexplained.append((clade, k, "child sequences differ"))
        tot["equal"] += n_eq
        tot["collapse"] += n_col
        tot["chain"] += n_ch
        tot["unexplained"] += n_un
        log(f"{clade}: whole {len(w_rows):,} / per-clade {len(c_rows):,} row(s); "
            f"{n_eq:,} equal, {n_col:,} differ, {n_ch:,} chain, {n_un:,} unexplained")

    print()
    print("Criterion 10 -- whole-tree against per-clade, keyed by leaf set")
    print(f"  branches matched on a leaf set        {tot['matched']:,}")
    print(f"    sequences equal                     {tot['equal']:,}")
    print(f"    sequences differ, one-to-one        {tot['collapse']:,}")
    print(f"    chain (one side merged the other)   {tot['chain']:,}")
    print(f"    UNEXPLAINED (must be 0)             {tot['unexplained']:,}")
    print(f"  whole-tree rows with no leaf-set key  {tot['unmatched_whole']:,}")
    print(f"  per-clade rows with no leaf-set key   {tot['unmatched_clade']:,}")
    print(f"  whole-tree rows keyed, no counterpart {tot['w_key_no_peer']:,}")
    print(f"  per-clade rows keyed, no counterpart  {tot['c_key_no_peer']:,}")
    print()
    print("  row accounting (the counts above are keys, not rows)")
    for side, matched, unkeyed, no_peer, total in (
        ("whole    ", tot["w_rows_matched"], tot["unmatched_whole"],
         tot["w_key_no_peer"], tot["w_rows"]),
        ("per-clade", tot["c_rows_matched"], tot["unmatched_clade"],
         tot["c_key_no_peer"], tot["c_rows"]),
    ):
        got = matched + unkeyed + no_peer
        mark = "ok" if got == total else f"UNATTRIBUTED {total - got:,}"
        print(f"    {side} {matched:>10,} on matched keys"
              f" + {unkeyed:>7,} unkeyed"
              f" + {no_peer:>7,} keyed but unpaired"
              f" = {got:>10,} of {total:,}  [{mark}]")
    if unexplained:
        print(f"  first unexplained: {unexplained[:3]}")
    return 1 if tot["unexplained"] else 0


if __name__ == "__main__":
    sys.exit(main())
