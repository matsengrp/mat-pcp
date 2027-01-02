"""Report #169 criteria 1, 3, 4 and 5 for one unit and gene.

Compares a whole-tree PCP table against the per-clade aggregate it replaces.
Standalone, like ``verify_withholding.py``: not wired into the workflow.

The only honest duplication measure is the multiset difference of
``(parent, child)`` pairs.  Two tempting proxies both mislead:

* repeated ``child_name`` in the per-clade aggregate conflates duplication
  with namespace collision -- the per-clade extractions renumber nodes, so
  two unrelated branches can share a name.  At ``upto_2023-01-01`` all 46,199
  repeated-name groups are collisions and none is a duplicate.
* cross-clade ``(parent, child)`` pairs conflate duplication with
  convergence, which is the larger term by far.  Their *count* barely moves
  across the rebuild; their *breadth* does, because a backbone branch that
  was re-extracted into 36 clade subtrees now exists once.  Both are
  reported.

Sequence columns are hashed rather than held: they are full gene nucleotide
sequences, are never printed, and holding them costs several GB.

Usage::

    python workflow/scripts/measure_pcp_duplication.py \
        --whole  results/<tree>_v14/pcps/S/whole/pcps.csv.gz \
        --aggregate results/<tree>_v13/pcps/S/all_pcps.csv.gz
"""

import argparse
import collections
import csv
import gzip
import hashlib


def _h(text):
    """Stable 64-bit digest of a sequence column."""
    return hashlib.blake2b(text.encode(), digest_size=8).digest()


def load(path):
    """Read a PCP table into the summaries the criteria need."""
    rows = 0
    names = collections.Counter()
    pair_size = collections.Counter()
    pair_clades = collections.defaultdict(set)
    name_seqs = collections.defaultdict(set)
    with gzip.open(path, "rt", newline="") as handle:
        for record in csv.DictReader(handle):
            rows += 1
            clade = record.get("clade", "")
            key = (_h(record["parent"]), _h(record["child"]))
            names[record["child_name"]] += 1
            name_seqs[record["child_name"]].add(key)
            pair_size[key] += 1
            pair_clades[key].add(clade)
    return rows, names, name_seqs, pair_size, pair_clades


def describe(tag, path):
    rows, names, name_seqs, pair_size, pair_clades = load(path)

    repeated = {n for n, c in names.items() if c > 1}
    collisions = sum(1 for n in repeated if len(name_seqs[n]) > 1)
    cross_clade = sum(1 for k, c in pair_clades.items() if len(c) > 1)
    widest = max((len(c) for c in pair_clades.values()), default=0)
    within = [
        (k, v) for k, v in pair_size.items()
        if v > 1 and len(pair_clades[k]) == 1
    ]
    within_rows = sum(v for _, v in within)

    print(f"\n--- {tag}  ({path})")
    print(f"  rows                          {rows:>12,}")
    print(f"  distinct child_name           {len(names):>12,}")
    print(f"  child_name repeated   [c1]    {len(repeated):>12,}"
          f"   of which namespace collisions: {collisions:,}")
    print(f"  cross-clade pairs     [c3]    {cross_clade:>12,}"
          f"   widest spans {widest} clades")
    # A header-only table is a real input here -- a gene can have no branch
    # passing QC at an early cutoff -- so guard the shares rather than dividing
    # by a row count that may be zero.
    share = f"{100 * within_rows / rows:.1f}%" if rows else "n/a, 0 rows"
    print(f"  within-clade recurrence [c4]  {within_rows:>12,}"
          f"   over {len(within):,} pairs ({share})")
    return rows, pair_size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--whole", required=True,
                        help="whole-tree PCP table for the unit")
    parser.add_argument("--aggregate", required=True,
                        help="per-clade all_pcps.csv.gz it replaces")
    args = parser.parse_args()

    new_rows, new_pairs = describe("whole tree", args.whole)
    old_rows, old_pairs = describe("per-clade aggregate", args.aggregate)

    only_old = sum(max(0, c - new_pairs.get(k, 0)) for k, c in old_pairs.items())
    only_new = sum(max(0, c - old_pairs.get(k, 0)) for k, c in new_pairs.items())
    delta = new_rows - old_rows

    print("\n  multiset difference of (parent, child)")
    print(f"    duplicate copies removed    {only_old:>12,}")
    print(f"    rows added by re-resolution {only_new:>12,}")
    pct = f", {100 * delta / old_rows:+.2f}%" if old_rows else ""
    print(f"  row count        [c5]  {old_rows:,} -> {new_rows:,}"
          f"  ({delta:+,}{pct})")
    if only_old and old_rows:
        print(f"  duplication was {100 * only_old / old_rows:.3f}%"
              " of the per-clade corpus")


if __name__ == "__main__":
    main()
