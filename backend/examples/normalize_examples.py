"""Runnable demo of the core normalization step.

From backend/:
    python examples/normalize_examples.py            # offline, toy reference
    python examples/normalize_examples.py --online   # also real GRCh38 variants
    python examples/normalize_examples.py --online --fasta /path/GRCh38.fa
    python examples/normalize_examples.py "17-43045712-G-A"   # your own inputs
    python examples/normalize_examples.py --build GRCh37 "11-5248232-T-A"   # lifted to GRCh38
"""

import argparse
import os
import sys
from collections import OrderedDict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from normalization import FastaReference, NormalizationError, normalize  # noqa: E402

HERE = os.path.dirname(__file__)


def read_cases(path):
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                group, text = line.rstrip("\n").split("\t", 1)
                yield group, text


def shown(text):
    return text.replace("\t", " | ")


def run(cases, summary=True, **kw):
    groups = OrderedDict()
    for group, text in cases:
        try:
            result = normalize(text, **kw)
            keys = [f"{v.build}:{v.variant_id}" for v in result]
            notes = [w for v in result for w in v.warnings]
            notes += [f"lifted over from {v.lifted_from}" for v in result if v.lifted_from]
            print(f"  {shown(text):<36} -> {', '.join(keys)}")
            for note in notes:
                print(f"  {'':<36}    ! {note}")
            groups.setdefault(group, set()).update(keys)
        except NormalizationError as exc:
            print(f"  {shown(text):<36} -> ERROR {exc}")
            groups.setdefault(group, set()).add("ERROR")
    ok = True
    if not summary:
        return ok
    print()
    for group, keys in groups.items():
        if group == "multiallelic":
            print(f"  {'split':<9} {group} into {len(keys)} variants")
            continue
        same = len(keys) == 1 and "ERROR" not in keys
        ok &= same
        print(f"  {'same key' if same else 'DIFFERS':<9} {group}")
    return ok


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("variants", nargs="*", help="normalize these instead of the example files")
    parser.add_argument("--online", action="store_true", help="also run real GRCh38 variants via Ensembl/VariantValidator")
    parser.add_argument("--fasta", help="local GRCh38 FASTA to use instead of Ensembl for sequence")
    parser.add_argument("--build", default="GRCh38", help="build of the inputs; output is always GRCh38")
    args = parser.parse_args()

    real_ref = FastaReference(args.fasta, "GRCh38") if args.fasta else None

    if args.variants:
        run((("input", v) for v in args.variants), summary=False, build=args.build, reference=real_ref)
        return 0

    print("Offline examples on the toy reference:\n")
    toy = FastaReference(os.path.join(HERE, "toy_reference.fa"), build="toy")
    ok = run(read_cases(os.path.join(HERE, "toy_variants.txt")), reference=toy, allow_remote=False)

    if args.online:
        print("\nReal variants on GRCh38 (remote lookups):\n")
        run(read_cases(os.path.join(HERE, "real_variants.txt")), reference=real_ref)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
