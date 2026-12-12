"""Which of the branches listed by constant_columns.py the selection code names.

A branch Collection_field is kept when the code builds objects from the collection (events.Collection or
evts.Collection in definitions/objects.py, definitions/cuts.py or tools/sidm_processor.py) and the field appears
as a word in definitions/*.py, tools/*.py (tests and the file census left out) or configs/selections.yaml. A short
field name (t, ndof) can match a word that belongs to another object: read the lines it reports.

usage: python -I constant_columns_in_code.py SIDM_DIR OUTPUT.txt [OUTPUT.txt ...]
       SIDM_DIR is the sidm directory of a checkout of the analysis code.
"""
import collections
import glob
import os
import re
import sys

HEADS = {"constant": "constant", "one value besides": "default or one value", "nearly": "nearly constant"}


def main(sidm_dir, outputs):
    def text(rel):
        with open(os.path.join(sidm_dir, rel)) as f:
            return f.read()

    builders = "".join(text(rel) for rel in ("definitions/objects.py", "definitions/cuts.py", "tools/sidm_processor.py"))
    collections_read = sorted(set(re.findall(r"\bev(?:en)?ts\.([A-Za-z0-9]+)", builders)))
    code = {}
    for pattern in ("definitions/*.py", "tools/*.py", "configs/selections.yaml"):
        for path in sorted(glob.glob(os.path.join(sidm_dir, pattern))):
            name = os.path.relpath(path, sidm_dir)
            if "test_" not in name and "file_census" not in name:
                code[name] = text(name)
    assert any(re.search(r"\btrkNumPixelHits\b", c) for c in code.values()), "the code does not name trkNumPixelHits"

    flagged = collections.defaultdict(dict)
    for path in outputs:
        tag, mode = os.path.basename(path)[:-4], None
        for line in open(path):
            for head, label in HEADS.items():
                if line.startswith(head):
                    mode = label
            if line.startswith("not judged"):
                mode = None
            if mode and line.startswith("  "):
                parts = line.split()
                flagged[parts[0]][tag] = f"{mode}: " + " ".join(parts[2:])
    in_collections = [b for b in sorted(flagged) if b.partition("_")[0] in collections_read and b.partition("_")[2]]
    print(f"collections the code builds objects from: {', '.join(collections_read)}")
    print(f"branches listed in at least one of {len(outputs)} files: {len(flagged)}; in those collections: {len(in_collections)}")
    named = []
    for branch in in_collections:
        word = re.compile(r"\b" + re.escape(branch.partition("_")[2]) + r"\b")
        files = [name for name, c in code.items() if word.search(c)]
        if files:
            named.append((branch, files))
    print(f"with the field named in the code: {len(named)}\n")
    for branch, files in named:
        print(f"{branch}\n    code: {', '.join(files)}")
        for tag, what in flagged[branch].items():
            print(f"    {tag}: {what}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
