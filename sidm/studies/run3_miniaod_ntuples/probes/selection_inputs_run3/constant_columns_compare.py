"""Branches that constant_columns.py lists for file A and that file B has without listing them.

With A an EXONanoAOD-format file and B an LLPNanoAOD file of a comparable sample, this gives the columns that
hold one value in the new format and vary in the old one, the shape of a column that is declared and not filled,
and the columns that are constant in both with different values.

usage: python -I constant_columns_compare.py FILE_A OUTPUT_A.txt FILE_B OUTPUT_B.txt
"""
import sys

import uproot


def listed(path):
    rows, mode = {}, None
    for line in open(path):
        if line[:1].isalpha():
            mode = None if line.startswith(("file", "events", "not judged")) else line.split("(")[0].strip()
        elif mode and line.startswith("  "):
            parts = line.split()
            rows[parts[0]] = f"{mode}: " + " ".join(parts[1:])
    return rows


def main(file_a, out_a, file_b, out_b):
    rows_a, rows_b = listed(out_a), listed(out_b)
    keys_a, keys_b = set(uproot.open(file_a)["Events"].keys()), set(uproot.open(file_b)["Events"].keys())
    both = sorted(b for b in rows_a if b in keys_b and b not in rows_b)
    print(f"A {file_a}\nB {file_b}")
    print(f"listed for A: {len(rows_a)}; of these, present in B: {sum(b in keys_b for b in rows_a)}; listed for B too: "
          f"{sum(b in rows_b for b in rows_a)}; present in B and not listed there: {len(both)}")
    for b in both:
        print(f"  {b:<46}{rows_a[b]}")
    differ = sorted(b for b in rows_a if b in rows_b and rows_a[b].startswith("constant")
                    and rows_b[b].startswith("constant") and rows_a[b].split()[-1] != rows_b[b].split()[-1])
    print(f"\nconstant in both with different values ({len(differ)}): branch, value in A, value in B")
    for b in differ:
        print(f"  {b:<46}{rows_a[b].split()[-1]:>12}{rows_b[b].split()[-1]:>12}")
    only_a = sorted(b for b in rows_a if b not in keys_b)
    print(f"\nlisted for A and absent from B ({len(only_a)}): " + ", ".join(only_a))


if __name__ == "__main__":
    main(*sys.argv[1:5])
