"""frozen_test/tools/g_vs_ref.py run with the segment-count correction on both sides: the reference compared with
itself (control of the comparison; must give 100%). The tool is imported unchanged; only its reader is called with
nseg_ceil6=True for the second side as well.

usage: python vs_ref_self.py TOOLS_DIR TAG --ref REF.root ... --g REF.root ... --ref-nseg-ceil6
"""
import sys

sys.path.insert(0, sys.argv.pop(1))
import g_vs_ref as gv

_load = gv.load
gv.load = lambda files, *a: _load(files, *a[:4], True)
gv.main()
