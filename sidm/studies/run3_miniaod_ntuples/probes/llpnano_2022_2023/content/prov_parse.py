"""Summarise prov_dump.py output: per process of the ProcessHistory, the release, the global tag (process PSet ->
GlobalTag ES source -> globaltag), the number of modules, and the parameters of the LLPNanoAOD-specific producers.
Usage: python3 -I prov_parse.py PREFIX [PREFIX ...]   (PREFIX as given to prov_dump.py)"""
import sys

def top_entries(s):
    """Split a compact PSet '<a=+X(...);b=-Y(...)>' into {name: (sign, type, raw)} at depth 0."""
    assert s[0] == "<" and s[-1] == ">", s[:50]
    body, out, i = s[1:-1], {}, 0
    while i < len(body):
        eq = body.index("=", i)
        name = body[i:eq]
        sign, typ = body[eq + 1], body[eq + 2]
        opener = body[eq + 3]
        assert opener in "({", body[eq:eq + 20]
        closer = ")" if opener == "(" else "}"
        depth, j = 0, eq + 3
        while True:
            c = body[j]
            if c == opener:
                depth += 1
            elif c == closer:
                depth -= 1
                if depth == 0:
                    break
            j += 1
        out[name] = (sign, typ, body[eq + 4:j])
        i = j + 2  # skip ')' and ';'
    return out

def hexs(raw):
    raw = raw.strip('"')
    try:
        return bytes.fromhex(raw).decode()
    except ValueError:
        return raw

def vstring(raw):
    raw = raw.strip("{}")
    return [hexs(x) for x in raw.split(",") if x]

INTEREST = ("DSAMuonTableProducer", "MuonExtendedTableProducer", "MuonVertexTableProducer", "DGLMuonTableProducer",
            "BeamSpotTableProducer", "GenParticlesExtendedTableProducer", "GenParticlesExtendedProducer")

for prefix in sys.argv[1:]:
    psets = {}
    for line in open(prefix + "_psets_raw.txt"):
        pid, blob = line.rstrip("\n").split("\t", 1)
        psets[pid] = blob
    print("=" * 20, prefix)
    for line in open(prefix + "_history.txt"):
        if line.startswith("--"):
            continue
        proc, rel, pid = line.rstrip("\n").split("\t")
        if pid not in psets:
            print("%-6s %-24s pset %s not stored" % (proc, rel, pid)); continue
        top = top_entries(psets[pid])
        gt = "-"
        gkey = next((k for k in top if k.endswith("@GlobalTag")), None)   # ES sources are keyed "Type@label"
        if gkey:
            gtp = top_entries(psets[top[gkey][2]]) if top[gkey][1] == "Q" else top_entries(top[gkey][2])
            gt = hexs(gtp["globaltag"][2]) if "globaltag" in gtp else "?"
        mods = vstring(top["@all_modules"][2]) if "@all_modules" in top else []
        print("%-6s %-24s GT %-40s modules %d" % (proc, rel.strip('"'), gt, len(mods)))
        for m in mods:
            if m not in top:
                continue
            sign, typ, raw = top[m]
            mp = top_entries(psets[raw]) if typ == "Q" else top_entries(raw)
            mtype = hexs(mp["@module_type"][2])
            if mtype in INTEREST:
                params = {k: (hexs(v[2]) if v[1] == "S" else v[2]) for k, v in mp.items() if not k.startswith("@")}
                print("     %s %s pset %s %s" % (mtype, m, raw if typ == "Q" else "(inline)", params))
