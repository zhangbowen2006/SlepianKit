"""Count authored production MoonBit physical SLOC. Supports work trees and frozen Git refs.
Whitespace/comments, tests, examples, generated interfaces, tools, CI, web hosts, dependencies
and build products never count. Also reports non-delimiter lines as a formatting sensitivity.
"""
import argparse, collections, json, os, re, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXCLUDED = {"_build","target","docs","examples","tests","test","bench","benches","tools","licenses","third_party","vendor","cmd","fixtures","generated","demo"}
def keep(name):
    p = Path(name)
    return (p.suffix == ".mbt" and not p.name.endswith(("_test.mbt","_wbtest.mbt","_bbtest.mbt","_bench.mbt"))
            and not any(part in EXCLUDED or part.startswith(".") for part in p.parts))

def sloc(src):
    physical = substantial = depth = 0
    for line in src.splitlines():
        out=[]; i=0; quoted=None
        while i<len(line):
            c=line[i]; two=line[i:i+2]
            if depth:
                if two=="/*": depth+=1; i+=2
                elif two=="*/": depth-=1; i+=2
                else: i+=1
            elif quoted:
                out.append(c); i+=1
                if c=="\\" and i<len(line): out.append(line[i]); i+=1
                elif c==quoted: quoted=None
            elif two=="//": break
            elif two=="/*": depth=1; i+=2
            elif two in ("#|","$|"): out.append(line[i:]); break
            else:
                out.append(c); i+=1
                if c in ('"',"'"): quoted=c
        code="".join(out).strip()
        if code:
            physical+=1
            substantial+=bool(re.search(r"[^\s(){}\[\],;]",code))
    return physical,substantial

def report(root, ref=None):
    def git(*args): return subprocess.check_output(["git","-C",str(root),*args])
    if ref:
        names=[x.decode() for x in git("ls-tree","-rz","--name-only",ref).split(b"\0") if x]
        get=lambda n:git("show",ref+":"+n).decode("utf-8-sig")
    else:
        names=[]
        for folder, dirs, entries in os.walk(root):
            dirs[:] = [d for d in dirs if d not in EXCLUDED and not d.startswith(".")]
            names.extend((Path(folder)/name).relative_to(root).as_posix()
                         for name in entries if name.endswith(".mbt"))
        get=lambda n:(root/n).read_text(encoding="utf-8-sig")
    files={n:sloc(get(n)) for n in sorted(names) if keep(n)}
    groups=collections.defaultdict(lambda:[0,0])
    for n,(a,b) in files.items():
        g=n.split("/")[0] if "/" in n else "core"
        groups[g][0]+=a; groups[g][1]+=b
    return {"files":len(files),"physical_sloc":sum(a for a,b in files.values()),
            "without_delimiter_only_lines":sum(b for a,b in files.values()),
            "by_package":dict(sorted(groups.items())),"by_file":files}
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=ROOT);ap.add_argument("--ref")
    ap.add_argument("--report",type=Path)
    a=ap.parse_args(); r=report(a.root.resolve(),a.ref)
    js=json.dumps(r,indent=2)
    if a.report:a.report.write_text(js+"\n",encoding="utf8")
    print(js)
