#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
obj=$(mktemp -d)
trap 'rm -rf -- "$obj"' EXIT
export LEAN_PATH="$obj:${LEAN_PATH:-}"
export LEAN_NUM_THREADS=1
lean --version | grep -F 'version 4.33.1'
(cd "$src" && sha256sum *.lean README.md verify.sh)
for mod in EarlyCut Escape GuardCut EscapeRank; do
    lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true \
        -R "$src" -o "$obj/$mod.olean" "$src/$mod.lean" 2>&1 | tee "$obj/$mod.log"
    leanchecker -v "$mod"
done
python3 -IB - "$src" "$obj" <<'PY'
from pathlib import Path
import sys,re
src,obj=map(Path,sys.argv[1:])
for mod,n in [('EarlyCut',9),('Escape',4),('GuardCut',1),('EscapeRank',11)]:
    ns='Review.GuardCut' if mod=='GuardCut' else 'EarlyCut'
    source=(src/(mod+'.lean')).read_text()
    wanted=re.findall(r'^#print axioms (\w+)$',source,re.M)
    names=re.findall(r'^theorem (\w+)',source,re.M)
    lines=(obj/(mod+'.log')).read_text().splitlines()
    if len(wanted)!=n or sorted(set(wanted))!=sorted(names) or len(lines)!=n:
        raise ValueError((mod,lines))
    for line,name in zip(lines,wanted):
        stem=repr(ns+'.'+name)
        if line==stem+' does not depend on any axioms':
            continue
        m=re.fullmatch(re.escape(stem)+r' depends on axioms: \[(.*)\]',line)
        if m is None or not set(m[1].split(', '))<={'propext','Quot.sound','Classical.choice'}:
            raise ValueError(line)
print('Verified 4 modules and 25 theorem audits')
PY
