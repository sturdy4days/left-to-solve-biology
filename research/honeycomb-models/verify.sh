#!/usr/bin/env bash
set -euo pipefail
src=$(cd -- "$(dirname -- "$0")" && pwd)
if (( $# < 1 || $# > 2 )); then
    echo "Usage: bash verify.sh INPUTS [--fetch]" >&2
    exit 2
fi
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
lean --version | grep -F 'version 4.33.1'
(cd "$src" && sha256sum README.md *.lean models.py verify.sh)
python3 -IB "$src/models.py" "$1" "$tmp" "${@:2}"
cp "$src"/{HoneyMaps,HoneyPlay}.lean "$tmp/"
export LEAN_PATH="$tmp:${LEAN_PATH:-}"
for mod in HoneyInputs HoneyMaps HoneyPlay; do
    lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false -R "$tmp" \
        -o "$tmp/$mod.olean" "$tmp/$mod.lean" 2>&1 | tee "$tmp/$mod.log"
    leanchecker -v "$mod"
done
python3 -IB - "$tmp" <<'PY'
from pathlib import Path
import re,sys
root=Path(sys.argv[1])
for mod,n in [('HoneyInputs',0),('HoneyMaps',10),('HoneyPlay',15)]:
    lines=(root/(mod+'.log')).read_text().splitlines()
    prints=(root/(mod+'.lean')).read_text()
    theorems=re.findall(r'^#print axioms (\S+)$',prints,re.M)
    if len(set(theorems))!=n or len(theorems)!=n or len(lines)!=n:
        raise ValueError((mod,'Unexpected output'))
    for line,name in zip(lines,theorems):
        m=re.fullmatch("'"+re.escape(name)+r"' depends on axioms: \[(.*)\]",line)
        if m is None or not set(m[1].split(', '))<={'propext','Quot.sound','Classical.choice'}:
            raise ValueError(line)
print('Verified 3 modules and 25 theorem audits')
PY
