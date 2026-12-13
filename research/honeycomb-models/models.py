"""Extract just the definitions used in the three-way comparison.

Input directory contains 35.txt, 81.txt and 249.txt in their original bytes.
With --fetch, retrieve each file directly at the pinned revision.
"""
from pathlib import Path
import argparse
import hashlib
import urllib.request
import re

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('directory', type=Path)
    ap.add_argument('generated',type=Path)
    ap.add_argument('--fetch',action='store_true')
    args=ap.parse_args()
    repo='left-to-solve-biology'
    path='Statements/hexagonal-grid-firefighter-one-per-turn.lean'
    code=['import Mathlib','']
    slices={35:('Brick','abbrev Point','/-- **The statement.'),
            81:('Pair','abbrev V','theorem statement'),
            249:('Third','def neighborSet','lemma honeycombAdj_symm')}
    pins=[
 [
  35,
  "theopavlove",
  "41c6f9c16c38c049390a74301e86f473829bbfd2",
  "30b7d10a34cc03e5ddf1ecbcc70967bee538cf75"
 ],
 [
  81,
  "gabriellignelli",
  "84b8086a763450e026c39ad3bac1a33f237fd7db",
  "f7ca943e68f84bf3ae0a121a5c5c05c6683cbd1f"
 ],
 [
  249,
  "rhadbangto",
  "2eddbea50a9498129ddb201929ceeab98ac3b657",
  "c93ccb3a8bed577ccca2755f2d34f40e1522a32d"
 ]
]
    for n,author,commit,blob in pins:
        p=args.directory/(str(n)+'.txt')
        if args.fetch and not p.exists():
            args.directory.mkdir(parents=True,exist_ok=True)
            url=f'https://raw.githubusercontent.com/{author}/{repo}/{commit}/{path}'
            with urllib.request.urlopen(url,timeout=60) as reply:
                data=reply.read()
        else:
            data=p.read_bytes()
        if hashlib.sha1(b'blob %d\0'%len(data)+data).hexdigest()!=blob:
            raise ValueError(f'Wrong blob for {n}')
        if args.fetch and not p.exists():
            p.write_bytes(data)
        src=data.decode()
        name,start,end=slices[n]
        excerpt=src[src.index(start):src.index(end)].strip()
        if re.search(r'\b(sorry|axiom|admit|unsafe|initialize|partial|native_decide)\b',excerpt):
            raise ValueError("Unexpected keyword")
        code.extend([f'-- {author}, proposal #{n} at {commit}',
                     f'namespace {name}',excerpt,f'end {name}',''])
    args.generated.mkdir(parents=True,exist_ok=True)
    q=args.generated/'HoneyInputs.lean'
    full='\n'.join(code)
    if q.exists() and q.read_text()!=full:
        raise ValueError("Generation target already contains different work")
    q.write_text(full)
    print('Verified all three inputs and extracted the definitions.')

if __name__=='__main__':
    main()
