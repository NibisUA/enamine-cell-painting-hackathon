"""Inline data.json and app.js into template.html -> index.html (single self-contained file)."""
from pathlib import Path
H=Path(__file__).resolve().parent
t=(H/'template.html').read_text(encoding='utf-8')
d=(H/'data.json').read_text(encoding='utf-8')
e=(H/'extra.json').read_text(encoding='utf-8')
j=(H/'app.js').read_text(encoding='utf-8')
j2=(H/'app_extra.js').read_text(encoding='utf-8')
for part in (d,e,j,j2): assert '</script' not in part
t=(t.replace('/*__DATA__*/null',d).replace('/*__EXTRA__*/null',e)
   .replace('/*__JS__*/',j).replace('/*__JS2__*/',j2))
(H/'index.html').write_text(t,encoding='utf-8')
print('index.html',len(t.encode('utf-8')),'bytes')
