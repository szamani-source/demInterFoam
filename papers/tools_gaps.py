#!/usr/bin/env python3
"""List every \\gap{...} in the drafts, grouped by paper and section, as Markdown."""
import re, pathlib, datetime
root = pathlib.Path(__file__).parent
def gaps(text):
    out, sec, i = [], 'Front matter', 0
    while i < len(text):
        m = re.compile(r'\\(sub)*section\*?\{([^}]*)\}|\\gap\{').search(text, i)
        if not m: break
        if m.group(0).startswith('\\gap'):
            j, depth = m.end(), 1
            while depth:
                depth += {'{': 1, '}': -1}.get(text[j], 0); j += 1
            body = ' '.join(text[m.end():j-1].split())
            out.append((sec, body or '(empty value in table)')); i = j
        else:
            sec = m.group(2); i = m.end()
    return out
print(f'# Gaps found while drafting\n\nGenerated from the `\\gap{{}}` marks in the drafts ({datetime.date.today()}). Each line is a missing result, number or check.\n')
for p, name in [('paper1-framework', 'Paper 1: framework'), ('paper2-physics', 'Paper 2: physics modules'), ('paper3-drying-drop', 'Paper 3: drying drop')]:
    g = gaps((root / p / 'main.tex').read_text())
    print(f'## {name} ({len(g)})\n')
    for s, b in g: print(f'- [ ] **{s}**: {b}')
    print()
