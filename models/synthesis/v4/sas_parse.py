"""
Static reader for the parameter section of the HIV Synthesis SAS program.

Reads the SAS text as data (never runs it) and lists, with line numbers:
- every ``%sample`` / ``%sample_uniform`` call (name, values, probabilities);
- every ``rand(...)`` call;
- plain assignments ``name = expr``;
and for each one the enclosing ``if ... then do;`` conditions and whether it sits
in a ``* ... ;`` comment statement.

SAS rules applied:
- ``/* ... */`` blocks are removed before anything else (they are true comments).
- A statement that starts with ``*`` is a comment up to the next ``;``. A macro
  call inside one is still executed by the macro processor: its generated code
  begins inside the comment, so the comment swallows the generated text up to
  its first ``;``. For ``%sample`` that is the ``randvar = rand('uniform');``
  line, so the value is assigned from the ``randvar`` left by an earlier draw; for
  ``%sample_uniform`` it is the macro's own leading comment, so the draw runs in
  full. ``in_star_comment`` flags these calls; ``synth_pars.py`` and the design note
  discuss the cases found.

Used by ``synth_pars.py``'s tests to check the hand-built prior against the source,
and as an audit tool:  python -I sas_parse.py <file.sas> [first_line last_line]
"""

import re
import sys
from dataclasses import dataclass, field

MACRO_RE = re.compile(r'%(sample_uniform|sample)\s*\(', re.I)
RAND_RE = re.compile(r"rand\s*\(\s*'(\w+)'\s*(?:,([^)]*))?\)", re.I)
ASSIGN_RE = re.compile(r'^([A-Za-z_]\w*)\s*=\s*(.+)$', re.S)
NUM_RE = re.compile(r'^[\d\.\s/\*\+\-\(\)eE]+$')


@dataclass
class Item:
    kind: str           # 'sample', 'sample_uniform', 'rand', 'assign'
    name: str           # assigned variable (for rand: the statement's target, if any)
    line: int
    values: list = None
    probs: list = None
    expr: str = None    # assignment right-hand side / rand arguments
    conds: list = field(default_factory=list)  # enclosing if-conditions, outermost first
    in_star_comment: bool = False


def num(s):
    """Evaluate a SAS numeric literal or simple arithmetic like 1/1.5; None if not numeric."""
    s = s.strip()
    if not s or not NUM_RE.match(s):
        return None
    return float(eval(s, {'__builtins__': {}}))  # only digits and + - * / ( ) . e reach here


def strip_block_comments(text):
    """Blank out /* */ comments, keeping newlines so line numbers survive."""
    return re.sub(r'/\*.*?\*/', lambda m: re.sub(r'[^\n]', ' ', m.group()), text, flags=re.S)


def _close_paren(text, i):
    depth = 0
    for j in range(i, len(text)):
        if text[j] == '(':
            depth += 1
        elif text[j] == ')':
            depth -= 1
            if depth == 0:
                return j
    raise ValueError(f'unbalanced parenthesis at offset {i}')


def _range_values(v):
    lo, hi = (int(x) for x in v.split(':'))
    return [float(x) for x in range(lo, hi + 1)]


def parse(path, first=1, last=None):
    """Items between source lines first..last (inclusive), in source order."""
    raw = open(path, encoding='latin-1').read().replace('\r\n', '\n')
    text = strip_block_comments(raw)
    starts = [0] + [m.end() for m in re.finditer('\n', text)]
    lo = starts[first - 1]
    hi = starts[last] if last is not None and last < len(starts) else len(text)

    def line_of(off):
        return text.count('\n', 0, off) + 1

    # Replace macro calls by placeholders so statement splitting on ';' is safe
    calls = []
    out, i = [], lo
    for m in MACRO_RE.finditer(text, lo, hi):
        if m.start() < i:
            continue
        j = _close_paren(text, m.end() - 1)
        out.append(text[i:m.start()])
        tag = f'\x00{len(calls)}\x00'
        out.append(tag.ljust(j + 1 - m.start()))  # same length: body offsets = source offsets
        calls.append((m.group(1).lower(), text[m.end():j], m.start()))
        i = j + 1
    out.append(text[i:hi])
    body = ''.join(out)

    items, conds = [], []
    pos = 0
    for stmt in body.split(';'):
        start = pos
        pos += len(stmt) + 1
        s = stmt.strip()
        if not s:
            continue
        lead = len(stmt) - len(stmt.lstrip())
        star = s.startswith('*')
        # macro calls in this statement
        ph = list(re.finditer(r'\x00(\d+)\x00', stmt))
        for n, mm in enumerate(ph):
            kind, args, soff = calls[int(mm.group(1))]
            parts = [a.strip() for a in args.split(',')]
            name = parts[0]
            vals = parts[1]
            values = _range_values(vals) if ':' in vals else [num(v) for v in vals.split()]
            if kind == 'sample':
                probs = [num(p) for p in parts[2].split()]
            else:
                probs = [1 / len(values)] * len(values)
            items.append(Item(kind, name, line_of(soff), values, probs,
                              conds=list(conds), in_star_comment=star and n == 0))
        if star:
            continue
        # generated statements of a macro end with ';', so text after a placeholder is a new statement
        tail = re.split(r'\x00\d+\x00', stmt)[-1].strip() if ph else s
        if not tail:
            continue
        line = line_of(lo + start + lead) if not ph else line_of(calls[int(ph[-1].group(1))][2])
        low = tail.lower()
        m_if = re.match(r'^(?:else\s+)?if\s+(.*?)\s+then\s+do$', low, re.S)
        if m_if:
            conds.append(tail[tail.lower().index('if') + 2: tail.lower().rindex('then')].strip())
            continue
        if re.match(r'^else\s+do$', low):
            conds.append('else')
            continue
        if low == 'end':
            if conds:
                conds.pop()
            continue
        m_inline = re.match(r'^(?:else\s+)?if\s+(.*?)\s+then\s+(.*)$', tail, re.S | re.I)
        cond_here = list(conds)
        if m_inline:
            cond_here.append(m_inline.group(1).strip())
            tail = m_inline.group(2).strip()
        for r in RAND_RE.finditer(tail):
            ma = ASSIGN_RE.match(tail)
            items.append(Item('rand', ma.group(1) if ma else '', line, expr=r.group(0), conds=cond_here))
        ma = ASSIGN_RE.match(tail)
        if ma:
            items.append(Item('assign', ma.group(1), line, expr=' '.join(ma.group(2).split()), conds=cond_here))
    return items


def star_comment_calls(path):
    """All %sample / %sample_uniform calls anywhere in the file that sit in a * comment statement."""
    return [it for it in parse(path) if it.kind.startswith('sample') and it.in_star_comment]


if __name__ == '__main__':
    path = sys.argv[1]
    a, b = (int(x) for x in sys.argv[2:4]) if len(sys.argv) >= 4 else (1, None)
    for it in parse(path, a, b):
        flag = ' [IN * COMMENT]' if it.in_star_comment else ''
        cond = f'  if {" & ".join(it.conds)}' if it.conds else ''
        if it.kind.startswith('sample'):
            print(f'{it.line:6d} {it.kind:15s} {it.name:34s} {it.values} {it.probs}{cond}{flag}')
        else:
            print(f'{it.line:6d} {it.kind:15s} {it.name:34s} {it.expr}{cond}')
