"""
Synthesis's on-ART table (VL, CD4 change and the risk of new mutations, by `nactive_tm1` × time on the regimen × adherence
band last period and now) transcribed as data from the SAS text, with the line of each cell.

    python -I extract_art_table.py ~/ext/synthesis_figshare/hiv_synthesis_MLW21Jan25.sas    # writes data/art_table.csv

The SAS is read as text, never run. The block runs from "EFFECT OF NACTIVE >= 3 ART" to the CD4-rise damping after the
nactive = 0 cells (MLW21Jan25 L10044-10985). Each cell is

    if <adherence condition> then do; vl = <base> + sd_v_art*N; cc_tm1 = cd4_art_adj + (<cd4>); newmut_tm1 = k*mean(vl, vl_tm1);
        [if (o_nev=1 or o_efa=1) then newmut_tm1 = k_nnrti*mean(vl, vl_tm1);] end;

Columns:
- `nactive`: 0, 0.25, ..., 2.75, 3 (3 = "ge 3");
- `period`: `first` (0 <= tcur_tm1 < 0.25), `mid` (0.25 <= tcur_tm1 < 0.5, or tcur_tm1 >= 0.5 with vl_tm1 >= 4), `late`
  (tcur_tm1 >= 0.5 with vl_tm1 < 4), `any` (nactive 0 has no period split);
- `adh_tm1`, `adh`: band of `adh_dl_tm1` and `adh_dl`: `hi` (>= 0.8), `mid` (0.5-0.8), `lo` (< 0.5), `any`;
- `vl_kind`, `vl_value`: `vmax` (vl = vmax_tm1 + value), `vmin` (vl = v_min_art + value), `const` (vl = value);
- `cd4_kind`, `cd4_value`: `rise` (cc = cd4_art_adj + pt_cd4_rise_art*value) or `fixed` (cc = cd4_art_adj + value);
- `newmut`, `newmut_nnrti` (empty if no NNRTI override);
- `line`: the line of the cell's `if`.
"""
import re
import sys
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parent / 'data' / 'art_table.csv'
START, STOP = 'EFFECT OF NACTIVE >= 3 ART', 'nactive_tm1  >= 0 and cc_tm1 > 0'
NUM = r'(-?\d*\.?\d+)'


def statements(lines, first):
    """ The block's SAS statements with their first line: block comments blanked, `* ... ;` comment statements dropped """
    text = '\n'.join(lines)
    text = re.sub(r'/\*.*?\*/', lambda m: re.sub(r'[^\n]', ' ', m.group()), text, flags=re.S)
    out, line = [], first
    for part in text.split(';'):
        stripped = part.lstrip()
        start = line + part[:len(part) - len(stripped)].count('\n')
        line += part.count('\n')
        if stripped and not stripped.startswith('*'):
            out.append((start, ' '.join(stripped.split())))
    return out


def band(cond, var):
    """ The band of `var` (adh_dl or adh_dl_tm1) in an if-condition """
    v = re.escape(var) + r'(?![_\w])'
    if re.search(r'0\.5\s*<=\s*' + v + r'\s*<\s*0\.8', cond):
        return 'mid'
    if re.search(v + r'\s*>=\s*0\.8', cond):
        return 'hi'
    if re.search(v + r'\s*<\s*0\.5', cond):
        return 'lo'
    return 'any'


def parse(path):
    lines = Path(path).read_text(errors='replace').split('\n')
    i0 = next(i for i, s in enumerate(lines) if START in s)
    i1 = next(i for i, s in enumerate(lines) if i > i0 and STOP in s)
    rows, nact, period, cell = [], None, 'any', None
    for ln, st in statements(lines[i0:i1], i0 + 1):
        m = re.match(r'if t ge 2 and nactive_tm1\s*(ge|=)\s*' + NUM + r' then do$', st)
        if m:
            nact, period = float(m.group(2)), 'any'
            continue
        if re.match(r'if 0 <= tcur_tm1 < 0\.25 then do$', st):
            period = 'first'; continue
        if st.startswith('if (0.25 <= tcur_tm1 < 0.5'):
            period = 'mid'; continue
        if st.startswith('if (tcur_tm1 ge 0.5 and vl_tm1 lt 4)'):
            period = 'late'; continue
        m = re.match(r'if (.*adh_dl.*) then do$', st)
        if m:
            cell = dict(nactive=nact, period=period, adh_tm1=band(m.group(1), 'adh_dl_tm1'), adh=band(m.group(1), 'adh_dl'), line=ln, newmut_nnrti='')
            continue
        if cell is None:
            continue
        m = re.match(r'vl\s*=\s*(.*?)\+\s*\(sd_v_art\s*\*\s*rand\(\'normal\'\)\)$', st)
        if m:
            base = m.group(1).replace(' ', '')
            if base.startswith('vmax_tm1'):
                cell['vl_kind'], cell['vl_value'] = 'vmax', float(base[len('vmax_tm1'):] or 0)
            elif base.startswith('v_min_art'):
                cell['vl_kind'], cell['vl_value'] = 'vmin', float(base[len('v_min_art'):] or 0)
            else:
                cell['vl_kind'], cell['vl_value'] = 'const', float(base)
            continue
        m = re.match(r'cc_tm1\s*=\s*cd4_art_adj\s*\+\s*\((.*)\)$', st)
        if m:
            inner = m.group(1).replace(' ', '')
            r = re.match(r'pt_cd4_rise_art\*\+?' + NUM + '$', inner)
            cell['cd4_kind'], cell['cd4_value'] = ('rise', float(r.group(1))) if r else ('fixed', float(inner))
            continue
        m = re.match(r'newmut_tm1\s*=\s*' + NUM + r'\s*\*', st)
        if m:
            cell['newmut'] = float(m.group(1)); continue
        m = re.match(r'if \(o_nev=1 or o_efa=1\) then newmut_tm1\s*=\s*' + NUM + r'\s*\*', st)
        if m:
            cell['newmut_nnrti'] = float(m.group(1)); continue
        if st == 'end':
            if 'newmut' in cell:
                rows.append(cell)
            cell = None
    return rows


def main(path):
    rows = parse(path)
    cols = ['nactive', 'period', 'adh_tm1', 'adh', 'vl_kind', 'vl_value', 'cd4_kind', 'cd4_value', 'newmut', 'newmut_nnrti', 'line']
    missing = [r['line'] for r in rows if any(c not in r for c in cols)]
    assert not missing, f'cells not fully parsed at lines {missing}'
    assert len(rows) == 12*(3 + 9 + 3) + 3, len(rows)
    with open(OUT, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f'{len(rows)} cells -> {OUT}')


if __name__ == '__main__':
    main(sys.argv[1])
