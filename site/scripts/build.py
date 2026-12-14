"""
Prepare the site for rendering (run by ../render before `quarto render`; standard library only).

1. Mirrors the repo's docs (docs/, except docs/archive/) and each analysis's README.md and SUMMARY.md, with the
   figures beside them, into site/docs/ and site/analyses/, so that Quarto renders them as pages in place and their
   relative links and images keep working. These are copies made at render time (gitignored); the files in place
   are the only ones edited or committed.
2. Writes the generated includes in site/_gen/: documents from docs/interim/ with their figures embedded next to
   the paragraph that names them, and their links rebased for the page that includes them (INCLUDES, below). A
   document that doesn't exist yet (another branch) gets a placeholder that says so, and appears once merged.
3. Writes `_analyses_table.md` (one row per analysis: number, question, answer, status, link, read from its
   SUMMARY.md, or its README.md if it has no SUMMARY yet) and the Analyses sidebar in `_quarto.yml`.
4. Copies the swap explorer (tools/swap_explorer/index.html) to explorer/swap_explorer.html.

With --post (run by Quarto after rendering, `post-render` in _quarto.yml): points the "View source" links of the
mirrored pages at the files in place (docs/..., not site/docs/...).
"""
import os
import re
import shutil
from pathlib import Path

SITE = Path(__file__).resolve().parents[1]
REPO = SITE.parent
CONFIG = SITE / '_quarto.yml'
GEN = SITE / '_gen'
IMAGES = ('.png', '.gif', '.jpg', '.jpeg', '.svg')

# Generated includes: name in _gen/ → (the document, from the repo root; the page that includes it, from site/).
# A folder means "the .md in it" (its name.md, or else its only .md), for documents still being written elsewhere.
INCLUDES = {
    'networks': ('docs/interim/networks/figures_networks.md', 'parts/network.qmd'),
    'art_side': ('docs/interim/art_side/art_side.md', 'parts/interventions.qmd'),
    'nat_hist_side': ('docs/interim/nat_hist_side', 'parts/natural-history.qmd'),
    'transmission_side': ('docs/interim/transmission_side', 'parts/transmission.qmd'),
    'demography_side': ('docs/interim/demography_side', 'parts/demography.qmd'), # If the comparisons put demography in a folder of its own
    'fidelity': ('docs/interim/figures_fidelity.md', 'results/fidelity.qmd'),
    'decomposition': ('docs/interim/figures_decomposition.md', 'results/decomposition.qmd'),
}


def analyses():
    """Every analyses/NN_slug folder, in order."""
    return sorted(p for p in (REPO / 'analyses').iterdir() if p.is_dir() and re.match(r'\d+_', p.name))


def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)
    return 1


def mirror():
    """Copy the docs and the analyses' READMEs, SUMMARYs and figures into the site, replacing any earlier copy."""
    for name in ('docs', 'analyses'):
        dst = SITE / name
        if dst.is_symlink() or dst.is_file():
            dst.unlink()
        elif dst.exists():
            shutil.rmtree(dst)
    n = 0
    for src in (REPO / 'docs').rglob('*'):
        rel = src.relative_to(REPO)
        if src.is_file() and 'archive' not in rel.parts and (src.suffix == '.md' or src.suffix.lower() in IMAGES):
            n += copy(src, SITE / rel)
    for folder in analyses():
        for src in folder.rglob('*'):
            rel = src.relative_to(REPO)
            if src.is_file() and ((src.name in ('README.md', 'SUMMARY.md') and src.parent == folder) or src.suffix.lower() in IMAGES):
                n += copy(src, SITE / rel)
    return n


# ---------- generated includes ----------

def expand(token):
    """`decomp1_{emod,optima}_{2020,2024}.png` → every combination."""
    m = re.search(r'\{([^{}]*)\}', token)
    if not m:
        return [token]
    return [x for alt in m.group(1).split(',') for x in expand(token[:m.start()] + alt.strip() + token[m.end():])]


def figures_named(block, folder):
    """The figures (PNG or GIF, in `folder` or its figures/) whose names appear in backticks in a block of text."""
    found = []
    for token in re.findall(r'`([^`\s]+)`', block):
        for name in expand(token):
            stem = re.sub(r'\.(png|svg|gif)$', '', name.split('/')[-1])
            for cand in [folder / f'{stem}.png', folder / 'figures' / f'{stem}.png', folder / f'{stem}.gif', folder / 'figures' / f'{stem}.gif']:
                if cand.exists() and cand not in found:
                    found.append(cand)
                    break
    return found


def rebase(md, src_dir, page_dir):
    """Relative links and images in `md` (written from src_dir, repo paths) rewritten relative to page_dir (site paths)."""
    def fix(m):
        bang, text, target = m.group(1), m.group(2), m.group(3)
        if re.match(r'^[a-z][\w+.-]*:|^[#/]', target):
            return m.group(0)
        path, _, anchor = target.partition('#')
        new = os.path.relpath(os.path.normpath(os.path.join(src_dir, path)), page_dir)
        return f'{bang}[{text}]({new}{"#" + anchor if anchor else ""})'
    return re.sub(r'(!?)\[([^\]]*)\]\(([^)\s]+)\)', fix, md)


def illustrated(src, page):
    """The document, without its title, with each figure it names embedded after the paragraph (or heading) that names it."""
    text = src.read_text()
    text = re.sub(r'\A\s*#\s[^\n]*\n', '', text) # The page has its own title
    blocks = re.split(r'(\n\s*\n)', text)
    out, shown = [], set(re.findall(r'!\[[^\]]*\]\(([^)]+)\)', text))
    for b in blocks:
        out.append(b)
        if not b.strip():
            continue
        for fig in figures_named(b, src.parent):
            rel = fig.relative_to(src.parent).as_posix()
            if rel in shown:
                continue
            shown.add(rel)
            caption = 'Animation: ' + fig.stem if fig.suffix == '.gif' else fig.stem
            out.append(f'\n\n![`{fig.name}`]({rel}){{fig-alt="{caption}"}}\n\n')
    page_dir = (SITE / page).parent.relative_to(SITE).as_posix()
    src_dir = src.parent.relative_to(REPO).as_posix()
    return rebase(''.join(out), src_dir, page_dir)


def find_doc(rel):
    path = REPO / rel
    if path.is_file():
        return path
    if path.is_dir():
        named = path / f'{path.name}.md'
        if named.exists():
            return named
        mds = sorted(path.glob('*.md'))
        if len(mds) == 1:
            return mds[0]
    return None


def includes():
    GEN.mkdir(exist_ok=True)
    found = []
    for name, (rel, page) in INCLUDES.items():
        src = find_doc(rel)
        if src:
            body = illustrated(src, page)
            found.append(name)
        else:
            body = (f'::: {{.callout-note}}\n## Coming soon\nThe comparison for this part is being written on another branch. '
                    f'Once `{rel}/` is merged, the site includes it here at the next render.\n:::\n')
        (GEN / f'{name}.md').write_text(body)
    return found


# ---------- the analyses index ----------

def paragraphs(text):
    """Blocks of non-blank lines."""
    return [b.strip() for b in re.split(r'\n\s*\n', text) if b.strip()]


def plain(md):
    """Markdown to one line of plain text, for a table cell."""
    md = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', md) # Links to their text
    md = md.replace('**', '').replace('`', '')
    md = re.sub(r'(?<![\w*])\*([^*\n]+)\*(?![\w*])', r'\1', md) # Italics with *; underscores are left alone (they are in file names)
    md = md.replace('|', '\\|').replace('\n', ' ')
    return re.sub(r'\s+', ' ', md).strip()


def first_sentences(text, limit=300):
    """The first sentence (two if the first is short), plus the next ones while they fit within the limit."""
    parts = re.split(r'(?<=[.;])\s+(?=[A-Z(])', text)
    out = parts[0]
    for p in parts[1:]:
        if len(out) >= 60 and len(out) + len(p) + 1 > limit:
            break
        out += ' ' + p
    if len(out) > limit + 100:
        out = out[:limit].rsplit(' ', 1)[0] + ' …'
    return out if re.match(r'\S*[/_.]\S', out) else out[:1].upper() + out[1:] # Not a file name


def title(text, number):
    """The analysis's question, from its H1: '# 27: The H step ... — summary' → 'The H step ...'."""
    m = re.search(r'^#\s+(.*)$', text, flags=re.M)
    t = m.group(1) if m else ''
    t = re.sub(rf'^0*{int(number)}\s*[:.]\s*', '', t)
    t = re.sub(r'\s*[—–-]+\s*summary\s*$', '', t, flags=re.I)
    t = re.sub(r'^Summary\s*', '', t)
    return plain(t).strip(' :')

def summarise(folder):
    """Number, question, answer, status and link for one analysis."""
    number = folder.name.split('_')[0]
    summary, readme = folder / 'SUMMARY.md', folder / 'README.md'
    if not summary.exists():
        text = readme.read_text() if readme.exists() else ''
        q = re.search(r'^\*\*Questions?[:.]?\*\*[:.]?\s*(.*)$', text, flags=re.M)
        answer = 'No SUMMARY yet; results are recorded elsewhere (see its README).'
        if 'docs/tlo/run_2026-12-13.md' in text:
            answer = 'No SUMMARY yet; results are in docs/tlo/run_2026-12-13.md.'
        return dict(number=number, question=title(text, number), answer=answer, status='running or unsummarised',
                    link=f'analyses/{folder.name}/README.md', question_long=plain(q.group(1)) if q else '')
    text = summary.read_text()
    blocks = paragraphs(re.sub(r'^#.*$', '', text, count=1, flags=re.M))
    status = 'current'
    for b in blocks[:3]: # A superseded analysis says so in an italic line at the top
        if b.startswith('*') and not b.startswith('**') and 'upersed' in b:
            by = re.search(r'by (analys[ie]s [\d, and]+\d)', b)
            status = ('superseded' if re.match(r'\*\s*Superseded', b) else 'partly superseded') + (f' ({by.group(1)})' if by else '')
            break
    answer = ''
    for i, b in enumerate(blocks):
        m = re.match(r'\*\*Answers?\b(.*)', b, flags=re.S)
        if m:
            answer = m.group(1) if m.group(1).strip(' *:.\n') else (blocks[i + 1] if i + 1 < len(blocks) else '')
            break
    if not answer: # No "Answer" paragraph: the first paragraph that isn't a heading, a note in italics, or a table
        answer = next((b for b in blocks if not b.startswith(('#', '|', '```')) and not (b.startswith('*') and not b.startswith('**'))), '')
    lines = [l.strip() for l in answer.strip().split('\n') if l.strip()]
    lead = lines[0] if lines else ''
    lead = re.sub(r'^\s*(\([^)]*\))?\s*\**\s*[:.]?\s*\**\s*', '', lead) if answer is not blocks[0] else lead # The rest of the "Answer ...:" label
    ends = [m.end() for m in re.finditer(r'\.(\*\*)?(?=\s)', lead)]
    if lead.endswith(':') and ends: # Sentences, then one that introduces a list: the sentences
        lead = lead[:ends[-1]]
    if (not lead or lead.endswith(':')) and len(lines) > 1: # "Answer (2020):" followed by a list: its first item
        lead = lines[1]
    lead = re.sub(r'^([-*]|\d+\.)\s+', '', lead)
    bold = re.match(r'\*\*(.+?[.!?])\*\*', lead) # A list item that starts with a bold sentence: that sentence is the headline
    if bold and len(bold.group(1)) > 40:
        lead = bold.group(1)
    question = title(text, number)
    if not question or question.startswith('('): # '# 01: Summary (EMOD and Optima)': the README's title
        question = title(readme.read_text(), number) if readme.exists() else question
    return dict(number=number, question=question, answer=first_sentences(plain(lead)), status=status,
                link=f'analyses/{folder.name}/SUMMARY.md')


def table():
    rows = [summarise(f) for f in analyses()]
    lines = ['| No. | Question | Answer (from the SUMMARY) | Status |', '|---|---|---|---|']
    for r in rows:
        status = r['status'] if r['status'] == 'current' else f'*{r["status"]}*'
        lines.append(f'| [{r["number"]}]({r["link"]}) | {r["question"]} | {r["answer"]} | {status} |')
    n_cur = sum(r['status'] == 'current' for r in rows)
    lines += ['', f': {len(rows)} analyses, {n_cur} current. Generated by `site/scripts/build.py` from each `analyses/NN_*/SUMMARY.md`. {{.analyses-index}}']
    (SITE / '_analyses_table.md').write_text('\n'.join(lines) + '\n')
    return rows



def set_block(name, lines):
    """Replace the lines between "# BEGIN generated: name" and "# END generated: name" in _quarto.yml."""
    text = CONFIG.read_text()
    new, n = re.subn(rf'(# BEGIN generated: {name}[^\n]*\n).*?(\n[ ]*# END generated: {name})', lambda m: m.group(1) + '\n'.join(lines) + m.group(2), text, flags=re.S)
    assert n == 1, f'_quarto.yml has no "# BEGIN generated: {name}" … "# END generated: {name}" block'
    if new != text:
        CONFIG.write_text(new)
        print(f'Updated the generated block "{name}" in _quarto.yml')


def config(rows):
    """The Analyses sidebar, and the READMEs to render (Quarto skips a README.md in a subfolder unless it is named)."""
    side = []
    for r in rows:
        label = r['question'].replace('"', "'")
        if len(label) > 60:
            label = label[:57].rsplit(' ', 1)[0] + ' …'
        side.append(f'            - href: {r["link"]}\n              text: "{r["number"]}: {label}"')
    set_block('analyses-sidebar', side)
    readmes = sorted(p.relative_to(SITE).as_posix() for d in ('docs', 'analyses') for p in (SITE / d).rglob('README.md'))
    set_block('readmes', [f'    - {r}' for r in readmes])


def copy_explorer():
    copy(REPO / 'tools' / 'swap_explorer' / 'index.html', SITE / 'explorer' / 'swap_explorer.html')


def post():
    """The mirrored pages' "View source" links: site/docs/x.md is docs/x.md in the repo."""
    n = 0
    for f in (SITE / '_site').rglob('*.html'):
        text = f.read_text()
        new = re.sub(r'(github\.com/stisim/hivsim_paper/(?:blob|edit)/main/)site/(docs|analyses)/', r'\1\2/', text)
        if new != text:
            f.write_text(new)
            n += 1
    print(f'Pointed the source links of {n} pages at the files in place')


if __name__ == '__main__':
    import sys
    if '--post' in sys.argv:
        post()
        sys.exit()
    n = mirror()
    found = includes()
    rows = table()
    config(rows)
    copy_explorer()
    print(f'Mirrored {n} files of docs/ and analyses/; includes found: {", ".join(found)}; '
          f'{len(rows)} analyses in _analyses_table.md; copied the explorer')
