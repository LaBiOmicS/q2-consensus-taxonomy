"""Self-contained HTML summary (.qzv) of a consensus taxonomy."""
import html
import json
import os

import pandas as pd

from q2_consensus_taxonomy._taxonomy import RANK_NAMES, TaxonomyParser

_PARSER = TaxonomyParser()


def _depth(taxon):
    """Number of consecutive ranks resolved from Domain downwards.

    Uses the plugin parser, so any supported format (SILVA, Greengenes,
    GTDB, prefix-less) is measured correctly, not only consensus output.
    """
    depth = 0
    for name in _PARSER.parse(taxon):
        if not name:
            break
        depth += 1
    return depth


def _json_for_script(obj):
    # Prevent "</script>" and HTML parsing issues inside the JSON payload.
    return (json.dumps(obj, ensure_ascii=False)
            .replace('<', '\\u003c').replace('>', '\\u003e')
            .replace('&', '\\u0026'))


# Order of the Resolution values in the summary table.
_RESOLUTION_ORDER = [x for name in reversed(RANK_NAMES)
                     for x in (name, name + '-group')] + ['Unassigned']


def _resolution_rows(resolution, total):
    present = resolution[resolution != '']
    if present.empty:
        return ('<tr><td colspan="4" class="label">No "Resolution" column '
                '(not produced by vote-consensus 0.3+)</td></tr>')
    counts = present.value_counts()
    order = [r for r in _RESOLUTION_ORDER if r in counts.index]
    order += sorted(r for r in counts.index if r not in order)
    out = []
    for name in order:
        n = int(counts[name])
        share = 100 * n / total if total else 0
        out.append(
            f'<tr><td>{html.escape(name)}</td><td class="num">{n:,}</td>'
            f'<td class="num">{share:.1f}%</td><td class="barcell">'
            f'<span class="bar" style="width:{share:.2f}%"></span></td></tr>')
    return '\n'.join(out)


def summarize_consensus(output_dir: str, taxonomy: pd.DataFrame) -> None:
    df = taxonomy.copy()
    if 'Feature ID' in df.columns:
        df = df.set_index('Feature ID')
    df.index.name = 'Feature ID'
    if 'Confidence' in df.columns:
        df['Confidence'] = pd.to_numeric(df['Confidence'], errors='coerce')
    else:
        df['Confidence'] = float('nan')

    depths = df['Taxon'].map(_depth)
    total = int(len(df))
    assigned = int((depths > 0).sum())
    pct = round(100 * assigned / total, 2) if total else 0.0
    conf_assigned = df.loc[depths > 0, 'Confidence'].dropna()
    mean_conf = (f'{conf_assigned.mean():.3f}'
                 if len(conf_assigned) else 'n/a')

    df.to_csv(os.path.join(output_dir, 'consensus_taxonomy.tsv'), sep='\t')

    level_names = ['Unassigned'] + list(RANK_NAMES)
    counts = depths.value_counts().reindex(range(8), fill_value=0)
    depth_rows = []
    for d in range(8):
        n = int(counts[d])
        share = 100 * n / total if total else 0
        depth_rows.append(
            f'<tr><td>{level_names[d]}</td><td class="num">{n:,}</td>'
            f'<td class="num">{share:.1f}%</td><td class="barcell">'
            f'<span class="bar" style="width:{share:.2f}%"></span></td></tr>')

    for col in ('Resolution', 'Alternatives'):
        if col not in df.columns:
            df[col] = ''
    df['Resolution'] = df['Resolution'].fillna('').astype(str)
    df['Alternatives'] = df['Alternatives'].fillna('').astype(str)
    resolution_rows = _resolution_rows(df['Resolution'], total)
    n_alts = int((df['Alternatives'] != '').sum())

    rows = [[str(fid), str(tax),
             None if pd.isna(c) else float(c), int(d), res, alt]
            for fid, tax, c, d, res, alt in zip(
                df.index, df['Taxon'], df['Confidence'], depths,
                df['Resolution'], df['Alternatives'])]

    page = _TEMPLATE.format(
        css=_CSS, resolution_rows=resolution_rows,
        n_alts=f'{n_alts:,}',
        total=f'{total:,}', assigned=f'{assigned:,}', pct=pct,
        mean_conf=html.escape(mean_conf),
        depth_rows='\n'.join(depth_rows),
        data=_json_for_script(rows),
        levels=_json_for_script(level_names),
    )
    with open(os.path.join(output_dir, 'index.html'), 'w',
              encoding='utf-8') as fh:
        fh.write(page)


_CSS = """:root { --bg:#f6f7f9; --card:#fff; --fg:#1d2330; --muted:#5f6b7a;
  --line:#dde2e8; --accent:#2a5ea8; --hi:#2e7d32; --mid:#b26a00;
  --lo:#c62828; }
@media (prefers-color-scheme: dark) {
  :root { --bg:#14171c; --card:#1d2128; --fg:#e6e9ee; --muted:#9aa5b4;
    --line:#2f3540; --accent:#6ea2f0; --hi:#66bb6a; --mid:#ffb74d;
    --lo:#ef7070; } }
* { box-sizing:border-box; }
body { margin:0; padding:24px 16px; background:var(--bg); color:var(--fg);
  font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif; }
main { max-width:1200px; margin:0 auto; }
header { display:flex; flex-wrap:wrap; gap:12px; align-items:center;
  justify-content:space-between; margin-bottom:20px; }
h1 { font-size:22px; margin:0; } h2 { font-size:16px; margin:0 0 12px; }
.sub { color:var(--muted); margin:2px 0 0; }
a.btn { color:var(--accent); border:1px solid var(--accent);
  border-radius:6px; padding:6px 12px; text-decoration:none; }
.cards { display:grid; gap:12px;
  grid-template-columns:repeat(auto-fit,minmax(200px,1fr)); }
.card { background:var(--card); border:1px solid var(--line);
  border-radius:8px; padding:16px; margin-bottom:16px; }
.metric { font-size:28px; font-weight:600; }
.label { color:var(--muted); }
table { width:100%; border-collapse:collapse; }
th,td { text-align:left; padding:6px 8px; border-bottom:1px solid var(--line);
  vertical-align:top; }
th { color:var(--muted); font-weight:600; cursor:pointer; user-select:none; }
td.num,th.num { text-align:right; font-variant-numeric:tabular-nums; }
td.tax { word-break:break-word; }
td.barcell { width:40%; }
.bar { display:inline-block; height:10px; background:var(--accent);
  border-radius:2px; }
code { font-size:12px; word-break:break-all; }
.hi { color:var(--hi); } .mid { color:var(--mid); } .lo { color:var(--lo); }
.controls { display:flex; flex-wrap:wrap; gap:8px; margin-bottom:10px; }
input,select,button { font:inherit; padding:5px 8px; color:var(--fg);
  background:var(--card); border:1px solid var(--line); border-radius:6px; }
input { flex:1 1 220px; }
.pager { display:flex; gap:8px; align-items:center; margin-top:10px; }
.scroll { overflow-x:auto; }
.alts { color:var(--muted); font-size:12px; }
"""


_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Consensus Taxonomy Summary</title>
<style>
{css}</style>
</head>
<body>
<main>
<header>
  <div>
    <h1>Consensus Taxonomy Summary</h1>
    <p class="sub">Lineage-consistent, confidence-weighted voting with LCA truncation</p>
  </div>
  <a class="btn" href="consensus_taxonomy.tsv" download>Download TSV</a>
</header>

<section class="cards">
  <div class="card"><div class="label">Features</div>
    <div class="metric">{total}</div></div>
  <div class="card"><div class="label">Assigned (at least Domain)</div>
    <div class="metric">{pct}%</div>
    <div class="label">{assigned} of {total}</div></div>
  <div class="card"><div class="label">Mean consensus support (assigned)</div>
    <div class="metric">{mean_conf}</div>
    <div class="label">the "Confidence" column, averaged over assigned features</div></div>
  <div class="card"><div class="label">Features with alternative candidates</div>
    <div class="metric">{n_alts}</div>
    <div class="label">see the "Alternatives" column</div></div>
</section>

<section class="card">
  <h2>Resolution</h2>
  <p class="label">Deepest consensus rank. "&lt;Rank&gt;-group": several
    candidates remain at that rank (listed under Alternatives).</p>
  <div class="scroll"><table>
    <thead><tr><th>Resolution</th><th class="num">Features</th>
      <th class="num">Share</th><th></th></tr></thead>
    <tbody>{resolution_rows}</tbody>
  </table></div>
</section>

<section class="card">
  <h2>Deepest consensus rank</h2>
  <div class="scroll"><table>
    <thead><tr><th>Rank</th><th class="num">Features</th>
      <th class="num">Share</th><th></th></tr></thead>
    <tbody>{depth_rows}</tbody>
  </table></div>
</section>

<section class="card">
  <h2>Consensus assignments</h2>
  <div class="controls">
    <input id="q" type="search"
      placeholder="Filter by feature ID, taxon, resolution or alternative">
    <select id="lvl"><option value="">All depths</option></select>
    <select id="ps"><option>25</option><option>100</option>
      <option>500</option></select>
  </div>
  <div class="scroll"><table>
    <thead><tr><th data-k="0">Feature ID</th><th data-k="1">Taxon</th>
      <th data-k="4">Resolution</th><th data-k="2" class="num">Confidence</th>
      <th data-k="5">Alternatives</th>
    </tr></thead>
    <tbody id="rows"></tbody>
  </table></div>
  <div class="pager"><button id="prev">&lsaquo; Prev</button>
    <span id="info" class="label"></span>
    <button id="next">Next &rsaquo;</button></div>
</section>
</main>

<script id="data" type="application/json">{data}</script>
<script id="levels" type="application/json">{levels}</script>
<script>
(function () {{
  var DATA = JSON.parse(document.getElementById('data').textContent);
  var LEVELS = JSON.parse(document.getElementById('levels').textContent);
  var q = document.getElementById('q'), lvl = document.getElementById('lvl'),
      ps = document.getElementById('ps'), body = document.getElementById('rows'),
      info = document.getElementById('info');
  LEVELS.forEach(function (name, i) {{
    var o = document.createElement('option'); o.value = String(i);
    o.textContent = name; lvl.appendChild(o);
  }});
  var view = DATA, page = 0, sortKey = null, sortDir = 1;
  function esc(s) {{
    return String(s).replace(/[&<>"']/g, function (c) {{
      return {{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}}[c];
    }});
  }}
  function cls(c) {{ return c === null ? '' : c >= 0.75 ? 'hi' : c >= 0.5 ? 'mid' : 'lo'; }}
  function apply() {{
    var term = q.value.trim().toLowerCase(), d = lvl.value;
    view = DATA.filter(function (r) {{
      if (d !== '' && r[3] !== Number(d)) return false;
      return !term || r[0].toLowerCase().indexOf(term) >= 0 ||
             r[1].toLowerCase().indexOf(term) >= 0 ||
             r[4].toLowerCase().indexOf(term) >= 0 ||
             r[5].toLowerCase().indexOf(term) >= 0;
    }});
    if (sortKey !== null) {{
      view.sort(function (a, b) {{
        var x = a[sortKey], y = b[sortKey];
        if (x === null) return 1; if (y === null) return -1;
        return (x < y ? -1 : x > y ? 1 : 0) * sortDir;
      }});
    }}
    page = 0; render();
  }}
  function render() {{
    var size = Number(ps.value), pages = Math.max(1, Math.ceil(view.length / size));
    page = Math.min(page, pages - 1);
    var html = view.slice(page * size, (page + 1) * size).map(function (r) {{
      return '<tr><td><code>' + esc(r[0]) + '</code></td><td class="tax">' +
        esc(r[1]) + '</td><td>' + esc(r[4] || LEVELS[r[3]]) +
        '</td><td class="num ' + cls(r[2]) + '">' +
        (r[2] === null ? '&ndash;' : r[2].toFixed(3)) +
        '</td><td class="alts">' + esc(r[5]).split(' | ').join('<br>') +
        '</td></tr>';
    }}).join('');
    body.innerHTML = html || '<tr><td colspan="5" class="label">No matching features</td></tr>';
    info.textContent = view.length.toLocaleString() + ' features \\u00b7 page ' +
      (page + 1) + ' of ' + pages;
  }}
  q.addEventListener('input', apply); lvl.addEventListener('change', apply);
  ps.addEventListener('change', function () {{ page = 0; render(); }});
  document.getElementById('prev').onclick = function () {{
    if (page > 0) {{ page--; render(); }}
  }};
  document.getElementById('next').onclick = function () {{ page++; render(); }};
  document.querySelectorAll('th[data-k]').forEach(function (th) {{
    th.addEventListener('click', function () {{
      var k = Number(th.getAttribute('data-k'));
      sortDir = sortKey === k ? -sortDir : 1; sortKey = k; apply();
    }});
  }});
  apply();
}})();
</script>
</body>
</html>
"""
