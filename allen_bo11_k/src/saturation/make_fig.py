"""Build HTML fragment (SVG small multiples + tables) from sat_*.json and sim_power.json.
Usage: python -I make_fig.py out.html"""
import sys, json, glob, numpy as np
from scipy import stats

ORDER = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
NAME = {'LGd': 'LGd', 'VISp': 'V1', 'VISl': 'LM', 'VISrl': 'RL', 'VISal': 'AL', 'LP': 'LP', 'VISpm': 'PM', 'VISam': 'AM'}
runs = {f.split('_')[1].split('.')[0]: json.load(open(f)) for f in sorted(glob.glob('sat_*.json'))}
first = runs['715093703']

# ---------- small multiples for the first session ----------
W, H, PL, PR, PT, PB = 230, 170, 40, 10, 12, 30
def panel(a, r):
    re, sh = r['all']['real'], r['all']['shuf']
    Ir, Is = np.array(re['I_mean']), np.array(sh['I_mean'])
    N = len(Ir); n = np.arange(1, N + 1)
    lin_pred = np.array(re['masked']['lin']['curve'])
    ymax = max(Ir.max(), Is.max(), lin_pred.max()) * 1.08
    xs = lambda v: PL + (v / N) * (W - PL - PR)
    ys = lambda v: H - PB - (max(v, 0) / ymax) * (H - PT - PB)
    path = lambda arr: 'M' + ' L'.join(f'{xs(i):.1f},{ys(v):.1f}' for i, v in zip(n, arr))
    h = N // 2
    tick_y = [0, round(ymax / 2, -1 if ymax > 40 else 0)]
    g = [f'<svg viewBox="0 0 {W} {H}" class="sm" data-area="{a}" role="img" aria-label="{NAME[a]} 信息随 N 增长">']
    g.append(f'<rect x="{xs(h):.1f}" y="{PT}" width="{xs(N)-xs(h):.1f}" height="{H-PT-PB}" fill="var(--soft)"/>')
    g.append(f'<text x="{xs(N)-4:.1f}" y="{PT+12}" text-anchor="end" font-size="10" class="mu">遮住的后半段</text>')
    for t in tick_y:
        g.append(f'<line x1="{PL}" x2="{W-PR}" y1="{ys(t):.1f}" y2="{ys(t):.1f}" class="gr"/>')
        g.append(f'<text x="{PL-4}" y="{ys(t)+3:.1f}" text-anchor="end" font-size="10" class="mu">{t:g}</text>')
    g.append(f'<line x1="{PL}" x2="{W-PR}" y1="{H-PB}" y2="{H-PB}" class="ax"/>')
    for t in [0, N]:
        g.append(f'<text x="{xs(t):.1f}" y="{H-PB+13}" text-anchor="middle" font-size="10" class="mu">{t}</text>')
    g.append(f'<text x="{(PL+W-PR)/2:.1f}" y="{H-4}" text-anchor="middle" font-size="10" class="mu">N（neuron 数）</text>')
    g.append(f'<path d="{path(lin_pred)}" fill="none" stroke="var(--muted)" stroke-width="1.5" stroke-dasharray="2 3"/>')
    g.append(f'<path d="{path(Is)}" fill="none" stroke="var(--ind)" stroke-width="2" stroke-dasharray="6 4"/>')
    g.append(f'<path d="{path(Ir)}" fill="none" stroke="var(--real)" stroke-width="2"/>')
    g.append(f'<text x="{PL+2}" y="{PT+12}" font-size="13" font-weight="600">{NAME[a]} <tspan font-size="10" class="mu">({a})</tspan></text>')
    g.append(f'<line class="xh" x1="0" x2="0" y1="{PT}" y2="{H-PB}" stroke="var(--muted)" stroke-width="1" visibility="hidden"/>')
    g.append(f'<rect x="{PL}" y="{PT}" width="{W-PL-PR}" height="{H-PT-PB}" fill="transparent" class="hit"/>')
    g.append('</svg>')
    data = dict(N=N, r=[round(v, 1) for v in Ir], s=[round(v, 1) for v in Is], p=[round(v, 1) for v in lin_pred],
                x0=PL, x1=W - PR, W=W)
    return ''.join(g), data

panels, pdata = [], {}
for a in ORDER:
    if a in first['areas']:
        s, d = panel(a, first['areas'][a]); panels.append(f'<div class="smw">{s}</div>'); pdata[a] = d

# ---------- across-session intercept test ----------
rows, allq = [], []
for a in ORDER:
    q, ns, sess, ends, endsh, err = [], [], [], [], [], []
    for sid, r in runs.items():
        if a not in r['areas']:
            continue
        re = r['areas'][a]['all']['real']
        q.append(re['intercept'] / re['slope'])     # = 1/nhalf estimate
        ns.append(r['areas'][a]['all']['N']); sess.append(sid)
        ends.append(re['I_mean'][-1]); endsh.append(r['areas'][a]['all']['shuf']['I_mean'][-1])
        err.append(re['masked']['lin']['err_end'])
    if not q:
        continue
    q = np.array(q); allq += list(q)
    if len(q) >= 2:
        t = q.mean() / (q.std(ddof=1) / np.sqrt(len(q))); p = 1 - stats.t.cdf(t, len(q) - 1)
    else:
        t, p = np.nan, np.nan
    nh = 1 / q.mean() if q.mean() > 0 else np.inf
    rows.append(dict(area=a, k=len(q), N=f'{min(ns)}–{max(ns)}' if len(ns) > 1 else str(ns[0]), pos=int((q > 0).sum()),
                     nhalf=nh, p=p, ratio=float(np.mean(np.array(ends) / np.array(endsh))), err=float(np.mean(err))))
allq = np.array(allq)
npos = int((allq > 0).sum()); pall = stats.binomtest(npos, len(allq), 0.5, alternative='greater').pvalue

def fmt_n(v):
    return '∞（无饱和迹象）' if not np.isfinite(v) else f'{v:,.0f}'
def fmt_p(v):
    return '—' if not np.isfinite(v) else (f'{v:.3f}' if v >= 0.001 else '&lt;0.001')
trs = ''.join(f"<tr><td class='mono'>{NAME[r['area']]}</td><td class='mono'>{r['k']}</td><td class='mono'>{r['N']}</td>"
              f"<td class='mono'>{r['pos']}/{r['k']}</td><td class='mono'>{fmt_n(r['nhalf'])}</td><td class='mono'>{fmt_p(r['p'])}</td>"
              f"<td class='mono'>{r['ratio']:.2f}</td><td class='mono'>{r['err']*100:+.0f}%</td></tr>" for r in rows)

# ---------- power simulation ----------
sim = json.load(open('sim_power.json'))
def cell(N, nh):
    k = f'N{N}_nhalf{nh}'
    return f"{sim[k]['pooled5_power']*100:.0f}%" if k in sim else '—'
srows = ''.join(f"<tr><td class='mono'>{N}</td>" + ''.join(f"<td class='mono'>{cell(N, nh)}</td>" for nh in ['None', 1000, 500, 250]) + '</tr>'
                for N in (50, 85, 146))

html = f'''
<div class="block">
  <h3>图 B1 · session 715093703：各区信息随 N 的增长 <span class="tag">实线 = real · 虚线 = shuffle（神经元相互独立）· 点线 = 只用前半段拟合的线性外推 · 灰底 = 被遮住的后半段</span></h3>
  <div class="legend"><span><i class="sw" style="background:var(--real)"></i>real</span><span><i class="sw" style="background:var(--ind)"></i>shuffle（虚线）</span><span><i class="sw" style="background:var(--muted)"></i>前半段线性外推（点线）</span><span class="muted">纵轴：Fisher information，rad⁻²；相邻 45° 方向 pair 的平均；已去偏</span></div>
  <div class="smgrid">{''.join(panels)}</div>
  <div class="smtip" role="status" aria-live="polite"></div>
  <div class="muted" style="font-size:13px">怎么读：如果后半段的实线明显低于点线，说明信息在变慢（饱和的迹象）。real 在 shuffle 之上，表示 noise correlation 反而<b>帮了忙</b>；在 shuffle 之下，表示它在限制信息。</div>
</div>

<div class="block">
  <h3>表 B2 · 跨 session 的饱和检验 <span class="tag">{len(runs)} 个 session（= {len(runs)} 只小鼠）· 指标 = 1/I 对 1/N 回归的截距 ÷ 斜率 = 1/n½</span></h3>
  <div class="tw"><table>
    <thead><tr><th>脑区</th><th>session 数</th><th>N 范围</th><th>截距 &gt; 0</th><th>n½（达到一半上限所需的 neuron 数）</th><th>单侧 p（截距 &gt; 0）</th><th>real ÷ shuffle（最大 N 处）</th><th>线性外推误差（最大 N 处）</th></tr></thead>
    <tbody>{trs}</tbody>
  </table></div>
  <div class="muted" style="font-size:13px">所有区合并（{len(allq)} 个"脑区 × session"）：截距 &gt; 0 的有 {npos} 个，sign test 单侧 p = {fmt_p(pall)}。合并用 sign test 而不是 t 检验，因为 LP、LGd 这类信息量低、N 小的区截距负得很大，会把均值拉偏。作为参照，Kafashan 和 Rumyantsev 估计的 n½ 都约为 500。外推误差为正，表示后半段实际值低于线性外推，即增长在变慢。</div>
</div>

<div class="block">
  <h3>表 B3 · 检测力模拟：我们的数据量能不能测出饱和？ <span class="tag">在已知真实 n½ 的模拟数据上跑同一条 pipeline · 每个方向 70 个 trial · 5 个 session 合并做截距 t 检验（α = 0.05）</span></h3>
  <div class="tw"><table>
    <thead><tr><th>每区 N</th><th>真实无饱和（假阳性）</th><th>n½ = 1000</th><th>n½ = 500</th><th>n½ = 250</th></tr></thead>
    <tbody>{srows}</tbody>
  </table></div>
  <div class="muted" style="font-size:13px">结论：Kafashan 式的"增量似然 + AIC"在 N ≤ 85 时几乎测不出饱和（即使 n½ = 100 也只有 20%）；N = 146 时也要 n½ ≤ 250 才行（n½ = 250 时 43%）。但<b>"截距跨 5 个 session"</b>在 N ≈ 85、n½ = 500 时检测力约 95%。所以单个 session 看不出饱和是预期之内的，主检验要用多个 session。</div>
</div>
<script>
(function(){{
  const D = {json.dumps(pdata)};
  const tip = document.querySelector('.smtip');
  document.querySelectorAll('svg.sm').forEach(svg => {{
    const d = D[svg.dataset.area]; if (!d) return;
    const hit = svg.querySelector('.hit'), xh = svg.querySelector('.xh');
    const move = e => {{
      const pt = svg.createSVGPoint(); pt.x = e.clientX; pt.y = e.clientY;
      const p = pt.matrixTransform(svg.getScreenCTM().inverse());
      let n = Math.round((p.x - d.x0) / (d.x1 - d.x0) * d.N); n = Math.max(1, Math.min(d.N, n));
      const x = d.x0 + n / d.N * (d.x1 - d.x0);
      xh.setAttribute('x1', x); xh.setAttribute('x2', x); xh.setAttribute('visibility', 'visible');
      tip.textContent = svg.dataset.area + ' · N = ' + n + ' · real ' + d.r[n-1] + ' · shuffle ' + d.s[n-1] + ' · 线性外推 ' + d.p[n-1] + ' rad⁻²';
    }};
    hit.addEventListener('pointermove', move);
    hit.addEventListener('pointerleave', () => {{ xh.setAttribute('visibility', 'hidden'); }});
  }});
}})();
</script>
'''
open(sys.argv[1], 'w').write(html)
for r in rows:
    print(r)
print('pooled p', pall, 'k', len(allq))
