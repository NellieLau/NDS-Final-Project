"""Embed the paper-figure crops (and optional chart data) into the plan page template.
Usage: python -I build_plan_page.py template.html fig_dir out.html [data.json]
{{NAME}} -> data URI of fig_dir/NAME.jpg ; {{DATA}} -> contents of data.json ;
{{INC_name}} -> contents of name.js next to this script ; {{PNG_name}} -> data URI of <out dir>/figs/name.png
(figures: src/nds/site/make_site_figs.py)
"""
import base64, re, sys
from pathlib import Path

tpl, fig_dir, out = sys.argv[1:4]
data = Path(sys.argv[4]).read_text() if len(sys.argv) > 4 else 'null'
html = Path(tpl).read_text()
here = Path(__file__).resolve().parent


def web_png(path, max_w=1800):
    """embedded copy: at most max_w px wide (the 300-dpi file on disk is unchanged)"""
    from io import BytesIO
    from PIL import Image
    im = Image.open(path).convert('RGB')
    if im.width > max_w:
        im = im.resize((max_w, round(im.height * max_w / im.width)), Image.LANCZOS)
    buf = BytesIO(); im.quantize(256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE).save(buf, 'PNG', optimize=True)
    return buf.getvalue()


def sub(m):
    name = m.group(1)
    if name == 'DATA':
        return data
    if name.startswith('INC_'):
        return (here / f'{name[4:]}.js').read_text()
    if name.startswith('PNG_'):
        return 'data:image/png;base64,' + base64.b64encode(web_png(Path(out).parent / 'figs' / f'{name[4:]}.png')).decode()
    return 'data:image/jpeg;base64,' + base64.b64encode((Path(fig_dir) / f'{name}.jpg').read_bytes()).decode()


html = re.sub(r'\{\{(\w+)\}\}', sub, html)
Path(out).write_text(html)
print(out, len(html) // 1024, 'KB')
