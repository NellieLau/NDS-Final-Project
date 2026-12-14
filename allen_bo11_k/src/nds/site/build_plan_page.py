"""Embed the paper-figure crops (and optional chart data) into the plan page template.
Usage: python -I build_plan_page.py template.html fig_dir out.html [data.json]
{{NAME}} -> data URI of fig_dir/NAME.jpg ; {{DATA}} -> contents of data.json ;
{{INC_name}} -> contents of name.js next to this script
"""
import base64, re, sys
from pathlib import Path

tpl, fig_dir, out = sys.argv[1:4]
data = Path(sys.argv[4]).read_text() if len(sys.argv) > 4 else 'null'
html = Path(tpl).read_text()
here = Path(__file__).resolve().parent


def sub(m):
    name = m.group(1)
    if name == 'DATA':
        return data
    if name.startswith('INC_'):
        return (here / f'{name[4:]}.js').read_text()
    return 'data:image/jpeg;base64,' + base64.b64encode((Path(fig_dir) / f'{name}.jpg').read_bytes()).decode()


html = re.sub(r'\{\{(\w+)\}\}', sub, html)
Path(out).write_text(html)
print(out, len(html) // 1024, 'KB')
