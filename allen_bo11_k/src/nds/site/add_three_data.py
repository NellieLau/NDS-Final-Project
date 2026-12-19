"""Build src/nds/site/main_data.json for the figure scripts from its four parts (run from the repo root, after
make_results_data.py, make_fig_data.py and src/mech/three_methods.py):
  NC, V1, PM, AM  <- src/nds/site/curves_v1_pm_am.json   (I(N) curves of V1/PM/AM, prerequisite figure)
  res             <- src/nds/site/results_abc.json       (make_results_data.py)
  fig             <- src/nds/site/figs_abc.json          (make_fig_data.py)
  three           <- results/mech/three_methods_site.json (src/mech/three_methods.py)
Usage: python -I src/nds/site/add_three_data.py"""
import json
S = 'src/nds/site/'
d = json.load(open(S + 'curves_v1_pm_am.json'))
d['res'] = json.load(open(S + 'results_abc.json'))
d['fig'] = json.load(open(S + 'figs_abc.json'))
d['three'] = json.load(open('results/mech/three_methods_site.json'))
json.dump(d, open(S + 'main_data.json', 'w'))
print('main_data.json:', list(d))
