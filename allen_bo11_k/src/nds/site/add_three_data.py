"""Merge results/mech/three_methods_site.json into main_data.json as key "three" (run after make_results_data.py).
Usage (from the repo root): python -I src/nds/site/add_three_data.py"""
import json
p = 'src/nds/site/main_data.json'
d = json.load(open(p))
d['three'] = json.load(open('results/mech/three_methods_site.json'))
json.dump(d, open(p, 'w'))
print('three:', list(d['three']))
