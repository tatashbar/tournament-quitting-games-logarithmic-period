#!/usr/bin/env python3
"""Exact regret, at every phase and for every player, of the 24 example profiles that
triangle_profile.py prints, computed with periodic_regret.py (the program of the
methods paper).  Usage: python3 triangle_examples.py outputs/triangle_profile.txt
"""
import json
import sys
from fractions import Fraction as F
from periodic_regret import verify_periodic

with open(sys.argv[1], encoding="utf-8") as stream:
    examples = json.load(stream)["examples"]
assert len(examples) == 24
checks = 0
ratios = []
mid = []
for f in examples:
    game = {"payoffs":[None]+f["payoffs"][1:],"never":f["never"]}
    got = verify_periodic({"game":game,"period":f["period"]})
    mx = got["all_phase_max_regret"]
    cap = F(f["bound"])
    assert mx <= cap, (f["name"], mx, cap)
    checks += len(f["period"])*f["n"]
    ratios.append(mx/cap)
    if f["n"] == 4 and len(f["period"]) == 48 and mx == F(1,4294967296):
        mid.append(f["name"])
assert checks == 3762 and max(ratios) == F(29,30) and len(mid) == 1
print(json.dumps({"status":"PASS", "examples":len(examples),"player_phase_checks":checks,
                  "max_bound_ratio":str(max(ratios)),"four_player_midpoint":mid[0],
                  "four_player_midpoint_regret":"1/4294967296"}, indent=2, sort_keys=True))
