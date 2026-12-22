"""Emit the GitHub Actions matrices for a scope: call jobs and compare jobs."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import config

scope = config.SCOPES[sys.argv[1]]
calls, compares = [], []
for s in scope["samples"]:
    for ri, region in enumerate(scope["regions"]):
        compares.append({"sample": s, "region": region, "rid": ri})
        for fc in config.SAMPLES[s]["flowcells"]:
            for m in config.BASECALLS:
                calls.append({"sample": s, "flowcell": fc, "model": m, "region": region, "rid": ri})
print(f"calls={json.dumps({'include': calls})}")
print(f"compares={json.dumps({'include': compares})}")
