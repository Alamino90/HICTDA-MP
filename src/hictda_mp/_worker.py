# SPDX-License-Identifier: Apache-2.0
# Runs in a separate process because hic-straw can terminate Python on bad input.
import json
import sys

import hicstraw
import numpy as np

job = json.loads(sys.argv[1])
h = hicstraw.HiCFile(job["hic"])
if job["task"] == "info":
    with open(job["out"], "w") as f:
        json.dump(dict(genome=h.getGenomeID(), res=list(h.getResolutions()),
                       chroms={c.name: c.length for c in h.getChromosomes()}), f)
else:
    a, b = job["g0"], job["g1"]
    z = h.getMatrixZoomData(job["chrom"], job["chrom"], "observed", job["norm"], "BP", job["res"])
    np.save(job["out"], np.asarray(z.getRecordsAsMatrix(a, b, a, b), float))
