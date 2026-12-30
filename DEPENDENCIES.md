# Dependency and licence inventory

| dependency | use | required | licence |
|---|---|---|---|
| Python 3.10+ standard library | everything | yes | PSF-2.0 |
| numpy >= 1.24 | numerical work | yes | BSD-3-Clause |
| opticalagent-core >= 0.9, < 0.10 | runs, reports, figures, length units | yes | MIT |
| threephotonsim >= 0.9.1, < 0.10 | vectorial focus (extra `excitation`) | no | MIT |
| matplotlib >= 3.7 | PNG figures (extra `figures`) | no | matplotlib licence (PSF-based) |

This repository contains no third-party source code and no vendor data. The coefficients in `src/ultrafastlab/data/materials.json` are published
numerical values; each entry names its publication and where the numbers were compared. The copies used for comparison include the
refractiveindex.info database, which is in the public domain (CC0). The licence of this repository is MIT (see LICENSE).
