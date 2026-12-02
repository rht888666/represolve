# -*- coding: utf-8 -*-
import io
p = 'R/density.R'
t = io.open(p, encoding='utf-8').read()
old = '''    if (obs_agreement < 0.15) {
        return("centroid_nn50")
    }
'''
new = '''    if (obs_agreement < 0.15) {
        # palette feasibility: nn50 needs >= 51 training units (~64 perturbations
        # at 5-fold 80% train); fall back to shrinkage on smaller panels.
        if (!is.null(n_perts) && !is.na(n_perts) && n_perts < 64) {
            return("lw_shrinkage")
        }
        return("centroid_nn50")
    }
'''
assert old in t
t = t.replace(old, new)
io.open(p, 'w', encoding='utf-8').write(t)
print('R route fallback patched')
