#!/usr/bin/env python
"""
Release file: 10_HipSci_eQTL_pQTL_lookup/02_h5_structure.pyInspection only: structure of a HipSci QTL .h5 file (Mirauta et al. 2020): root attributes, groups, datasets, first features and example SNP ids."""
import sys, h5py, numpy as np
f = h5py.File(sys.argv[1], "r")
print("FILE", sys.argv[1]); print("root attrs:", dict(f.attrs)); keys = list(f.keys()); print("n root keys:", len(keys), "first:", keys[:5])
def show(name, obj):
    if isinstance(obj, h5py.Dataset): print("  DS", name, obj.shape, obj.dtype, dict(obj.attrs))
    else: print("  GRP", name, dict(obj.attrs))
k0 = keys[0]; print("--- first key:", k0, "type:", type(f[k0]).__name__)
f[k0].visititems(show) if isinstance(f[k0], h5py.Group) else show(k0, f[k0])
for k in keys[1:3]:
    print("--- key:", k); f[k].visititems(show) if isinstance(f[k], h5py.Group) else show(k, f[k])
