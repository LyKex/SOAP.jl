#!/usr/bin/env python3
"""
Compare SOAP.jl vs dscribe with crossover=False (single-species only).
"""

import numpy as np
from dscribe.descriptors import SOAP
from ase import Atoms
import json

def main():
    # Simple H2 molecule
    h2 = Atoms(
        symbols=['H', 'H'],
        positions=[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.74]
        ]
    )
    
    # Simple parameters (single-species, so effectively no crossover)
    params = {
        'species': [1],  # Only H - single species means no cross-species terms
        'r_cut': 3.0,
        'n_max': 2,
        'l_max': 1,
        'sigma': 0.5
    }
    
    soap = SOAP(
        species=params['species'],
        periodic=False,
        r_cut=params['r_cut'],
        n_max=params['n_max'],
        l_max=params['l_max'],
        sigma=params['sigma'],
        rbf='gto',
        average='off',
        sparse=False
    )
    
    # Compute for first H atom
    desc = soap.create(h2, centers=[0])
    
    print("=" * 60)
    print("dscribe SOAP (crossover=False)")
    print("=" * 60)
    print(f"Parameters: {params}")
    print(f"\nDescriptor shape: {desc.shape}")
    print(f"Expected length: n_species=1, l_max=1, n_max=2")
    print(f"  → (l_max+1) × n_max×(n_max+1)/2 = 2 × 3 = 6")
    print(f"\nDescriptor values:")
    for i, val in enumerate(desc[0]):
        print(f"  [{i:2d}] = {val:20.15f}")
    
    print(f"\nStatistics:")
    print(f"  min  = {desc[0].min():.15e}")
    print(f"  max  = {desc[0].max():.15e}")
    print(f"  mean = {desc[0].mean():.15e}")
    print(f"  norm = {np.linalg.norm(desc[0]):.15e}")
    
    # Save to JSON
    result = {
        'molecule': 'H2',
        'positions': h2.get_positions().tolist(),
        'atomic_numbers': h2.get_atomic_numbers().tolist(),
        'params': params,
        'descriptor': desc[0].tolist()
    }
    
    with open('validation/h2_nocross_reference.json', 'w') as f:
        json.dump(result, f, indent=2)
    
    print(f"\nSaved to validation/h2_nocross_reference.json")

if __name__ == '__main__':
    main()
