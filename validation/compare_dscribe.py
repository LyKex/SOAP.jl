#!/usr/bin/env python3
"""
Compare SOAP.jl output against dscribe reference implementation.
"""

import numpy as np
from dscribe.descriptors import SOAP
from ase import Atoms
import json

def create_test_molecules():
    """Create test molecules for validation."""
    molecules = {}
    
    # H2O
    molecules['H2O'] = Atoms(
        symbols=['O', 'H', 'H'],
        positions=[
            [0.000, 0.000, 0.119],
            [0.000, 0.763, -0.474],
            [0.000, -0.763, -0.474]
        ]
    )
    
    # CO2
    molecules['CO2'] = Atoms(
        symbols=['O', 'C', 'O'],
        positions=[
            [-1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0]
        ]
    )
    
    # H2
    molecules['H2'] = Atoms(
        symbols=['H', 'H'],
        positions=[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.74]
        ]
    )
    
    # CH4
    molecules['CH4'] = Atoms(
        symbols=['C', 'H', 'H', 'H', 'H'],
        positions=[
            [0.0, 0.0, 0.0],
            [0.629, 0.629, 0.629],
            [-0.629, -0.629, 0.629],
            [-0.629, 0.629, -0.629],
            [0.629, -0.629, -0.629]
        ]
    )
    
    return molecules

def compute_dscribe_soap(molecule, params):
    """Compute SOAP descriptor using dscribe."""
    soap = SOAP(
        species=params['species'],
        periodic=params.get('periodic', False),
        r_cut=params['r_cut'],
        n_max=params['n_max'],
        l_max=params['l_max'],
        sigma=params.get('sigma', 1.0),
        rbf='gto',  # Gaussian type orbitals
        average='off',
        sparse=False
    )
    
    # Compute for all atoms
    descriptors = soap.create(molecule)
    
    return descriptors

def main():
    """Generate reference data for validation."""
    molecules = create_test_molecules()
    
    # Test parameters (matching our tests)
    test_configs = [
        {
            'name': 'small',
            'species': [1, 6, 8],
            'r_cut': 3.0,
            'n_max': 3,
            'l_max': 2,
            'sigma': 0.5
        },
        {
            'name': 'medium',
            'species': [1, 6, 8],
            'r_cut': 5.0,
            'n_max': 4,
            'l_max': 4,
            'sigma': 1.0
        }
    ]
    
    results = {}
    
    for config in test_configs:
        config_name = config.pop('name')
        results[config_name] = {}
        
        for mol_name, molecule in molecules.items():
            print(f"Computing {mol_name} with {config_name} config...")
            
            try:
                soap_descriptors = compute_dscribe_soap(molecule, config)
                
                # Store results
                results[config_name][mol_name] = {
                    'positions': molecule.get_positions().tolist(),
                    'atomic_numbers': molecule.get_atomic_numbers().tolist(),
                    'soap_descriptors': soap_descriptors.tolist(),
                    'params': config
                }
                
                print(f"  Shape: {soap_descriptors.shape}")
                print(f"  Descriptor[0] stats: min={soap_descriptors[0].min():.6f}, "
                      f"max={soap_descriptors[0].max():.6f}, "
                      f"mean={soap_descriptors[0].mean():.6f}")
                
            except Exception as e:
                print(f"  ERROR: {e}")
                results[config_name][mol_name] = {'error': str(e)}
        
        # Restore name for next iteration
        config['name'] = config_name
    
    # Save to JSON
    output_file = 'validation/dscribe_reference.json'
    with open(output_file, 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"\nReference data saved to {output_file}")
    
    # Print summary
    print("\nSummary:")
    for config_name, molecules_data in results.items():
        print(f"\n{config_name}:")
        for mol_name, data in molecules_data.items():
            if 'error' in data:
                print(f"  {mol_name}: ERROR")
            else:
                shape = np.array(data['soap_descriptors']).shape
                print(f"  {mol_name}: {shape}")

if __name__ == '__main__':
    main()
