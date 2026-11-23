"""Regenerate data/ccd_heavy_atoms.tsv.gz from the CCD bundled with AlphaFold 3.

The submit script uses this table on the login node (no container needed) to
  * check that a ligand CCD code exists (catches typos before anything is queued), and
  * count ligand tokens (AF3 uses one token per heavy atom of a ligand).

Run inside the AF3 container, e.g.
  singularity exec alphafold_3.0.1.sif python data/make_ccd_table.py data/ccd_heavy_atoms.tsv.gz
"""
import gzip
import sys

from alphafold3.constants import chemical_components as cc

ccd = cc.Ccd()
rows = []
for code in sorted(ccd.keys()):
    d = ccd.get(code)
    syms = d.get('_chem_comp_atom.type_symbol') or ()
    heavy = sum(1 for s in syms if s.upper() not in ('H', 'D'))
    name = (d.get('_chem_comp.name') or ('',))[0].replace('\t', ' ').replace('\n', ' ').strip()
    if len(name) > 40:
        name = name[:37] + '...'
    rows.append(f'{code}\t{heavy}\t{name}')
with gzip.open(sys.argv[1], 'wt') as f:
    f.write('# code\theavy_atoms\tname  (from the PDB Chemical Component Dictionary bundled with AlphaFold 3)\n')
    f.write('\n'.join(rows) + '\n')
print(f'{len(rows)} components written to {sys.argv[1]}')
