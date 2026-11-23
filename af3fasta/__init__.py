"""alphafold3-from-fasta: run AlphaFold 3 on a Slurm cluster starting from FASTA files.

Everything in this package runs on the login node with the system python3
(3.6 or newer, standard library only). Code that runs inside the AF3
container lives in ../jobs/.
"""
__version__ = '1.0.0'
