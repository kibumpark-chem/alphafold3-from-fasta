# Input format

## The one rule

**One FASTA file = one prediction.** Every sequence in the file becomes a chain of the same model.

```
>my_kinase
MSEQVE...
>my_inhibitor_protein
MKKLLV...
```

This file gives one model of the two proteins together. To predict them separately, put them in two files, or use `--split` (below).

The prediction is named after the file (`my_complex.fasta` → `my_complex`). Allowed sequence formats:
- lowercase letters,
- line breaks inside a sequence,
- GenBank-style numbers,
- a trailing `*`.

## Several predictions at once

```bash
af3 a.fasta b.fasta c.fasta      # three predictions
af3 my_folder/                   # every .fasta/.fa/.json file in the folder
af3 --split many.fasta           # every sequence in many.fasta is its own prediction
```

With `--split`, each prediction is named after its header.

## Chain types

By default every sequence is a **protein**. Other molecules need a `type|` prefix at the start of the header:

| header | what it is | sequence line |
|---|---|---|
| `>name` or `>protein\|name` | protein | amino acids |
| `>dna\|name` | one DNA strand | A C G T |
| `>dsdna\|name` | double-stranded DNA: the reverse-complement strand is added for you (2 chains) | A C G T |
| `>rna\|name` | RNA | A C G U |
| `>ligand\|name` | small molecule: a CCD code (`ATP`, `HEM`, `NAG`, …) **or** a SMILES string | `ATP` or `CC(=O)Oc1ccccc1C(=O)O` |
| `>ccd\|name` | small molecule, CCD code only | `ATP` |
| `>smiles\|name` | small molecule, SMILES only | `CC(=O)Oc1ccccc1C(=O)O` |
| `>ion\|MG` | ion (any CCD code: `MG`, `ZN`, `CA`, `NA`, `CL`, `MN`, `FE2`, …) | can be left empty |

- **CCD codes** are the 1–5 character names the PDB uses for ligands. Look them up at <https://www.ebi.ac.uk/pdbe-srv/pdbechem/> or on any RCSB entry page.
  - The code is checked against the PDB dictionary before anything is submitted, so a typo fails immediately.
  - For `ligand|`, `ccd|` and `ion|`, the sequence line can be left out. The name is then used as the code: `>ion|ZN`.
- **SMILES** strings are checked with RDKit before submission.
  - A very short all-capital SMILES such as `CCO` is also a CCD code. `ligand|` reads it as the CCD code, and `af3` prints a warning saying so. Use `smiles|` to be explicit.
- **UniProt headers** work as they are. `>sp|P61221|ABCE1_HUMAN ATP-binding cassette…` is read as a protein named `ABCE1_HUMAN`.

## Copies (homo-oligomers, several ligands)

Add `copies=N` anywhere in a header:

```
>GCN4_zipper copies=2
RMKQLEDKVEELLSKNYHLENEVARLKKLVGER
>ligand|ATP copies=2
>ion|MG copies=2
```

Writing the same record twice gives the same result.

## ColabFold-style `:`

A `:` inside a polymer sequence separates chains of the same type (`SEQA:SEQB`). Together with `--split`, this lets one file hold many different complexes:

```
>pair1
MKT...:MQI...
>pair2
MKT...:MSE...
```

## Chain letters

Chains are lettered in file order: A, B, C, …, Z, AA, BA, … Copies get consecutive letters.

`af3 check file.fasta` prints the letter of every chain and what it was read as. Run it if you are unsure.

## Examples

Ready-made files are in [`examples/`](../examples). Run `af3 check examples/` to see how each is read.

| file | shows |
|---|---|
| `01_monomer_ubiquitin.fasta` | single protein |
| `02_heterodimer_abce1_eif3j.fasta` | two proteins, UniProt headers |
| `03_homodimer_gcn4_zipper.fasta` | `copies=2` |
| `04_protein_dna_zinc.fasta` | protein + `dsdna` + zinc ions |
| `05_kinase_drug_smiles.fasta` | protein + drug as SMILES |
| `06_protein_cofactors_ccd.fasta` | protein + FeS clusters, ATP, Mg²⁺ by CCD code |
| `07_many_monomers_use_split.fasta` | `--split` and `:` |

## Anything FASTA cannot express: AF3 JSON

Some inputs need AlphaFold 3's own JSON format:
- post-translational modifications,
- covalent bonds (glycans, covalent ligands),
- user-provided MSAs or templates,
- custom CCD entries,
- specific seeds.

Write the JSON ([AF3 input documentation](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md)) and pass it like a FASTA file:

```bash
af3 my_glycoprotein.json
```

The JSON must use `"dialect": "alphafold3"`. How the pipeline handles it:
- **Kept as written:** your seeds, and every field you set.
- **Searched for you:** MSAs, for protein/RNA chains that have no `unpairedMsa`/`unpairedMsaPath`, cached like any FASTA chain.
- **Relative paths** in the JSON are resolved from the JSON file's folder.
- **AlphaFold Server JSON** is not supported; write those inputs as FASTA instead.

## Size limits

Size is counted in **tokens**:
- one per amino acid or nucleotide,
- one per heavy atom of a ligand (ATP = 31).

`af3 check` prints the count. AF3 pads every input to a fixed size (256, 512, …, 5120), and the padded size picks the GPU (see the README). There is no hard upper limit. Above ~5000 tokens, jobs need the largest GPUs and take hours per seed. Above ~8000, consider predicting sub-complexes.
