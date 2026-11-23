# Email template for wet-lab collaborators

Copy, adjust the bracketed parts, and send. If the GitHub repository is private, replace the `git clone` line with the shared path (see the variant at the bottom).

---

**Subject:** Running AlphaFold 3 on the Harvard cluster yourself (2 commands)

Hi [name],

You can now run AlphaFold 3 on the FASRC cluster with a single command. Open a terminal on the cluster. The easiest way is in a web browser:
- turn on the FASRC VPN,
- go to https://rcood.rc.fas.harvard.edu,
- open the shell from the "Clusters" menu.

The same site's "Files" menu uploads your FASTA files.

**Once** (about 2 minutes; type `y` to accept Google's non-commercial terms for the model):

```
git clone https://github.com/kibumpark-chem/alphafold3-from-fasta ~/af3 && ~/af3/af3 setup
```

**Every time.** Put the sequences you want modelled together in one FASTA file, then run:

```
~/af3/af3 my_complex.fasta
```

What happens next:
- **Timing:** you get an email when it is done, usually within 1–3 hours. Most of that is the sequence search, which is reused if you predict the same protein again.
- **Progress:** check it any time with `~/af3/af3 status`.
- **Results:** everything lands in `af3_results/`:
  - `best_models/` has the model, which opens in ChimeraX or PyMOL,
  - `summary.csv` has the confidence scores,
  - `HOW_TO_READ_RESULTS.txt` explains what the scores mean.
- **Several predictions:** give several files (`~/af3/af3 *.fasta`).
- **Homodimer:** add `copies=2` to the header.
- **DNA, RNA, ligands:** start the header with `dna|`, `rna|` or `ligand|`, e.g. `>ligand|ATP`.
- **Before submitting:** `~/af3/af3 check my_complex.fasta` shows what will be run, without running it.

Examples: https://github.com/kibumpark-chem/alphafold3-from-fasta/tree/main/examples

[Your name]

---

### Variant without GitHub (lab members with access to the lab share)

Replace the two command blocks with:

```
/n/.../alphafold3-from-fasta/af3 setup               # once
/n/.../alphafold3-from-fasta/af3 my_complex.fasta    # every time
```
