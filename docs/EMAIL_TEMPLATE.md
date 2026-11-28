# Email template for wet-lab collaborators

Copy, fill in the bracketed parts, and send. Put your lab's storage folder in `[lab folder]` (for example a folder under your lab's share); it becomes everyone's default folder. If the GitHub repository is private, replace the `git clone` line with the shared path (see the variant at the bottom).

---

**Subject:** Running AlphaFold 3 on the Harvard cluster yourself

Hi [name],

You can now run AlphaFold 3 on the FASRC cluster yourself, with one command per prediction. No cluster experience is needed.

**Log in to the cluster.** Open the terminal on your own computer (Mac: Applications → Utilities → Terminal; Windows 10/11: Start menu → "Terminal") and type, with your FASRC username:

```
ssh USERNAME@login.rc.fas.harvard.edu
```

Enter your FASRC password (nothing shows while you type) and then the 6-digit OpenAuth code from your phone. No VPN is needed. (Prefer the browser? Turn on the FASRC VPN, go to https://rcood.rc.fas.harvard.edu and open the shell from the "Clusters" menu; its "Files" menu uploads and downloads files.)

**Once: install (about 10 minutes).** Paste these two lines:

```
git clone https://github.com/kibumpark-chem/alphafold3-from-fasta ~/af3
~/af3/af3 setup --default-dir [lab folder]/[your name]
```

- The default folder is used instead of your home folder, which is small: your results go to `[lab folder]/[your name]/af3_results`.
- Setup then downloads your own copy of the AlphaFold 3 weights (~1 GB). When it asks whether you accept Google's non-commercial terms, type `y`.
- Setup is finished when it prints `Ready.` If it prints `NOT READY`, run the setup line again and type `y`.
- Log out (`exit`) and log in again afterwards; from then on you can type just `af3`.

**First try (about 30–60 min):** predict the example protein that comes with the program:

```
af3 check ~/af3/examples/01_monomer_ubiquitin.fasta     # shows what will run; submits nothing
af3 ~/af3/examples/01_monomer_ubiquitin.fasta           # submits it
```

**Every time.** Put the sequences you want modelled together in one FASTA file, then run:

```
af3 check my_complex.fasta     # shows what will run; submits nothing
af3 my_complex.fasta           # submits it
```

What happens next:
- **Timing:** you get an email when it is done, usually within 1–3 hours. You can close the browser meanwhile. Most of the time is the sequence search, which is reused whenever you predict the same protein again.
- **Progress:** check it any time with `af3 status`, from any folder.
- **Results:** everything lands in `[lab folder]/[your name]/af3_results/`:
  - `best_models/` has the model, which opens in ChimeraX or PyMOL,
  - `summary.csv` has the confidence scores,
  - `HOW_TO_READ_RESULTS.txt` explains what the scores mean.
- **A separate project:** add `--out my_project` to the commands; it gets its own folder next to `af3_results`.
- **Several predictions:** give several files (`af3 *.fasta`).
- **Homodimer:** add `copies=2` to the header.
- **DNA, RNA, ligands:** start the header with `dna|`, `rna|` or `ligand|`, e.g. `>ligand|ATP`.

Step-by-step guide and troubleshooting: https://github.com/kibumpark-chem/alphafold3-from-fasta#for-wet-lab-users-no-cluster-experience-needed
Examples: https://github.com/kibumpark-chem/alphafold3-from-fasta/tree/main/examples

[Your name]

---

### Variant without GitHub (lab members with access to the lab share)

Replace the install block with:

```
/n/.../alphafold3-from-fasta/af3 setup --default-dir [lab folder]/[your name]     # once
```

and use `/n/.../alphafold3-from-fasta/af3` wherever the email says `af3` until they have logged out and back in.
