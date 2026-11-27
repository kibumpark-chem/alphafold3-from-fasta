# alphafold3-from-fasta

Predict the structure of a protein or a complex with AlphaFold 3 on the Harvard FASRC cluster, starting from a FASTA file. **You do not need any cluster experience.** One command books the computers, runs AlphaFold 3 and emails you when the results are ready:

```bash
af3 my_complex.fasta
```

Behind that one command:
- **Sequence search (ordinary CPUs):** for each protein it collects related sequences (the MSA). Each protein is searched only once; later predictions that contain the same protein reuse the result.
- **Prediction (GPU):** it runs AlphaFold 3 on a graphics card big enough for your input.
- **Report:** it collects the scores of all predictions in one table and sends you one email.

Built and tested on Harvard FASRC (Cannon). On another Slurm cluster, one config file needs changing ([docs/ADAPTING_TO_YOUR_CLUSTER.md](docs/ADAPTING_TO_YOUR_CLUSTER.md)).

---

## For wet-lab users (no cluster experience needed)

### How the cluster works, in one minute

The cluster is a large group of shared computers. You do not run programs on it the way you do on your laptop. Instead you send a request for computer time, called a **job**. The job waits in a **queue** until a computer is free, then runs by itself. `af3` writes and sends these jobs for you.

While the jobs run you can close your browser; they keep going. You get one email at the end.

Words you will see:

| word | meaning |
|---|---|
| terminal (shell) | the window where you type commands |
| login node | the computer you land on when you log in. `af3` runs here for about a second; the real work runs on other computers |
| job, queue | a request for computer time; the waiting line for it |
| GPU | the graphics card AlphaFold 3 needs to predict a structure |
| MSA | the search for related sequences that comes before the prediction; the slow step |
| results folder | where `af3` puts your results: `af3_results` in the default folder you chose during setup, or inside the folder you are in |

### One-time setup (about 10 minutes)

1. **Account.** You need a FASRC cluster account and the FASRC VPN. Both are requested on the FASRC website (<https://www.rc.fas.harvard.edu>); your PI approves the account.
2. **Open a terminal in your browser.** Turn on the VPN, go to <https://rcood.rc.fas.harvard.edu>, open the *Clusters* menu and pick the shell. A window with a text prompt opens. (If you already use SSH, log in the usual way instead.)
3. **Download the program.** Paste this line and press Enter:
   ```bash
   git clone https://github.com/kibumpark-chem/alphafold3-from-fasta ~/af3
   ```
   The program is small (a few MB), so your home folder is fine for it. To put it elsewhere, for example next to your lab's data, use that folder instead of `~/af3` here and wherever this guide says `~/af3`.
4. **Run setup with your default folder.** Use a folder in your lab's storage (ask your lab for the path). It replaces your home folder, which holds only about 100 GB: results go to `DEFAULT/af3_results` and the model weights to `DEFAULT/af3_weights`.
   ```bash
   ~/af3/af3 setup --default-dir /path/to/your/lab/folder
   ```
   (Plain `~/af3/af3 setup` asks for the folder instead. Pressing Enter there skips it; results then go into `af3_results` inside whatever folder you run `af3` from.)
5. **Download the AlphaFold 3 weights (part of setup).** Setup then shows Google's non-commercial [terms of use](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md) and asks `Do you accept ... ? [y/N]`. Type `y` and press Enter. It downloads **your own copy** (~1 GB, a few minutes) into `DEFAULT/af3_weights`. Each user must download their own copy; do not copy someone else's weights file.
   - Setup is finished when it prints `Ready.` If it prints `NOT READY`, the weights are missing: run the setup line again and type `y`.
   - Already have the weights somewhere? Add `--weights /folder/with/af3.bin` to the setup line instead of downloading again.
   - Your choices are saved in `~/.af3fasta/settings.ini`. Run `af3 setup` again any time to see or change them.
6. **Log out and back in** (close the shell tab and open a new one). From then on you can type just `af3`. Until then, type `~/af3/af3` instead.

### Your first prediction, step by step

1. **Make a folder for your FASTA files and go into it.**
   ```bash
   mkdir -p ~/af3_projects/my_kinase
   cd ~/af3_projects/my_kinase
   ```
   The results go to `af3_results` in the default folder you chose during setup. To keep a project's results apart, add `--out my_kinase` to the `af3` commands below; that creates `my_kinase/` inside your results folder.
2. **Write the FASTA file.** Put every molecule that should be **in the same model** into one file. Use a plain-text editor (Notepad, or TextEdit in plain-text mode; not Word) and save it as `my_complex.fasta`:
   ```
   >my_kinase
   MSEQVEKLLRVSETGAPHR...
   >its_partner
   MKKLLVTAAALLLA...
   ```
   Upload it into the project folder with the *Files* menu of the same web page (*Home Directory* → `af3_projects` → `my_kinase` → *Upload*).
3. **Check before you submit.** This shows where the results will go, what would run (size, which GPU, roughly how long) and submits nothing. If the file has a mistake, the message names the line.
   ```bash
   af3 check my_complex.fasta
   ```
4. **Submit.** Afterwards you can close the browser.
   ```bash
   af3 my_complex.fasta
   ```
5. **Check progress whenever you like** (add the same `--out` if you used one):
   ```bash
   af3 status
   ```
   Each prediction shows as WAITING, RUNNING, DONE or FAILED, with details. Waiting a while is normal when the cluster is busy.
6. **Get the results.** After the email, download `best_models/` from your results folder with the *Files* menu and open the `.cif` files in ChimeraX, PyMOL or <https://molstar.org/viewer>.

A prediction typically takes 30 min to 3 h from start to finish, most of it the sequence search.

To try it out before writing your own file: `af3 check ~/af3/examples/01_monomer_ubiquitin.fasta`.

Commands at a glance:

| command | what it does |
|---|---|
| `cd FOLDER` | go into a folder (`cd ~` goes back to your home folder) |
| `ls` | list the files in the current folder |
| `af3 check FILE.fasta` | show what would run; submits nothing |
| `af3 FILE.fasta` | submit one prediction (one file = one model) |
| `af3 *.fasta` | submit every FASTA file in this folder, one prediction each |
| `af3 status` | progress of your predictions (`--out NAME` for a separate project) |
| `af3 cancel` | stop everything that is still waiting or running |
| `af3 setup` | see or change your default folder |
| `af3 help` | all options |

### What you get

```
af3_results/                 (your results folder; or the --out NAME folder)
  summary.csv                one row per prediction, best first (opens in Excel)
  HOW_TO_READ_RESULTS.txt    what pLDDT, pTM, ipTM and PAE mean, and their limits
  best_models/NAME.cif       top-ranked model: open in ChimeraX / PyMOL / molstar.org
  NAME/report.txt            scores per chain and chain pair, plus a plain-language verdict
  NAME/pae.png               predicted aligned error map (chain boundaries drawn in)
  NAME/...                   the complete AlphaFold 3 output (all 5 models)
```

Rules of thumb, from the AF3 documentation:
- **ipTM > 0.8:** a confident interface.
- **ipTM 0.6–0.8:** a grey zone.
- **ipTM < 0.6:** probably wrong. This is **not** proof that the molecules do not bind.
- **pLDDT < 50:** usually a disordered region.

### Writing the FASTA file: other molecules, copies

| you want | write |
|---|---|
| homodimer, trimer, … | `>my_protein copies=2` |
| DNA (one strand / both strands) | `>dna\|name` / `>dsdna\|name` |
| RNA | `>rna\|name` |
| ligand by PDB code | `>ligand\|ATP` (sequence line optional) |
| ligand by SMILES | `>smiles\|imatinib` + SMILES on the next line |
| ion | `>ion\|MG copies=2` |
| every sequence of a file as a separate prediction | `af3 --split many.fasta` |

Full description: [docs/INPUT_FORMAT.md](docs/INPUT_FORMAT.md). Ready-made examples: [examples/](examples/) (on the cluster: `~/af3/examples/`).

### Same partners, new client: the search is not repeated

The sequence search (MSA) is the slow step, and its result depends only on the protein's sequence. So `af3` searches each protein once and reuses the result in every later prediction that contains it. This happens automatically; there is no flag to set. Your FASTA files decide what is shared: any record you keep identical across files is searched once.

Example: [examples/08_msa_reuse_cct/](examples/08_msa_reuse_cct/) has two files with the same human CCT/TRiC ring (CCT1–CCT8) and a different client in each (TUBB8, ARMC6).

```bash
af3 check ~/af3/examples/08_msa_reuse_cct/     # both predictions: the 8 CCT chains say "new search, done once for 2 predictions"
af3 ~/af3/examples/08_msa_reuse_cct/cct_TUBB8.fasta     # or submit one file now ...
af3 check ~/af3/examples/08_msa_reuse_cct/cct_ARMC6.fasta   # ... and later: CCT1-CCT8 "MSA: reuse", ARMC6 "MSA: new search"
```

For your own project, make one FASTA file per client with the shared records copied in unchanged. If you keep the shared part in one file, a shell loop can write them:

```bash
for c in clients/*.fasta; do { cat ring.fasta; echo; cat "$c"; } > "ring_$(basename "$c")"; done
```

Where `af3` looks for an earlier search of the same sequence:
- **this results folder**;
- **every results folder you submitted from before.** `af3` keeps a list of them in `~/.af3fasta/msa_caches.txt`;
- **folders you name with `--msa-from`**:
  ```bash
  af3 --msa-from /path/to/labmate/af3_results my.fasta   # someone else's af3 results
  af3 --msa-from ~/old_af3_runs/ my.fasta                # plain AlphaFold 3 output (*_data.json files)
  ```

Good to know:
- Only an **identical** sequence is reused. A tag, a mutation or different domain boundaries make it a new protein, which is searched again.
- If an earlier batch is **still searching**, submit to the same results folder (the default one, unless you used `--out`). The new predictions then wait for those searches instead of starting the same searches again.

### When something goes wrong

| you see | what to do |
|---|---|
| `af3: command not found` | log out and back in after `setup`, or type `~/af3/af3` instead of `af3` |
| `No AlphaFold 3 results folder at ...` | the results are somewhere else: add the `--out` you used, or, if you did not choose a default folder during setup, `cd` into the folder where you ran `af3` |
| `ERROR:` about your FASTA file | the message names the file and line; fix it and run the same command again |
| `AlphaFold 3 weights are missing` | run `af3 setup` |
| a prediction is FAILED | `af3 status` shows the reason; the logs are in `_pipeline/logs/` inside the results folder. Send the results folder's path to whoever looks after `af3` in your lab |
| a prediction is STOPPED (time limit, cluster maintenance) | run the same `af3` command again; finished parts are kept |
| `Disk quota exceeded` | the folder is full. Run `af3 setup` and choose a default folder in your lab's storage |

Running the same command again is always safe: finished predictions are skipped, and queued ones are not submitted twice.

### Good habits on a shared cluster

- **Space:** your home folder holds about 100 GB in total. One prediction takes roughly 0.1 GB for a small complex and 2 GB for a large one (the 4800-token CCT example used 2.0 GB). Keep results in your lab's storage: `af3 setup --default-dir /lab/folder`.
- **Sharing:** GPU time is shared within your lab. Before submitting dozens of large predictions, check with your lab.
- **Cleaning up:** delete project folders you no longer need (*Files* menu → select → *Delete*).

---

## How it works (for computational people)

```
 af3 FILES                               login node, python3 (stdlib only), ~1 s
   parse FASTA -> AF3 JSON, validate (CCD codes, SMILES via RDKit), count tokens
   look up finished MSAs (this folder, earlier results folders, --msa-from) and link them in
   pick a GPU tier per prediction, pack them into jobs
   │
   ├─[CPU] af3-msa  (Slurm array, one task per NEW unique protein/RNA sequence)
   │        run_alphafold.py --norun_inference on a one-chain input -> msa_cache/KEY/data.json
   │           │ afterany (per array task: each GPU job waits only for its own chains)
   ├─[GPU] af3_NAME (one job per prediction, or several packed in one job)
   │        assemble.py: cached MSAs/templates -> full input
   │        run_alphafold.py --norun_data_pipeline
   │        postprocess.py: report.txt, pae.png, metrics, best_models/
   │        out of GPU memory? -> resubmits itself to the next bigger tier
   │           │ afterany
   └─[CPU] AF3_results_ready: summary.csv + one email (--mail-type=END)
```

**MSAs are searched per chain, once, and cached by sequence.**
- AF3 searches every chain on its own and pairs MSA rows across chains (by species) only at featurisation, from each chain's `pairedMsa`. So per-chain results reassembled into any complex give the same features as one combined run.
- A protein you model with 10 partners is searched once.
- All chains of a complex are searched in parallel, instead of one after another as in a plain `run_alphafold.py` call.
- Reuse across results folders: every submission records its cache in `~/.af3fasta/msa_caches.txt`. Later submissions look there and in `--msa-from` paths (results folders, cache folders, or `*_data.json` files, searched up to 3 levels deep). Matches are hard-linked (or copied) into the current cache, so each results folder stays self-contained. The code is in `af3fasta/msa_reuse.py`.
- For a lab-wide cache, set `msa_cache` in the config to a group-writable folder.

**GPU routing by token count** ([config/harvard_fasrc.ini](config/harvard_fasrc.ini)). AF3 pads every input to a bucket (256 … 5120 tokens), and the padded size decides memory:

| padded tokens | FASRC tier | GPU | measured / documented |
|---|---|---|---|
| ≤ 2048 | `mig` → `gpu_test` | A100 MIG 3g.20gb | 2048 fits (11.6 min per seed, 5 samples); 2560 runs out of memory |
| ≤ 5120 | `full` → `gpu,gpu_h200` (whichever starts first) | A100 80 GB / H200 141 GB | 5120 tokens on 80 GB (AF3 docs) |
| larger | `h200_xl` → `gpu_h200` + unified memory | H200 + spill to 256 GB RAM | slow but works |

How the planner places predictions:
- **Slot limits:** it respects per-user limits. `gpu_test` allows 2 jobs, queued + running; when both are used, small predictions are packed into the same jobs or spill over to the next tier.
- **Time limits:** limits come from the AF3 performance table scaled by the tier's measured speed, with 1.5× + 15 min of padding.
- **Memory fallback:** if the memory estimate is wrong, the job escalates itself.

**Safe to rerun.**
- Finished predictions with the same input hash are skipped.
- Queued ones are never submitted twice.
- Interrupted outputs are moved to `_pipeline/old/`.
- After a timeout or cancellation, run the same command again.

**Code layout and porting:** [docs/ADAPTING_TO_YOUR_CLUSTER.md](docs/ADAPTING_TO_YOUR_CLUSTER.md). Tests: `python3 -m unittest discover -s tests`.

**Power users:**
- AF3 JSON files (`"dialect": "alphafold3"`) are accepted next to FASTA. Use them for PTMs, covalent bonds, custom MSAs or templates. Missing MSAs are filled in from the cache.
- `af3 import-msa OLD_RUN_data.json` copies every MSA of earlier AF3 runs into the cache. `--msa-from` does the same for only the chains a submission needs.
- `--gpu TIER` forces a tier. `--seeds N` and `--samples N` change sampling.

## Not (yet) supported from FASTA

- Post-translational and nucleotide modifications, covalent ligands and glycans: use AF3 JSON.
- Single-sequence (no-MSA) mode for designed proteins: use AF3 JSON with `"unpairedMsa": ""`, `"pairedMsa": ""`, `"templates": []`.
- AlphaFold Server JSON.

## Terms and citation

- **Weights:** AlphaFold 3 weights are free for non-commercial use under Google DeepMind's [weights terms](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md). Every user must obtain them directly from Google (`af3 setup` does this).
- **Outputs:** predictions fall under the [output terms](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md).
- **Citation:** Abramson et al., *Accurate structure prediction of biomolecular interactions with AlphaFold 3*, Nature 630, 493–500 (2024).
- **Licence:** this pipeline is MIT-licensed (see LICENSE). The AF3 container and databases are provided on FASRC by FAS Research Computing.
