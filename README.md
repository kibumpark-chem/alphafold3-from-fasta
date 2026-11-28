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

1. [How the cluster works, in one minute](#1-how-the-cluster-works-in-one-minute)
2. [Before you start](#2-before-you-start)
3. [One-time setup](#3-one-time-setup-about-15-minutes)
4. [Your first prediction, with an example file](#4-your-first-prediction-with-an-example-file)
5. [Predicting your own proteins](#5-predicting-your-own-proteins)
6. [Following your predictions](#6-following-your-predictions)
7. [Reading the results](#7-reading-the-results)
8. [Many predictions with the same partners](#8-many-predictions-with-the-same-partners)
9. [When something goes wrong](#9-when-something-goes-wrong)
10. [Good habits on a shared cluster](#10-good-habits-on-a-shared-cluster)
11. [Commands at a glance](#11-commands-at-a-glance)

### 1. How the cluster works, in one minute

The cluster is a large group of shared computers in a data centre. You reach it over the internet and type commands into a **terminal**. You do not run programs there the way you do on your laptop. Instead you send a request for computer time, called a **job**. The job waits in a **queue** until a computer is free, then runs by itself. `af3` writes and sends these jobs for you.

While the jobs run you can log out (`exit`), close the terminal or turn off your laptop; they keep going. You get one email at the end.

Words you will see:

| word | meaning |
|---|---|
| terminal (shell) | the window where you type commands. Type a command, then press Enter. Your own computer has one built in |
| SSH | the way your terminal logs in to the cluster: `ssh` + your username + the cluster's address |
| path | the address of a file or folder, e.g. `/n/holylabs/LABS/my_lab/Users/me/af3`. `~` is short for your home folder |
| home folder | your personal folder on the cluster. It is small (about 100 GB) |
| default folder | a bigger folder, usually in your lab's storage, that `af3` uses instead of your home folder. You choose it once during setup |
| login node | the computer you land on when you log in. `af3` runs here for about a second; the real work runs on other computers |
| job, queue | a request for computer time; the waiting line for it |
| GPU | the graphics card AlphaFold 3 needs to predict a structure |
| MSA | the search for related sequences that comes before the prediction; the slow step |

### 2. Before you start

- [ ] **A FASRC cluster account** with cluster access, requested on the FASRC website (<https://www.rc.fas.harvard.edu>); your PI approves it. This can take a few days, so do it first. You need three things from it:
  - your **FASRC username** (e.g. `jharvard`; not your email address and not your HarvardKey),
  - your **FASRC password**, set with the link in your account email,
  - the **OpenAuth two-factor code** set up on your phone (Google Authenticator, Duo or a similar app). This is FASRC's own code, not your HarvardKey two-factor.
- [ ] **The path of your lab's storage folder.** Ask your PI or a labmate. A personal subfolder there (for example `/n/holylabs/LABS/my_lab/Users/me/af3`) becomes your default folder.
- [ ] **About 15 minutes** for the setup below.

### 3. One-time setup (about 15 minutes)

1. **Log in to the cluster from your own computer's terminal.**
   - **Open a terminal.** Mac: *Applications* → *Utilities* → *Terminal*. Windows 10 or 11: open the Start menu, type `Terminal` (or `PowerShell`) and open it. Linux: open the Terminal app.
   - **Connect.** Type this, with your FASRC username instead of `USERNAME`, and press Enter:
     ```bash
     ssh USERNAME@login.rc.fas.harvard.edu
     ```
   - The very first time, it asks `Are you sure you want to continue connecting (yes/no)?`. Type `yes` and press Enter.
   - Type your FASRC **password** and press Enter. Nothing appears on the screen while you type it; that is normal.
   - At `Verification code:`, type the current 6-digit **OpenAuth** code from your phone and press Enter. If you mistyped and are asked again, wait for a new code; the same code cannot be used twice.
   - You are in when the prompt shows the cluster's name, such as `[USERNAME@holylogin05 ~]$`. Every command from here on is typed into this window. No VPN is needed for this.

   To paste into the terminal: Cmd+V on a Mac; Ctrl+V or a right-click in Windows Terminal (in some terminals Ctrl+Shift+V). To leave the cluster, type `exit`.

   *No terminal, or prefer the browser?* Turn on the FASRC VPN, go to <https://rcood.rc.fas.harvard.edu> (Open OnDemand), log in, open the *Clusters* menu and pick the shell. Everything below works the same there.
2. **Download the program.** Paste this line and press Enter:
   ```bash
   git clone https://github.com/kibumpark-chem/alphafold3-from-fasta ~/af3
   ```
   This copies the program (a few MB) into a folder called `af3` in your home folder.
3. **Run setup with your default folder.** Replace the path with your own lab folder from step 2 of *Before you start*:
   ```bash
   ~/af3/af3 setup --default-dir /n/holylabs/LABS/my_lab/Users/me/af3
   ```
   Setup checks that the cluster has AlphaFold 3 and its databases, and remembers your default folder. Your results will go to `DEFAULT/af3_results`, and the model weights to `DEFAULT/af3_weights`.
4. **Download the AlphaFold 3 weights** (setup does this next). It shows Google's non-commercial [terms of use](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md) and asks `Do you accept these terms ... ? [y/N]`. Type `y` and press Enter. It then downloads **your own copy** (~1 GB, a few minutes). Each user must download their own copy; do not copy someone else's weights file.
5. **Let setup create the `af3` command.** Setup puts an `af3` shortcut in `~/bin` and, if your terminal does not already look there, adds one line to the file `~/.bashrc` so that every terminal finds it. You do not need to do anything; it prints `af3 on PATH ADDED` when it adds the line.
6. **Check that it says `Ready.`** at the end. If it says `NOT READY`, the weights are missing: run the setup line again and type `y`.
7. **Log in again** (type `exit`, then the same `ssh` line), then type:
   ```bash
   af3 help
   ```
   If you see the help text, you are done. If you see `af3: command not found`, see [section 9](#9-when-something-goes-wrong). Until it works you can always type `~/af3/af3` instead of `af3`.

Good to know:
- Your choices are saved in `~/.af3fasta/settings.ini`. Run `af3 setup` again any time to see or change them.
- Plain `~/af3/af3 setup` (without `--default-dir`) asks for the default folder instead. Pressing Enter there skips it; results then go into an `af3_results` folder inside whatever folder you run `af3` from.
- Already have the weights somewhere? Add `--weights /folder/with/af3.bin` to the setup line instead of downloading them again.

### 4. Your first prediction, with an example file

The program comes with example files in `~/af3/examples/`. The first one is ubiquitin, a small, well-known protein, so it is quick and cheap to run.

1. **Look at the example file** (optional):
   ```bash
   cat ~/af3/examples/01_monomer_ubiquitin.fasta
   ```
   ```
   >sp|P0CG48|UBC_HUMAN Ubiquitin (residues 1-76 of polyubiquitin-C)
   MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG
   ```
   A FASTA file has a header line starting with `>` (the name), then the sequence.
2. **Check it.** This shows what would happen and submits nothing:
   ```bash
   af3 check ~/af3/examples/01_monomer_ubiquitin.fasta
   ```
   You should see something like this:
   ```
   Results folder: /n/holylabs/LABS/my_lab/Users/me/af3/af3_results

   Predictions (1), 1 seed(s) x 5 samples each:
     01_monomer_ubiquitin   76 tokens (padded 256)  ->  A100 MIG slice, 20 GB (gpu_test) [mig]  ~6 min
         A        protein UBC_HUMAN (76 aa)            MSA: new search
   ...
   Check only: nothing was submitted. Run the same command without "check" to submit.
   ```
   It tells you where the results will go, the size (76 tokens = 76 amino acids), which GPU it picks, the GPU time (~6 min), and that the sequence search (MSA) still has to run.
3. **Submit it.** Same command, without `check`:
   ```bash
   af3 ~/af3/examples/01_monomer_ubiquitin.fasta
   ```
   It prints the job numbers and returns to the prompt within seconds. You can now log out (`exit`); the jobs keep running.
4. **Check progress whenever you like:**
   ```bash
   af3 status
   ```
   It goes from WAITING (sequence search, about 15–30 min, plus time in the queue) to RUNNING (a few minutes on the GPU) to DONE. [Section 6](#6-following-your-predictions) explains every status.
5. **Wait for the email.** It comes from Slurm, the cluster's job system, with `AF3_results_ready` in the subject. It goes to the email address of your FASRC account. For ubiquitin, expect it 30–60 min after submitting, longer if the cluster is busy.
6. **Look at the result.** `af3 status` now shows something like:
   ```
   01_monomer_ubiquitin   DONE   ranking 0.85  pTM 0.85  ipTM -  pLDDT 92  -> best_models/01_monomer_ubiquitin.cif
   ```
   pLDDT 92 and pTM 0.85 mean AlphaFold 3 is very confident about this fold. ipTM is `-` because there is only one chain. To see the model, download `best_models/01_monomer_ubiquitin.cif` from your results folder (see [section 7](#7-reading-the-results)) and open it in ChimeraX, PyMOL or <https://molstar.org/viewer>.

**Next, try a complex:** `af3 ~/af3/examples/02_heterodimer_abce1_eif3j.fasta` predicts two proteins together and reports ipTM, the confidence in how they sit relative to each other. In our test it came out around 0.55, a real example of an uncertain interface (see [section 7](#7-reading-the-results)).

### 5. Predicting your own proteins

1. **Write a FASTA file.** Put every molecule that should be **in the same model** into one file: one header line starting with `>` and a name, then the sequence in one-letter code. Use a plain-text editor (Notepad, or TextEdit in plain-text mode; not Word) and save it with the ending `.fasta`, e.g. `my_complex.fasta`:
   ```
   >my_kinase
   MSEQVEKLLRVSETGAPHR...
   >its_partner
   MKKLLVTAAALLLA...
   ```
   One file = one prediction = one model. The file name becomes the prediction's name.
2. **Copy the file to the cluster.** First make a folder for it, in your cluster terminal:
   ```bash
   mkdir -p ~/af3_inputs
   ```
   Then open a **second terminal on your own computer** (not logged in to the cluster), go to the folder with the file, and copy it. It asks for your password and a verification code again:
   ```bash
   cd Desktop          # or wherever my_complex.fasta is
   scp my_complex.fasta USERNAME@login.rc.fas.harvard.edu:~/af3_inputs/
   ```
   (In Open OnDemand instead: *Files* menu → *Home Directory* → `af3_inputs` → *Upload*.)
3. **Go into that folder, check, then submit:**
   ```bash
   cd ~/af3_inputs
   af3 check my_complex.fasta
   af3 my_complex.fasta
   ```
   If the file has a mistake, `check` names the line. Fix it and run the command again. The results still go to your default folder (`DEFAULT/af3_results`), wherever the FASTA file is.

Other kinds of molecules, written in the header:

| you want | write |
|---|---|
| homodimer, trimer, … | `>my_protein copies=2` |
| DNA (one strand / both strands) | `>dna\|name` / `>dsdna\|name` |
| RNA | `>rna\|name` |
| ligand by PDB code | `>ligand\|ATP` (sequence line optional) |
| ligand by SMILES | `>smiles\|imatinib` + SMILES on the next line |
| ion | `>ion\|MG copies=2` |

Several predictions at once:
- **Several files:** `af3 *.fasta` submits every FASTA file in the folder, one prediction each.
- **One file, every sequence on its own:** `af3 --split many.fasta`.
- **A separate project:** add `--out my_project` to the commands. Its results go to `DEFAULT/my_project` instead of `DEFAULT/af3_results`; use the same `--out` with `af3 status`.

Full input description: [docs/INPUT_FORMAT.md](docs/INPUT_FORMAT.md). More examples: [examples/](examples/) (on the cluster: `~/af3/examples/`).

### 6. Following your predictions

`af3 status` shows one line per prediction. With a default folder it works from any folder; add `--out NAME` if you used one when submitting.

| status | meaning | what to do |
|---|---|---|
| WAITING | in the queue: the sequence search is running, or the job waits for a free GPU | nothing; waiting minutes to hours is normal when the cluster is busy |
| RUNNING | AlphaFold 3 is predicting on a GPU | nothing |
| DONE | finished; the line shows the main scores | look at the results |
| FAILED | something went wrong; the line says what | see [section 9](#9-when-something-goes-wrong) |
| STOPPED | the job ended early (time limit, cluster maintenance) | run the same `af3` command again |
| CANCELLED | you cancelled it | run the same `af3` command again to restart |

How long it takes:
- **Sequence search:** 15–90 min per protein, all proteins in parallel. Skipped for proteins searched before.
- **Prediction:** a few minutes for a small protein, about an hour for ~5000 amino acids. `af3 check` shows the estimate.
- **Queue:** from seconds to hours, depending on how busy the cluster is.

To stop everything that is still waiting or running, type `af3 cancel` and confirm with `y`. Finished predictions are kept.

### 7. Reading the results

Everything is in your results folder (`DEFAULT/af3_results`, or `DEFAULT/NAME` with `--out NAME`):

```
af3_results/
  summary.csv                one row per prediction, best first (opens in Excel)
  HOW_TO_READ_RESULTS.txt    what pLDDT, pTM, ipTM and PAE mean, and their limits
  best_models/NAME.cif       top-ranked model: open in ChimeraX / PyMOL / molstar.org
  NAME/report.txt            scores per chain and chain pair, plus a plain-language verdict
  NAME/pae.png               predicted aligned error map (chain boundaries drawn in)
  NAME/...                   the complete AlphaFold 3 output (all 5 models)
```

**To copy results to your computer:** in a terminal on your **own computer** (not logged in to the cluster), copy the folder you want with `scp -r`. Use your results folder's path, as shown by `af3 status`; it asks for your password and a verification code:
```bash
scp -r USERNAME@login.rc.fas.harvard.edu:/n/holylabs/LABS/my_lab/Users/me/af3/af3_results/best_models .
```
This puts a `best_models` folder into the folder your terminal is in (your home folder on a fresh Mac or Windows terminal). In Open OnDemand instead: *Files* menu → *Go To…* → paste the path → select → *Download*.

You can also read a report directly in the cluster terminal: `cat DEFAULT/af3_results/NAME/report.txt`.

What the scores mean (rules of thumb from the AlphaFold 3 documentation):
- **pLDDT** (0–100, per residue): above 90 very high, 70–90 confident, 50–70 low, below 50 usually a disordered region. ChimeraX colours a model by it with `color bfactor palette alphafold`.
- **pTM** (0–1): confidence in the overall fold. Above 0.5, the overall fold is probably right.
- **ipTM** (0–1, complexes only): confidence in how the chains sit relative to each other.
  - **above 0.8:** a confident interface;
  - **0.6–0.8:** a grey zone;
  - **below 0.6:** probably wrong. This is **not** proof that the molecules do not bind.
- **pae.png:** green blocks off the diagonal mean AlphaFold 3 is confident about that pair of chains.

A confident prediction is a hypothesis, not an experimental result.

### 8. Many predictions with the same partners

The sequence search (MSA) is the slow step, and its result depends only on the protein's sequence. So `af3` searches each protein once and reuses the result in every later prediction that contains it, even in another results folder. This happens automatically; there is no flag to set. Your FASTA files decide what is shared: any record you keep identical across files is searched once.

Example: [examples/08_msa_reuse_cct/](examples/08_msa_reuse_cct/) has two files with the same human CCT/TRiC ring (CCT1–CCT8) and a different client in each (TUBB8, ARMC6).

```bash
af3 check ~/af3/examples/08_msa_reuse_cct/     # both predictions: the 8 CCT chains say "new search, done once for 2 predictions"
af3 ~/af3/examples/08_msa_reuse_cct/cct_TUBB8.fasta     # or submit one file now ...
af3 check ~/af3/examples/08_msa_reuse_cct/cct_ARMC6.fasta   # ... and later: CCT1-CCT8 "MSA: reuse", ARMC6 "MSA: new search"
```

These are large complexes (about 4800 amino acids each): each one uses a full A100/H200 GPU for about 30–50 minutes and 2 GB of disk, so run them for a real project rather than as a test.

For your own project, make one FASTA file per client with the shared records copied in unchanged. If you keep the shared part in one file, a shell loop can write them:

```bash
for c in clients/*.fasta; do { cat ring.fasta; echo; cat "$c"; } > "ring_$(basename "$c")"; done
```

Where `af3` looks for an earlier search of the same sequence:
- **the current results folder**;
- **every results folder you submitted from before.** `af3` keeps a list of them in `~/.af3fasta/msa_caches.txt`;
- **folders you name with `--msa-from`**:
  ```bash
  af3 --msa-from /path/to/labmate/af3_results my.fasta   # someone else's af3 results
  af3 --msa-from ~/old_af3_runs/ my.fasta                # plain AlphaFold 3 output (*_data.json files)
  ```

Good to know:
- Only an **identical** sequence is reused. A tag, a mutation or different domain boundaries make it a new protein, which is searched again.
- If an earlier batch is **still searching**, submit to the same results folder (the default one, unless you used `--out`). The new predictions then wait for those searches instead of starting the same searches again.

### 9. When something goes wrong

| you see | what to do |
|---|---|
| `af3: command not found` | **Log in again** (`exit`, then `ssh` again), or run `source ~/.bashrc`. Setup adds `~/bin` (where the `af3` shortcut lives) to your PATH, the list of folders the terminal searches for commands, but only sessions started afterwards see it. Still not found: run `~/af3/af3 setup` once more; it re-creates the shortcut and the PATH line. Meanwhile, type `~/af3/af3` instead of `af3`. |
| `af3: command not found`, and setup says your shell is not bash | your terminal uses another shell (e.g. zsh). Add `export PATH="$HOME/bin:$PATH"` to its startup file (`~/.zshrc` for zsh), or type `~/af3/af3` |
| setup says `another "af3" command already exists` | some other program called `af3` is already installed. Use `~/af3/af3` instead of `af3` |
| `NOT READY` at the end of setup | the weights are missing: run setup again and type `y`, or add `--weights /folder/with/af3.bin` |
| `No AlphaFold 3 results folder at ...` | nothing was submitted to that folder. If you used `--out NAME` when submitting, add the same `--out NAME`. If you did not set a default folder, `cd` into the folder where you ran `af3` |
| `ERROR:` about your FASTA file | the message names the file and line; fix it and run the same command again |
| a prediction is FAILED | `af3 status` shows the reason; the logs are in `_pipeline/logs/` inside the results folder. Send the results folder's path to whoever looks after `af3` in your lab |
| a prediction is STOPPED | the job ran out of time or the cluster had maintenance. Run the same `af3` command again; finished parts are kept |
| `ssh` asks for the password again and again | the password or the verification code was wrong; wait for a new code. If it never works, your account may not have cluster access yet (FASRC: "You will simply be asked for your password over and over"); contact FASRC |
| `ssh: Could not resolve hostname` or the connection times out | check the address (`login.rc.fas.harvard.edu`) and your internet connection |
| `Disk quota exceeded` | the folder is full. Delete old results, or run `af3 setup` and choose a default folder with more space |

Running the same command again is always safe: finished predictions are skipped, and queued ones are not submitted twice.

### 10. Good habits on a shared cluster

- **Space:** your home folder holds about 100 GB in total. One prediction takes roughly 0.1 GB for a small complex and 2 GB for a large one (the 4800-amino-acid CCT example used 2.0 GB). Keep results in your lab's storage with `af3 setup --default-dir`.
- **Sharing:** GPU time is shared within your lab. Before submitting dozens of large predictions, check with your lab.
- **Check first:** run `af3 check` before every submission. It costs nothing and catches mistakes.
- **Login nodes are for small tasks:** `af3` itself takes a second there; never run heavy programs on them (FASRC limits each login session to 1 core and 8 GB).
- **Cleaning up:** delete results you no longer need, e.g. `rm -r DEFAULT/NAME` (there is no undo), or in Open OnDemand: *Files* menu → select → *Delete*.

### 11. Commands at a glance

| command | what it does |
|---|---|
| `af3 check FILE.fasta` | show what would run; submits nothing |
| `af3 FILE.fasta` | submit one prediction (one file = one model) |
| `af3 *.fasta` | submit every FASTA file in this folder, one prediction each |
| `af3 status` | progress of your predictions |
| `af3 cancel` | stop everything that is still waiting or running |
| `af3 setup` | see or change your default folder and weights |
| `af3 help` | all options |
| `--out NAME` | (add to the commands above) use a separate results folder `DEFAULT/NAME` |
| `cd FOLDER` | go into a folder (`cd ~` goes back to your home folder) |
| `ls` | list the files in the current folder |
| `cat FILE` | show a text file in the terminal |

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
- Per-user settings (`~/.af3fasta/settings.ini`, written by `af3 setup`): `default_dir` replaces the home folder for results (`DIR/af3_results`, `--out NAME` → `DIR/NAME`) and weights (`DIR/af3_weights`); `weights` points to an existing copy. `--weights` / `$AF3_WEIGHTS` override it.
- `af3 setup` links `~/bin/af3` (re-pointing a link to an older copy) and appends one guarded `PATH` line to `~/.bashrc`, because RHEL adds `~/bin` only in `~/.bash_profile` (login shells) and IDE/`srun` terminals are non-login shells.

## Not (yet) supported from FASTA

- Post-translational and nucleotide modifications, covalent ligands and glycans: use AF3 JSON.
- Single-sequence (no-MSA) mode for designed proteins: use AF3 JSON with `"unpairedMsa": ""`, `"pairedMsa": ""`, `"templates": []`.
- AlphaFold Server JSON.

## Terms and citation

- **Weights:** AlphaFold 3 weights are free for non-commercial use under Google DeepMind's [weights terms](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md). Every user must obtain them directly from Google (`af3 setup` does this).
- **Outputs:** predictions fall under the [output terms](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md).
- **Citation:** Abramson et al., *Accurate structure prediction of biomolecular interactions with AlphaFold 3*, Nature 630, 493–500 (2024).
- **Licence:** this pipeline is MIT-licensed (see LICENSE). The AF3 container and databases are provided on FASRC by FAS Research Computing.
