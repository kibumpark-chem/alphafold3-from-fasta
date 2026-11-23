# alphafold3-from-fasta

Run AlphaFold 3 on a Slurm cluster by giving it FASTA files. No JSON, no job scripts, no choosing GPUs.

```bash
af3 my_complex.fasta
```

That one command does three things:
- **Search (CPU):** it runs the MSA/template search on CPU nodes.
- **Predict (GPU):** it predicts the structure on a GPU big enough for the input.
- **Report:** it emails you when the results are ready.

It is built and tested on Harvard FASRC (Cannon). Every cluster-specific setting lives in one config file, so it can be moved to other clusters ([docs/ADAPTING_TO_YOUR_CLUSTER.md](docs/ADAPTING_TO_YOUR_CLUSTER.md)).

---

## For wet-lab users

### One-time setup (2 minutes)

Log in to the cluster. Without an SSH client: connect to the FASRC VPN, open <https://rcood.rc.fas.harvard.edu>, and start a shell from the *Clusters* menu. Then run:

```bash
git clone https://github.com/kibumpark-chem/alphafold3-from-fasta ~/af3
~/af3/af3 setup
```

`setup` checks that the cluster has AlphaFold 3 and its databases. It then downloads **your own copy** of the AlphaFold 3 model weights (~1 GB) from Google, after you accept Google's non-commercial [terms of use](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md). Do not copy someone else's weights file: the terms require each user to get it from Google.

### Run a prediction

1. Write a FASTA file with every molecule you want **in the same model**, and upload it (the *Files* menu of the same web page works).
   ```
   >my_kinase
   MSEQVEKLLRVSETGAPHR...
   >its_partner
   MKKLLVTAAALLLA...
   ```
2. Run it:
   ```bash
   ~/af3/af3 my_complex.fasta          # one prediction (one file = one model)
   ~/af3/af3 *.fasta                   # several files = several predictions
   ~/af3/af3 check my_complex.fasta    # only show what would happen; submits nothing
   ```
3. Follow along. You get **one email** when everything is finished.
   ```bash
   ~/af3/af3 status                    # waiting / running / done / failed, per prediction
   ~/af3/af3 cancel                    # changed your mind
   ```

Typical wall time is 30 min to 3 h. Most of it is the sequence search, which is skipped whenever the protein was searched before (next section).

### Same partners, new client: the search is not repeated

The sequence search (MSA) is the slow step, and its result depends only on the protein's sequence. So `af3` searches each protein once and reuses the result in every later prediction that contains it. This happens automatically; there is no flag to set. Your FASTA files decide what is shared: any record you keep identical across files is searched once.

Example: [examples/08_msa_reuse_cct/](examples/08_msa_reuse_cct/) has two files with the same human CCT/TRiC ring (CCT1–CCT8) and a different client in each (TUBB8, ARMC6).

```bash
af3 check examples/08_msa_reuse_cct/     # both predictions: the 8 CCT chains say "new search, done once for 2 predictions"
af3 examples/08_msa_reuse_cct/cct_TUBB8.fasta     # or submit one file now ...
af3 check examples/08_msa_reuse_cct/cct_ARMC6.fasta   # ... and later: CCT1-CCT8 "MSA: reuse", ARMC6 "MSA: new search"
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
- If an earlier batch is **still searching**, submit to the same results folder (the default `./af3_results`). The new predictions then wait for those searches instead of starting the same searches again.

### Other molecules, copies, many predictions

| you want | write |
|---|---|
| homodimer, trimer, … | `>my_protein copies=2` |
| DNA (one strand / both strands) | `>dna\|name` / `>dsdna\|name` |
| RNA | `>rna\|name` |
| ligand by PDB code | `>ligand\|ATP` (sequence line optional) |
| ligand by SMILES | `>smiles\|imatinib` + SMILES on the next line |
| ion | `>ion\|MG copies=2` |
| every sequence of a file as a separate prediction | `af3 --split many.fasta` |

Full description: [docs/INPUT_FORMAT.md](docs/INPUT_FORMAT.md). Ready-made examples: [examples/](examples/).

### What you get

```
af3_results/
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
